//(c) 2016 by Authors
//This file is a part of ABruijn program.
//Released under the BSD license (see LICENSE file)

#include <stdexcept>
#include <fstream>
#include <sstream>
#include <iostream>
#include <random>
#include <algorithm>
#include <cstring>
#include <cstdio>
#include <cstdint>
#include <zlib.h>
#ifdef HAVE_LIBDEFLATE
#include <libdeflate.h>
#endif

#include "sequence_container.h"
#include "../common/logger.h"

namespace
{
	class FastLineReader
	{
	public:
		explicit FastLineReader(const std::string& fileName):
			_memPos(0), _useMem(false), _gz(nullptr),
			_bufPos(0), _bufLen(0), _eof(false)
		{
#ifdef HAVE_LIBDEFLATE
			if (this->tryLoadLibdeflateGzip(fileName))
			{
				_useMem = true;
				return;
			}
#endif
			_gz = gzopen(fileName.c_str(), "rb");
			if (!_gz)
			{
				throw SequenceContainer::ParseException("Can't open reads file");
			}
			gzbuffer(_gz, 128 * 1024);
			_streamBuf.resize(1024 * 1024);
		}

		~FastLineReader()
		{
			if (_gz)
			{
				gzclose(_gz);
				_gz = nullptr;
			}
		}

		bool nextLine(std::string& out)
		{
			out.clear();
			if (_useMem)
			{
				if (_memPos >= _memBuf.size()) return false;
				const char* base = reinterpret_cast<const char*>(_memBuf.data());
				const size_t rem = _memBuf.size() - _memPos;
				const void* nl = std::memchr(base + _memPos, '\n', rem);
				if (nl)
				{
					const size_t len = static_cast<const char*>(nl) - (base + _memPos);
					out.assign(base + _memPos, len);
					_memPos += len + 1;
				}
				else
				{
					out.assign(base + _memPos, rem);
					_memPos = _memBuf.size();
				}
				if (!out.empty() && out.back() == '\r') out.pop_back();
				return true;
			}

			bool gotAny = false;
			for (;;)
			{
				if (_bufPos < _bufLen)
				{
					const char* cur = _streamBuf.data() + _bufPos;
					const size_t rem = _bufLen - _bufPos;
					const void* nl = std::memchr(cur, '\n', rem);
					if (nl)
					{
						const size_t len = static_cast<const char*>(nl) - cur;
						out.append(cur, len);
						_bufPos += len + 1;
						gotAny = true;
						break;
					}
					out.append(cur, rem);
					_bufPos = _bufLen;
					gotAny = true;
				}
				if (_eof) break;
				int n = gzread(_gz, _streamBuf.data(), static_cast<unsigned int>(_streamBuf.size()));
				if (n <= 0)
				{
					_eof = true;
					break;
				}
				_bufPos = 0;
				_bufLen = static_cast<size_t>(n);
			}
			if (!gotAny) return false;
			if (!out.empty() && out.back() == '\r') out.pop_back();
			return true;
		}

	private:
#ifdef HAVE_LIBDEFLATE
		bool tryLoadLibdeflateGzip(const std::string& fileName)
		{
			static const size_t MAX_COMP_BYTES = 128ULL * 1024ULL * 1024ULL;
			static const size_t MAX_OUT_BYTES = 512ULL * 1024ULL * 1024ULL;

			FILE* fp = std::fopen(fileName.c_str(), "rb");
			if (!fp) return false;

			uint8_t magic[2] = {0, 0};
			if (std::fread(magic, 1, 2, fp) != 2 || magic[0] != 0x1f || magic[1] != 0x8b)
			{
				std::fclose(fp);
				return false;
			}
			if (std::fseek(fp, 0, SEEK_END) != 0)
			{
				std::fclose(fp);
				return false;
			}
			long fsize = std::ftell(fp);
			if (fsize < 18 || static_cast<size_t>(fsize) > MAX_COMP_BYTES)
			{
				std::fclose(fp);
				return false;
			}
			const size_t compSize = static_cast<size_t>(fsize);
			std::rewind(fp);

			std::vector<uint8_t> compBuf(compSize);
			if (std::fread(compBuf.data(), 1, compSize, fp) != compSize)
			{
				std::fclose(fp);
				return false;
			}
			std::fclose(fp);

			const uint32_t isize =
				static_cast<uint32_t>(compBuf[compSize - 4]) |
				(static_cast<uint32_t>(compBuf[compSize - 3]) << 8) |
				(static_cast<uint32_t>(compBuf[compSize - 2]) << 16) |
				(static_cast<uint32_t>(compBuf[compSize - 1]) << 24);
			if (isize == 0 || isize > MAX_OUT_BYTES)
			{
				return false;
			}

			libdeflate_decompressor* dec = libdeflate_alloc_decompressor();
			if (!dec) return false;

			_memBuf.resize(isize);
			size_t actualIn = 0;
			size_t actualOut = 0;
			enum libdeflate_result res = libdeflate_gzip_decompress_ex(
				dec, compBuf.data(), compSize,
				_memBuf.data(), _memBuf.size(),
				&actualIn, &actualOut);
			libdeflate_free_decompressor(dec);

			// Require full single-member consumption; multi-member / BGZF falls back to streaming gzread.
			if (res != LIBDEFLATE_SUCCESS || actualIn != compSize)
			{
				_memBuf.clear();
				_memBuf.shrink_to_fit();
				return false;
			}
			_memBuf.resize(actualOut);
			return true;
		}
#endif

		std::vector<uint8_t> _memBuf;
		size_t _memPos;
		bool _useMem;

		gzFile _gz;
		std::vector<char> _streamBuf;
		size_t _bufPos;
		size_t _bufLen;
		bool _eof;
	};
}

size_t SequenceContainer::g_nextSeqId = 0;

const FastaRecord::Id FastaRecord::ID_NONE = 
			Id(std::numeric_limits<uint32_t>::max());


bool SequenceContainer::isFasta(const std::string& fileName)
{
	std::string withoutGz = fileName;
	if (fileName.substr(fileName.size() - 3) == ".gz")
	{
		withoutGz = fileName.substr(0, fileName.size() - 3);
	}

	size_t dotPos = withoutGz.rfind(".");
	if (dotPos == std::string::npos)
	{
		throw ParseException("Can't identify input file type");
	}
	std::string suffix = withoutGz.substr(dotPos + 1);

	if (suffix == "fasta" || suffix == "fa")
	{
		return true;
	}
	else if (suffix == "fastq" || suffix == "fq")
	{
		return false;
	}
	throw ParseException("Can't identify input file type");
}

FastaRecord::Id SequenceContainer::addSequence(const FastaRecord& seqRec)
{
	if (!_offsetInitialized)
	{
		_offsetInitialized = true;
		_seqIdOffest = g_nextSeqId;
	}
	FastaRecord::Id newId(g_nextSeqId);
	if (_seqIndex.size() != g_nextSeqId - _seqIdOffest) 
	{
		throw std::runtime_error("something wrong with sequence ids!");
	}
	g_nextSeqId += 2;

	_seqIndex.emplace_back(seqRec.sequence, "+" + seqRec.description, 
						   newId);

	if (_nameIndex.count(_seqIndex.back().description))
	{
		throw ParseException("The input contain reads with duplicated IDs. "
							 "Make sure all reads have unique IDs and restart. "
							 "The first problematic ID was: " +
			 				 _seqIndex.back().description.substr(1));
	}
	_nameIndex[_seqIndex.back().description] = _seqIndex.back().id;

	_seqIndex.emplace_back(seqRec.sequence.complement(), 
						   "-" + seqRec.description, newId.rc());
	_nameIndex[_seqIndex.back().description] = _seqIndex.back().id;

	return _seqIndex.back().id.rc();
}

void SequenceContainer::loadFromFile(const std::string& fileName, 
									 int minReadLength)
{
	std::vector<FastaRecord> records;
	if (this->isFasta(fileName))
	{
		this->readFasta(records, fileName);
	}
	else
	{
		this->readFastq(records, fileName);
	}
	
	//shuffling input reads
	//std::vector<size_t> indicesPerm(records.size());
	//for (size_t i = 0; i < indicesPerm.size(); ++i) indicesPerm[i] = i;
	//std::random_shuffle(indicesPerm.begin(), indicesPerm.end());

	//for (size_t i : indicesPerm)
	for (size_t i = 0; i < records.size(); ++i)
	{
		if (records[i].sequence.length() > (size_t)minReadLength)
		{
			this->addSequence(records[i]);
		}
	}
}

int SequenceContainer::computeNxStat(float fraction) const
{
	std::vector<int32_t> readLengths;
	int64_t totalLengh = 0;
	for (const auto& read : _seqIndex) 
	{
		readLengths.push_back(read.sequence.length());
		totalLengh += read.sequence.length();
	}
	std::sort(readLengths.begin(), readLengths.end(),
			  [](int32_t a, int32_t b) {return a > b;});

	int32_t nx = 0;
    int64_t cummulativeLen = 0;
	for (auto l : readLengths)
	{
        cummulativeLen += l;
        if (cummulativeLen > fraction * totalLengh)
		{
            nx = l;
            break;
		}
	}
	return nx;
}

//adds sequence ad it's complement
const FastaRecord& 
	SequenceContainer::addSequence(const DnaSequence& sequence, 
								   const std::string& description)
{
	auto newId = this->addSequence({sequence, description, 
								   FastaRecord::ID_NONE});
	return _seqIndex[newId._id - _seqIdOffest];
}

size_t SequenceContainer::readFasta(std::vector<FastaRecord>& record, 
									const std::string& fileName)
{
	FastLineReader reader(fileName);

	record.clear();
	int lineNo = 1;
	std::string header; 
	std::string sequence;
	std::string nextLine;
	try
	{
		while (reader.nextLine(nextLine))
		{
			if (nextLine.empty()) continue;

			if (nextLine[0] == '>')
			{
				if (!header.empty())
				{
					if (sequence.empty()) throw ParseException("empty sequence");

					record.emplace_back(DnaSequence(sequence), header, 
										FastaRecord::ID_NONE);
					sequence.clear();
					header.clear();
				}
				this->validateHeader(nextLine);
				header = nextLine;
			}
			else
			{
				this->validateSequence(nextLine);
				sequence.append(nextLine);
			}

			++lineNo;
		}
		
		if (sequence.empty()) throw ParseException("empty sequence");
		if (header.empty())
		{
			throw ParseException("Fasta fromat error");
		}
		record.emplace_back(DnaSequence(sequence), header, 
							FastaRecord::ID_NONE);

	}
	catch (ParseException& e)
	{
		std::stringstream ss;
		ss << "parse error in " << fileName << " on line " << lineNo << ": " << e.what();
		throw ParseException(ss.str());
	}

	return record.size();
}

size_t SequenceContainer::readFastq(std::vector<FastaRecord>& record, 
									const std::string& fileName)
{
	FastLineReader reader(fileName);

	record.clear();
	int lineNo = 1;
	int stateCounter = 0;
	std::string header; 
	std::string nextLine;
	try
	{
		while (reader.nextLine(nextLine))
		{
			if (nextLine.empty()) 
			{
				stateCounter = (stateCounter + 1) % 4;
				continue;
			}

			if (stateCounter == 0)
			{
				if (nextLine[0] != '@') throw ParseException("Fastq format error");
				header = nextLine;
				this->validateHeader(header);
			}
			else if (stateCounter == 1)
			{
				this->validateSequence(nextLine);
				record.emplace_back(DnaSequence(nextLine), header, 
									FastaRecord::ID_NONE);
			}
			else if (stateCounter == 2)
			{
				if (nextLine[0] != '+') throw ParseException("Fastq fromat error");
			}
			stateCounter = (stateCounter + 1) % 4;
			++lineNo;
		}
	}
	catch (ParseException& e)
	{
		std::stringstream ss;
		ss << "parse error in " << fileName << " on line " << lineNo << ": " << e.what();
		throw ParseException(ss.str());
	}

	return record.size();
}


void SequenceContainer::validateHeader(std::string& header)
{
	size_t delim = 0;
	for (delim = 0; delim < header.length(); ++delim)
	{
		if (std::isspace(header[delim])) break;
	}

	header = header.substr(1, delim - 1);
	if (header.empty()) throw ParseException("empty header");
}

void SequenceContainer::validateSequence(std::string& sequence)
{
	const std::string VALID_CHARS = "ACGT";
	for (size_t i = 0; i < sequence.length(); ++i)
	{
		if (DnaSequence::dnaToId(sequence[i]) == -1U)
		{
			sequence[i] = VALID_CHARS[rand() % 4];
		}
	}
}

void SequenceContainer::writeFasta(const std::vector<FastaRecord>& records, 
								   const std::string& filename,
								   bool onlyPositiveStrand)
{
	static const size_t FASTA_SLICE = 80;

	Logger::get().debug() << "Writing FASTA";
	FILE* fout = fopen(filename.c_str(), "w");
	if (!fout) throw std::runtime_error("Can't open " + filename);
	
	for (const auto& rec : records)
	{
		if (onlyPositiveStrand && !rec.id.strand()) continue;

		std::string contigSeq;
		for (size_t c = 0; c < rec.sequence.length(); c += FASTA_SLICE)
		{
			contigSeq += rec.sequence.substr(c, FASTA_SLICE).str() + "\n";
		}
		std::string header = onlyPositiveStrand ? 
							 ">" + rec.description.substr(1) + "\n":
							 ">" + rec.description + "\n";
		fwrite(header.data(), sizeof(header.data()[0]), 
			   header.size(), fout);
		fwrite(contigSeq.data(), sizeof(contigSeq.data()[0]), 
			   contigSeq.size(), fout);
	}
	fclose(fout);
}

void SequenceContainer::buildPositionIndex()
{
	Logger::get().debug() << "Building positional index";
	size_t offset = 0;
	_sequenceOffsets.reserve(_seqIndex.size());
	for (const auto& seq : _seqIndex)
	{
		_sequenceOffsets.push_back({offset, seq.sequence.length()});
		offset += seq.sequence.length();
	}
	_sequenceOffsets.push_back({offset, 0});
	if (offset == 0) return;

	_offsetsHint.reserve(offset / CHUNK + 1);
	size_t idx = 0;
	for (size_t i = 0; i <= (offset - 1) / CHUNK; ++i)
	{
		while (i * CHUNK >= _sequenceOffsets[idx + 1].offset) ++idx;
		//size_t newIdx = std::upper_bound(_sequenceOffsets.begin(), 
		//							     _sequenceOffsets.end(),
		//							     i * CHUNK) - _sequenceOffsets.begin();
		//Logger::get().debug() << idx << " " << newIdx;
		//assert(idx == newIdx);
		_offsetsHint.push_back(idx);
	}

	Logger::get().debug() << "Total sequence: " << offset / 2 << " bp";
	if (offset >= MAX_SEQUENCE)
	{
		Logger::get().error() << "Maximum sequence limit reached ("
			<< MAX_SEQUENCE / 2 << ")";
		throw std::runtime_error("Input overflow");
	}
}
