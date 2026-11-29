# HuskyAsm 0.1.0rc1

HuskyAsm is an ARM64-optimized `BSD-3-Clause` derivative of [Flye 2.9.7](https://github.com/mikolmogorov/Flye) (upstream commit `f52d39b967441e4b6572d94878b84505f17edb90`) with portable 3-platform native builds, optional `libdeflate` I/O acceleration, profiled C++ and Python optimizations, and advisory `--memory-budget` scheduling for unified-memory laptops (`8 / 16 / 32 GiB` RAM).

HuskyAsm installs under the `huskyasm` package and `huskyasm` CLI (`huskyasm`, `huskyasm-modules`, `huskyasm-minimap2`, `huskyasm-samtools`) so it coexists side-by-side with stock `flye` without shadowing any upstream files or commands.

## Key Changes Relative to Upstream Flye 2.9.7

1. **Portable ARM64 NEON + x86_64 native builds**:
   - Root `Makefile` enables `arm_neon=1 aarch64=1` on both macOS (`arm64`) and Linux (`aarch64`), fixing stock Flye 2.9.7's `arm64`-only check on Linux ARM64.
   - Bundled `huskyasm-minimap2` compiles with `-O3` and ARM64 NEON (`sse2neon`) on ARM64 and SSE dispatch on `x86_64`.
   - Bundled `huskyasm-samtools` compiles with `-O3 -fcommon` (GCC 13 and Apple Clang 21 compatible) and links `libdeflate` automatically when available, falling back cleanly to `zlib` otherwise.
   - Packaging uses `pyproject.toml` + modern `setuptools` without removed `distutils` imports (Python 3.9 through 3.14).

2. **Profiled C++, I/O, and polishing optimizations (algorithmic parity preserved)**:
   - Parallelized `ChimeraDetector::estimateGlobalCoverage()` with canonical forward-read pre-warming across all configured threads (`src/assemble/chimera.cpp`).
   - Added `DnaSequence::extractRaw()` and single-pass 4-symbol `edlibEditDistanceDna4()` with `thread_local` reusable buffers and stack block-score decoding (`src/sequence/sequence.h`, `src/sequence/edlib.{h,cpp}`, `src/sequence/alignment.cpp`).
   - Added contiguous raw-pointer sorting for single-chunk `BFContainer` match buffers in `OverlapDetector::getSeqOverlaps()` (`src/common/bfcontainer.h`, `src/sequence/overlap.cpp`).
   - Added lock-free frozen flat open-addressing k-mer and repeat index tables after index construction with parallel posting-list sorting and ring-buffer minimizer extraction (`src/sequence/vertex_index.{h,cpp}`, `src/sequence/kmer.h`).
   - Added `libdeflate`-accelerated single-member `.gz` decompression with buffered streaming `gzread` + `memchr` fallback in `SequenceContainer` (`src/sequence/sequence_container.cpp`).
   - Eliminated per-bubble deep copies and per-bubble `std::endl` flushes in `BubbleProcessor` (`src/polishing/bubble_processor.{h,cpp}`).
   - Eliminated unnecessary `multiprocessing.Manager()` process spawning for single-chunk contigs and reduced Python object/dict churn in consensus and bubble partitioning (`huskyasm/polishing/{consensus,bubbles}.py`, `huskyasm/utils/sam_parser.py`).

3. **Advisory `--memory-budget <SIZE>` scheduler**:
   - Accepts sizes such as `512M`, `2G`, `4G`, `8G`, `16G`, or `32G` (`huskyasm/utils/memory_budget.py`).
   - Automatically derives safe `--asm-coverage` (or longest-read base cap when `--genome-size` is omitted and `--meta` is off) and bounds `minimap2 -K / -I`, `samtools sort -@ / -m`, Python worker concurrency, chunk size, and read coverage cap, logging the exact derivation transparently.

## Building and Installing

```bash
make -j4
pip install --no-build-isolation .
huskyasm --version
```

To disable `libdeflate` auto-detection explicitly:

```bash
make USE_LIBDEFLATE=0 -j4
```

## Quick Usage

```bash
huskyasm --nano-hq reads.fastq.gz --out-dir out_asm --threads 4 --memory-budget 8G
huskyasm --pacbio-hifi hifi.fastq.gz --out-dir out_hifi --threads 8 --memory-budget 16G
```

Note: For HiFi reads with per-read error around `0.5%-1%` (pairwise overlap divergence above `0.001`), pass `--read-error 0.03` (matching upstream Flye 2.9.7 behavior).

## License and Attribution

HuskyAsm is released under the **BSD-3-Clause** license (`LICENSE`), preserving upstream copyright (`Copyright (c) 2016, The Regents of the University of California`, Mikhail Kolmogorov, Jeffrey Yuan, Yu Lin, Evgeny Polevikov). See `THIRD_PARTY_NOTICES.md` for all bundled component licenses.

### Upstream Citation

Mikhail Kolmogorov, Jeffrey Yuan, Yu Lin, and Pavel A. Pevzner, "Assembly of long, error-prone reads using repeat graphs", *Nature Biotechnology* 37, 540-546 (2019).
