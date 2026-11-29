#(c) 2016 by Authors
#This file is a part of ABruijn program.
#Released under the BSD license (see LICENSE file)

"""
Quick and dirty alignment consensus
"""

from __future__ import absolute_import
from __future__ import division
import logging
from collections import defaultdict
from queue import Queue
from huskyasm.six.moves import range
from huskyasm.six import itervalues

import multiprocessing
import traceback

from huskyasm.polishing.alignment import shift_gaps, get_uniform_alignments
from huskyasm.utils.sam_parser import SynchronizedSamReader, SynchonizedChunkManager
import huskyasm.config.py_cfg as cfg
import huskyasm.utils.fasta_parser as fp
from huskyasm.utils.utils import process_in_parallel
from huskyasm.six.moves import zip

logger = logging.getLogger()


class Profile(object):
    __slots__ = ("nucl", "c_del", "c_a", "c_c", "c_g", "c_t", "insertions", "other")

    def __init__(self):
        self.nucl = "-"
        self.c_del = 0
        self.c_a = 0
        self.c_c = 0
        self.c_g = 0
        self.c_t = 0
        self.insertions = None
        self.other = None


def _thread_worker(aln_reader, chunk_feeder, platform, results_queue, error_queue):
    try:
        while True:
            ctg_region = chunk_feeder.get_chunk()
            if ctg_region is None:
                break
            ctg_aln = aln_reader.get_alignments(ctg_region.ctg_id, ctg_region.start,
                                                ctg_region.end)
            ctg_id = ctg_region.ctg_id
            if len(ctg_aln) == 0:
                continue

            ctg_aln = aln_reader.trim_and_transpose(ctg_aln, ctg_region.start, ctg_region.end)
            ctg_aln, _mean_cov = get_uniform_alignments(ctg_aln)

            profile, aln_errors = _contig_profile(ctg_aln, platform)
            sequence = _flatten_profile(profile)
            results_queue.put((ctg_id, ctg_region.start, sequence, aln_errors))

    except Exception as e:
        logger.error("Thread exception")
        logger.error(traceback.format_exc())
        error_queue.put(e)


def get_consensus(alignment_path, contigs_path, contigs_info, num_proc,
                  platform, budget_plan=None):
    """
    Main function
    """

    CHUNK_SIZE = budget_plan.chunk_size if budget_plan is not None else 1000000
    max_cov = budget_plan.max_read_coverage if budget_plan is not None else cfg.vals["max_read_coverage"]
    effective_proc = min(num_proc, budget_plan.py_workers) if budget_plan is not None else num_proc

    contigs_fasta = fp.read_sequence_dict(contigs_path)
    num_chunks = sum(max(len(s) // CHUNK_SIZE, 1) for s in contigs_fasta.values())
    workers = min(effective_proc, max(1, num_chunks))

    if workers <= 1:
        aln_reader = SynchronizedSamReader(alignment_path, contigs_fasta, None,
                                           max_coverage=max_cov,
                                           use_secondary=True)
        chunk_feeder = SynchonizedChunkManager(contigs_fasta, None, CHUNK_SIZE)
        results_queue = Queue()
        error_queue = Queue()
        _thread_worker(aln_reader, chunk_feeder, platform, results_queue, error_queue)
    else:
        mp_manager = multiprocessing.Manager()
        aln_reader = SynchronizedSamReader(alignment_path, contigs_fasta, mp_manager,
                                           max_coverage=max_cov,
                                           use_secondary=True)
        chunk_feeder = SynchonizedChunkManager(contigs_fasta, mp_manager, CHUNK_SIZE)
        results_queue = mp_manager.Queue()
        error_queue = mp_manager.Queue()
        process_in_parallel(_thread_worker, (aln_reader, chunk_feeder,
                                platform, results_queue, error_queue), workers)

    if not error_queue.empty():
        raise error_queue.get()

    chunk_consensus = defaultdict(list)
    total_aln_errors = []
    while not results_queue.empty():
        ctg_id, region_start, ctg_seq, aln_errors = results_queue.get()
        total_aln_errors.extend(aln_errors)
        if len(ctg_seq) > 0:
            chunk_consensus[ctg_id].append((region_start, ctg_seq))

    out_fasta = {}
    for ctg in chunk_consensus:
        sorted_chunks = [x[1] for x in sorted(chunk_consensus[ctg], key=lambda p: p[0])]
        out_fasta[ctg] = "".join(sorted_chunks)

    mean_aln_error = sum(total_aln_errors) / (len(total_aln_errors) + 1)
    logger.info("Alignment error rate: %f", mean_aln_error)

    return out_fasta


def _contig_profile(alignment, platform):
    """
    Computes alignment profile
    """

    if not alignment:
        return []

    genome_len = alignment[0].trg_len

    aln_errors = []
    profile = [Profile() for _ in range(genome_len)]
    for aln in alignment:
        aln_errors.append(aln.err_rate)

        qry_seq = shift_gaps(aln.trg_seq, aln.qry_seq)
        trg_seq = shift_gaps(qry_seq, aln.trg_seq)
        qry_id = aln.qry_id

        trg_pos = aln.trg_start
        for trg_nuc, qry_nuc in zip(trg_seq, qry_seq):
            if trg_nuc == "-":
                trg_pos -= 1
            if trg_pos >= genome_len:
                trg_pos -= genome_len

            prof_elem = profile[trg_pos]
            if trg_nuc == "-" and qry_nuc != "-":
                ins = prof_elem.insertions
                if ins is None:
                    prof_elem.insertions = {qry_id: qry_nuc}
                else:
                    ins[qry_id] = ins.get(qry_id, "") + qry_nuc
            else:
                prof_elem.nucl = trg_nuc
                if qry_nuc == "A":
                    prof_elem.c_a += 1
                elif qry_nuc == "C":
                    prof_elem.c_c += 1
                elif qry_nuc == "G":
                    prof_elem.c_g += 1
                elif qry_nuc == "T":
                    prof_elem.c_t += 1
                elif qry_nuc == "-":
                    prof_elem.c_del += 1
                else:
                    oth = prof_elem.other
                    if oth is None:
                        prof_elem.other = {qry_nuc: 1}
                    else:
                        oth[qry_nuc] = oth.get(qry_nuc, 0) + 1

            trg_pos += 1

    return profile, aln_errors


def _flatten_profile(profile):
    growing_seq = []
    ins_group = {}

    for elem in profile:
        c_del = elem.c_del
        c_a = elem.c_a
        c_c = elem.c_c
        c_g = elem.c_g
        c_t = elem.c_t
        pos_other = elem.other
        pos_insertions = elem.insertions
        pos_nucl = elem.nucl

        match_and_del_num = c_del + c_a + c_c + c_g + c_t
        if pos_other is None:
            if match_and_del_num > 0:
                best_cnt = 0
                max_match = pos_nucl
                if c_del > best_cnt:
                    best_cnt = c_del
                    max_match = "-"
                if c_a > best_cnt:
                    best_cnt = c_a
                    max_match = "A"
                if c_c > best_cnt:
                    best_cnt = c_c
                    max_match = "C"
                if c_g > best_cnt:
                    best_cnt = c_g
                    max_match = "G"
                if c_t > best_cnt:
                    max_match = "T"
            else:
                max_match = pos_nucl
        else:
            pos_matches = dict(pos_other)
            if c_del:
                pos_matches["-"] = c_del
            if c_a:
                pos_matches["A"] = c_a
            if c_c:
                pos_matches["C"] = c_c
            if c_g:
                pos_matches["G"] = c_g
            if c_t:
                pos_matches["T"] = c_t
            match_and_del_num += sum(itervalues(pos_other))
            max_match = max(sorted(pos_matches), key=pos_matches.get) if pos_matches else pos_nucl

        is_deletion = max_match == "-" or c_del > match_and_del_num // 3

        max_insert = None
        num_ins = 0
        if pos_insertions is not None:
            num_ins = len(pos_insertions)
            if num_ins > match_and_del_num // 3:
                ins_group.clear()
                for ins_str in itervalues(pos_insertions):
                    ins_group[ins_str] = ins_group.get(ins_str, 0) + 1
                if ins_group:
                    max_insert = max(sorted(ins_group), key=ins_group.get)

        is_insertion = max_insert and max_insert != "-" and num_ins > match_and_del_num // 3

        if not is_deletion:
            growing_seq.append(max_match)
        if is_insertion:
            growing_seq.append(max_insert)

    return "".join(growing_seq)
