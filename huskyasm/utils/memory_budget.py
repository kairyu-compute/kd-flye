#(c) 2016 by Authors
#This file is a part of HuskyAsm (derived from Flye 2.9.7)
#Released under the BSD-3-Clause license (see LICENSE file)

"""
Advisory memory-budget parser and scheduling model for HuskyAsm.
"""

from __future__ import absolute_import
from __future__ import division

import logging
import math
import re

logger = logging.getLogger()

MIN_BUDGET_BYTES = 128 * 1024 * 1024  # 128 MiB floor
_BUDGET_RE = re.compile(r"^\s*([0-9]+(?:\.[0-9]+)?)\s*([a-zA-Z]*)\s*$")
_UNIT_MULT = {
    "": 1,
    "b": 1,
    "k": 1024,
    "kb": 1000,
    "ki": 1024,
    "kib": 1024,
    "m": 1024 ** 2,
    "mb": 1000 ** 2,
    "mi": 1024 ** 2,
    "mib": 1024 ** 2,
    "g": 1024 ** 3,
    "gb": 1000 ** 3,
    "gi": 1024 ** 3,
    "gib": 1024 ** 3,
    "t": 1024 ** 4,
    "tb": 1000 ** 4,
    "ti": 1024 ** 4,
    "tib": 1024 ** 4,
}


def parse_memory_budget(spec):
    """
    Parse a human-readable memory budget string (e.g. '512M', '2G', '8GiB', '16G')
    into integer bytes. Raises ValueError on invalid or tiny budgets.
    """
    if isinstance(spec, (int, float)):
        total = int(spec)
    else:
        m = _BUDGET_RE.match(str(spec))
        if not m:
            raise ValueError(
                "Invalid --memory-budget value '{0}'. Expected a size such as 512M, 2G, 8G, or 16G."
                .format(spec)
            )
        val = float(m.group(1))
        unit = m.group(2).lower()
        if unit not in _UNIT_MULT:
            raise ValueError(
                "Unknown unit '{0}' in --memory-budget '{1}'. Use K, M, G, T (or KiB/MiB/GiB)."
                .format(m.group(2), spec)
            )
        total = int(val * _UNIT_MULT[unit])

    if total < MIN_BUDGET_BYTES:
        raise ValueError(
            "--memory-budget must be at least 128M (got '{0}', {1} bytes)."
            .format(spec, total)
        )
    return total


def format_mib_or_gib(num_bytes):
    gib = 1024 ** 3
    mib = 1024 ** 2
    if num_bytes >= gib and num_bytes % gib == 0:
        return "{0}G".format(num_bytes // gib)
    if num_bytes >= gib:
        return "{0:.2f}GiB".format(num_bytes / gib)
    return "{0}M".format(max(1, int(round(num_bytes / mib))))


def _to_tool_mem_arg(num_bytes, min_mib=64, max_mib=16384):
    mib = int(num_bytes // (1024 ** 2))
    mib = max(min_mib, min(max_mib, mib))
    return "{0}M".format(mib)


class MemoryBudgetPlan(object):
    """
    Derived advisory limits for assembly, alignment, sorting, and polishing stages.
    """

    def __init__(
        self,
        budget_bytes,
        minimap_batch_arg,
        minimap_index_arg,
        samtools_sort_threads,
        samtools_sort_mem_arg,
        py_workers,
        chunk_size,
        max_read_coverage,
        bytes_per_asm_base,
        max_asm_bases,
        recommended_asm_coverage=None,
        target_asm_bases=None,
        downsampling_active=False,
        warning_msg=None,
    ):
        self.budget_bytes = budget_bytes
        self.minimap_batch_arg = minimap_batch_arg
        self.minimap_index_arg = minimap_index_arg
        self.samtools_sort_threads = samtools_sort_threads
        self.samtools_sort_mem_arg = samtools_sort_mem_arg
        self.py_workers = py_workers
        self.chunk_size = chunk_size
        self.max_read_coverage = max_read_coverage
        self.bytes_per_asm_base = bytes_per_asm_base
        self.max_asm_bases = max_asm_bases
        self.recommended_asm_coverage = recommended_asm_coverage
        self.target_asm_bases = target_asm_bases
        self.downsampling_active = downsampling_active
        self.warning_msg = warning_msg

    def to_dict(self):
        return {
            "mode": "advisory",
            "budget_bytes": self.budget_bytes,
            "minimap_batch_arg": self.minimap_batch_arg,
            "minimap_index_arg": self.minimap_index_arg,
            "samtools_sort_threads": self.samtools_sort_threads,
            "samtools_sort_mem_arg": self.samtools_sort_mem_arg,
            "py_workers": self.py_workers,
            "chunk_size": self.chunk_size,
            "max_read_coverage": self.max_read_coverage,
            "bytes_per_asm_base": self.bytes_per_asm_base,
            "max_asm_bases": self.max_asm_bases,
            "recommended_asm_coverage": self.recommended_asm_coverage,
            "target_asm_bases": self.target_asm_bases,
            "downsampling_active": self.downsampling_active,
        }


def derive_budget_plan(
    budget_bytes,
    num_threads,
    read_type,
    total_read_bases=None,
    genome_size=None,
    user_asm_coverage=None,
    is_meta=False,
):
    """
    Compute advisory memory bounds for minimap2, samtools sort, Python consensus/bubbles,
    and initial disjointig assembly coverage from a target RAM budget.
    """
    # Empirical working-set overhead per indexed read base in disjointig assembly:
    # ~24 B/base for high-accuracy reads (HiFi/HQ/corrected) and ~40 B/base for raw reads.
    bytes_per_base = 40 if read_type == "raw" else 24
    asm_budget_bytes = int(budget_bytes * 0.55)
    max_asm_bases = max(16 * 1024 * 1024, asm_budget_bytes // bytes_per_base)

    # Alignment + sorting bounds:
    # Reserve up to 25% for minimap2 batching (-K), 35% for index splitting (-I),
    # and 20% total across samtools sort threads (-@ / -m).
    sort_threads = max(1, min(4, num_threads))
    if budget_bytes <= 1024 ** 3:
        sort_threads = min(sort_threads, 2)
    sort_total_bytes = int(budget_bytes * 0.20)
    sort_per_thread_bytes = max(64 * 1024 * 1024, sort_total_bytes // sort_threads)
    samtools_sort_mem_arg = _to_tool_mem_arg(sort_per_thread_bytes, min_mib=64, max_mib=2048)

    minimap_batch_arg = _to_tool_mem_arg(int(budget_bytes * 0.25), min_mib=100, max_mib=4096)
    minimap_index_arg = _to_tool_mem_arg(int(budget_bytes * 0.35), min_mib=256, max_mib=16384)

    # Python consensus and bubble partitioning memory scales with (workers * chunk_size).
    if budget_bytes <= 1024 ** 3:
        chunk_size = 250000
        est_worker_bytes = 180 * 1024 * 1024
        max_read_cov = 150
    elif budget_bytes <= 4 * (1024 ** 3):
        chunk_size = 500000
        est_worker_bytes = 280 * 1024 * 1024
        max_read_cov = 250
    elif budget_bytes <= 16 * (1024 ** 3):
        chunk_size = 1000000
        est_worker_bytes = 450 * 1024 * 1024
        max_read_cov = 500
    else:
        chunk_size = 1000000
        est_worker_bytes = 512 * 1024 * 1024
        max_read_cov = 1000

    py_workers = max(1, min(num_threads, int((budget_bytes * 0.65) // est_worker_bytes)))

    recommended_asm_coverage = None
    target_asm_bases = None
    downsampling_active = False
    warning_msg = None

    if total_read_bases is not None and not is_meta and user_asm_coverage is None:
        if genome_size is not None and genome_size > 0:
            est_cov = total_read_bases // genome_size
            raw_budget_cov = max_asm_bases // genome_size
            if total_read_bases > max_asm_bases and est_cov > 25:
                # Preserve at least 25x coverage floor to avoid fragmenting assemblies.
                recommended_asm_coverage = max(25, min(int(est_cov), int(raw_budget_cov)))
                if recommended_asm_coverage < est_cov:
                    downsampling_active = True
                    target_asm_bases = genome_size * recommended_asm_coverage
                if raw_budget_cov < 25:
                    warning_msg = (
                        "Advisory budget ({0}) is tight for genome size {1} bp; "
                        "clamping automatic --asm-coverage to safe floor 25x."
                        .format(format_mib_or_gib(budget_bytes), genome_size)
                    )
        else:
            if total_read_bases > max_asm_bases:
                downsampling_active = True
                target_asm_bases = max_asm_bases

    return MemoryBudgetPlan(
        budget_bytes=budget_bytes,
        minimap_batch_arg=minimap_batch_arg,
        minimap_index_arg=minimap_index_arg,
        samtools_sort_threads=sort_threads,
        samtools_sort_mem_arg=samtools_sort_mem_arg,
        py_workers=py_workers,
        chunk_size=chunk_size,
        max_read_coverage=max_read_cov,
        bytes_per_asm_base=bytes_per_base,
        max_asm_bases=max_asm_bases,
        recommended_asm_coverage=recommended_asm_coverage,
        target_asm_bases=target_asm_bases,
        downsampling_active=downsampling_active,
        warning_msg=warning_msg,
    )


def log_budget_plan(plan, total_read_bases=None, genome_size=None, user_asm_coverage=None, is_meta=False):
    logger.info(
        "[HuskyAsm] Advisory memory budget: %s (soft scheduling; OS RSS is not hard-capped)",
        format_mib_or_gib(plan.budget_bytes),
    )
    logger.info(
        "[HuskyAsm] Budget alignment/sort limits: minimap2 -K %s -I %s, samtools sort -@ %d -m %s",
        plan.minimap_batch_arg,
        plan.minimap_index_arg,
        plan.samtools_sort_threads,
        plan.samtools_sort_mem_arg,
    )
    logger.info(
        "[HuskyAsm] Budget polishing limits: workers=%d, chunk_size=%d bp, max_read_coverage=%d",
        plan.py_workers,
        plan.chunk_size,
        plan.max_read_coverage,
    )
    if total_read_bases is not None:
        est_asm_bytes = total_read_bases * plan.bytes_per_asm_base
        if user_asm_coverage is not None:
            logger.info(
                "[HuskyAsm] Budget assembly coverage: keeping explicit --asm-coverage %dx",
                user_asm_coverage,
            )
        elif is_meta:
            logger.info(
                "[HuskyAsm] Budget assembly coverage: skipped automatic downsampling in --meta mode",
            )
        elif plan.downsampling_active and plan.recommended_asm_coverage is not None:
            logger.info(
                "[HuskyAsm] Budget assembly coverage: setting automatic --asm-coverage=%dx "
                "(target %d bp <= ceiling %d bp at %d B/base)",
                plan.recommended_asm_coverage,
                plan.target_asm_bases,
                plan.max_asm_bases,
                plan.bytes_per_asm_base,
            )
        elif plan.downsampling_active and plan.target_asm_bases is not None:
            logger.info(
                "[HuskyAsm] Budget assembly base cap: downsampling longest reads to %d bp "
                "(input %d bp exceeds ceiling %d bp at %d B/base; pass --genome-size for coverage-based cap)",
                plan.target_asm_bases,
                total_read_bases,
                plan.max_asm_bases,
                plan.bytes_per_asm_base,
            )
        else:
            logger.info(
                "[HuskyAsm] Budget assembly coverage: full read set (%d bp, est %s) fits within "
                "55%% assembly ceiling (%d bp at %d B/base); no read downsampling needed",
                total_read_bases,
                format_mib_or_gib(est_asm_bytes),
                plan.max_asm_bases,
                plan.bytes_per_asm_base,
            )
    if plan.warning_msg:
        logger.warning("[HuskyAsm] %s", plan.warning_msg)
