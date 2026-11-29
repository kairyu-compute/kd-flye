#!/usr/bin/env python3
"""Structural, semantic, and memory-budget parity verification for HuskyAsm 0.1.0rc1."""

from __future__ import annotations

import argparse
import gzip
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from huskyasm.utils.memory_budget import derive_budget_plan, parse_memory_budget
from huskyasm.utils.utils import which

COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def mutate_read(rng: random.Random, seq: str, sub_rate: float = 0.005, indel_rate: float = 0.002) -> str:
    bases = ("A", "C", "G", "T")
    out = []
    for ch in seq:
        r = rng.random()
        if r < sub_rate:
            alts = [b for b in bases if b != ch]
            out.append(alts[rng.randrange(3)])
        elif r < sub_rate + indel_rate * 0.5:
            # deletion
            continue
        elif r < sub_rate + indel_rate:
            # insertion
            out.append(ch)
            out.append(bases[rng.randrange(4)])
        else:
            out.append(ch)
    return "".join(out)


def generate_compact_fixture(work_dir: Path, ref_len: int = 150_000, coverage: int = 35, seed: int = 20261129) -> tuple[Path, Path]:
    rng = random.Random(seed)
    bases = "ACGT"
    seq_list = [bases[rng.randrange(4)] for _ in range(ref_len)]
    # Add a 2 kb direct repeat inside the circular chromosome
    seq_list[90_000:92_000] = seq_list[30_000:32_000]
    ref_seq = "".join(seq_list)

    ref_fa = work_dir / "ci_ref_150kb.fa"
    with open(ref_fa, "w", encoding="utf-8") as fh:
        fh.write(">ci_contig1\n")
        for i in range(0, len(ref_seq), 80):
            fh.write(ref_seq[i : i + 80] + "\n")

    circ = ref_seq + ref_seq[:15_000]
    num_reads = int((ref_len * coverage) // 9000)
    reads_fq = work_dir / "ci_reads_150kb.fastq.gz"
    with gzip.open(reads_fq, "wt", compresslevel=3, encoding="utf-8") as fh:
        for idx in range(num_reads):
            rlen = rng.randint(8000, 10000)
            start = rng.randrange(ref_len)
            sub = circ[start : start + rlen]
            if idx & 1:
                sub = revcomp(sub)
            mut = mutate_read(rng, sub, sub_rate=0.004, indel_rate=0.002)
            fh.write(f"@ciread_{idx:05d}\n{mut}\n+\n{'I' * len(mut)}\n")

    return ref_fa, reads_fq


def read_fasta_lengths(path: Path) -> list[tuple[str, int]]:
    records: list[tuple[str, int]] = []
    name = None
    cur_len = 0
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, cur_len))
                name = line[1:].split()[0]
                cur_len = 0
            else:
                cur_len += len(line)
    if name is not None:
        records.append((name, cur_len))
    return records


def parse_assembly_info(path: Path) -> list[dict]:
    rows = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.strip().split("\t")
            rows.append({
                "seq_name": parts[0],
                "length": int(parts[1]),
                "coverage": int(parts[2]),
                "circular": parts[3],
            })
    return rows


def evaluate_assembly_against_ref(asm_fa: Path, ref_fa: Path, minimap2_bin: str) -> dict:
    ref_recs = read_fasta_lengths(ref_fa)
    asm_recs = read_fasta_lengths(asm_fa)
    ref_total = sum(length for _, length in ref_recs)
    asm_total = sum(length for _, length in asm_recs)

    proc = subprocess.run(
        [minimap2_bin, "-c", "-x", "asm5", str(ref_fa), str(asm_fa)],
        capture_output=True,
        text=True,
        check=True,
    )

    covered_intervals: list[tuple[int, int]] = []
    total_matches = 0
    total_aln_block = 0
    primary_count = 0
    for line in proc.stdout.splitlines():
        if not line.strip():
            continue
        cols = line.split("\t")
        if len(cols) < 12:
            continue
        # Skip secondary hits if marked tp:A:S
        is_sec = any(c == "tp:A:S" for c in cols[12:])
        if is_sec:
            continue
        tstart = int(cols[7])
        tend = int(cols[8])
        nmatch = int(cols[9])
        blen = int(cols[10])
        covered_intervals.append((tstart, tend))
        total_matches += nmatch
        total_aln_block += blen
        primary_count += 1

    # Merge covered intervals on reference
    covered_intervals.sort()
    merged: list[tuple[int, int]] = []
    for s, e in covered_intervals:
        if not merged or s > merged[-1][1]:
            merged.append((s, e))
        else:
            merged[-1] = (merged[-1][0], max(merged[-1][1], e))
    covered_bp = sum(e - s for s, e in merged)

    identity = (total_matches / total_aln_block) if total_aln_block > 0 else 0.0
    ref_coverage = (covered_bp / ref_total) if ref_total > 0 else 0.0
    length_ratio = (asm_total / ref_total) if ref_total > 0 else 0.0

    return {
        "num_contigs": len(asm_recs),
        "asm_total_bp": asm_total,
        "ref_total_bp": ref_total,
        "length_ratio": round(length_ratio, 6),
        "identity": round(identity, 6),
        "ref_coverage": round(ref_coverage, 6),
        "aligned_matches": total_matches,
        "aligned_block_bp": total_aln_block,
        "covered_ref_bp": covered_bp,
        "paf_primary_records": primary_count,
    }


def check_memory_budget_unit_tests() -> None:
    assert parse_memory_budget("512M") == 512 * 1024 ** 2
    assert parse_memory_budget("2G") == 2 * 1024 ** 3
    assert parse_memory_budget("8GiB") == 8 * 1024 ** 3
    assert parse_memory_budget("16G") == 16 * 1024 ** 3

    try:
        parse_memory_budget("64M")
        raise AssertionError("Expected ValueError for budget below 128M")
    except ValueError:
        pass

    # Verify automatic --asm-coverage derivation for a 5 Mb genome at 100x on an 8G laptop
    plan_8g = derive_budget_plan(
        budget_bytes=8 * 1024 ** 3,
        num_threads=8,
        read_type="hifi",
        total_read_bases=500_000_000,
        genome_size=5_000_000,
    )
    assert plan_8g.downsampling_active is True
    assert plan_8g.recommended_asm_coverage is not None
    assert 25 <= plan_8g.recommended_asm_coverage < 100
    assert plan_8g.samtools_sort_threads <= 4

    # Verify tight 512M budget caps sort threads and worker count
    plan_512m = derive_budget_plan(
        budget_bytes=512 * 1024 ** 2,
        num_threads=8,
        read_type="nano_hq",
        total_read_bases=20_000_000,
        genome_size=400_000,
    )
    assert plan_512m.samtools_sort_threads <= 2
    assert plan_512m.py_workers <= 2
    assert plan_512m.chunk_size == 250000


def assert_metrics(label: str, metrics: dict, info_rows: list[dict], expected_len: int, min_id: float, min_cov: float) -> None:
    lo = int(expected_len * 0.995)
    hi = int(expected_len * 1.005)
    if metrics["num_contigs"] != 1:
        raise AssertionError(f"[{label}] expected 1 contig, got {metrics['num_contigs']}: {metrics}")
    if not (lo <= metrics["asm_total_bp"] <= hi):
        raise AssertionError(f"[{label}] contig length {metrics['asm_total_bp']} outside [{lo}, {hi}]")
    if metrics["identity"] < min_id:
        raise AssertionError(f"[{label}] identity {metrics['identity']} < {min_id}")
    if metrics["ref_coverage"] < min_cov:
        raise AssertionError(f"[{label}] ref_coverage {metrics['ref_coverage']} < {min_cov}")
    if not info_rows or info_rows[0]["circular"] != "Y":
        raise AssertionError(f"[{label}] expected circular contig (circ=Y), got {info_rows}")


def resolve_minimap2(huskyasm_bin: str) -> str:
    bin_dir = Path(huskyasm_bin).resolve().parent
    bundled = bin_dir / "huskyasm-minimap2"
    if bundled.is_file():
        return str(bundled)
    found = which("huskyasm-minimap2") or shutil.which("minimap2")
    if not found:
        raise RuntimeError("Could not locate huskyasm-minimap2 or minimap2")
    return found


def run_huskyasm(huskyasm_bin: str, args: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run([huskyasm_bin, *args], capture_output=True, text=True, check=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify HuskyAsm 0.1.0rc1 structural and semantic parity.")
    parser.add_argument("--mode", choices=["ci", "parity"], default="ci")
    parser.add_argument("--huskyasm", default=shutil.which("huskyasm") or str(Path(__file__).resolve().parents[1] / "bin" / "huskyasm"))
    parser.add_argument("--stock-flye", default=None, help="Path to stock Flye 2.9.7 executable (required in parity mode)")
    parser.add_argument("--reads", type=Path, default=None, help="Input reads FASTQ.gz (parity mode)")
    parser.add_argument("--ref", type=Path, default=None, help="Reference FASTA (parity mode)")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--json-out", type=Path, default=None)
    args = parser.parse_args()

    check_memory_budget_unit_tests()

    # Check --version works cleanly
    ver_proc = run_huskyasm(args.huskyasm, ["--version"])
    ver_out = (ver_proc.stdout or ver_proc.stderr).strip()
    if "0.1.0rc1" not in ver_out:
        raise AssertionError(f"Unexpected huskyasm --version output: {ver_out!r}")

    minimap2_bin = resolve_minimap2(args.huskyasm)
    report: dict = {
        "mode": args.mode,
        "version": ver_out,
        "threads": args.threads,
        "runs": {},
    }

    with tempfile.TemporaryDirectory(prefix="huskyasm_parity_") as tmp:
        tmp_path = Path(tmp)
        if args.mode == "ci":
            ref_fa, reads_fq = generate_compact_fixture(tmp_path, ref_len=150_000, coverage=35)
            expected_len = 150_000
            min_id = 0.995
            min_cov = 0.995

            out_hq = tmp_path / "husky_nanohq"
            run_huskyasm(
                args.huskyasm,
                ["--nano-hq", str(reads_fq), "--out-dir", str(out_hq), "-t", str(args.threads)],
            )
            m_hq = evaluate_assembly_against_ref(out_hq / "assembly.fasta", ref_fa, minimap2_bin)
            info_hq = parse_assembly_info(out_hq / "assembly_info.txt")
            assert_metrics("ci_husky_nanohq", m_hq, info_hq, expected_len, min_id, min_cov)
            report["runs"]["ci_husky_nanohq"] = {"metrics": m_hq, "info": info_hq}

            out_budget = tmp_path / "husky_hifi_budget2g"
            run_huskyasm(
                args.huskyasm,
                [
                    "--pacbio-hifi", str(reads_fq),
                    "--read-error", "0.03",
                    "--genome-size", "150k",
                    "--memory-budget", "2G",
                    "--out-dir", str(out_budget),
                    "-t", str(args.threads),
                ],
            )
            log_text = (out_budget / "flye.log").read_text(encoding="utf-8")
            if "[HuskyAsm] Advisory memory budget: 2G" not in log_text:
                raise AssertionError("Expected transparent memory-budget derivation in flye.log")
            m_bud = evaluate_assembly_against_ref(out_budget / "assembly.fasta", ref_fa, minimap2_bin)
            info_bud = parse_assembly_info(out_budget / "assembly_info.txt")
            assert_metrics("ci_husky_hifi_budget2g", m_bud, info_bud, expected_len, min_id, min_cov)
            report["runs"]["ci_husky_hifi_budget2g"] = {"metrics": m_bud, "info": info_bud}

        else:
            if not args.reads or not args.ref or not args.stock_flye:
                raise SystemExit("--mode parity requires --reads, --ref, and --stock-flye")
            expected_len = sum(length for _, length in read_fasta_lengths(args.ref))
            min_id = 0.998
            min_cov = 0.995

            # 1. Stock Flye 2.9.7 (--nano-hq)
            out_stock = tmp_path / "stock_nanohq"
            subprocess.run(
                [sys.executable, args.stock_flye, "--nano-hq", str(args.reads), "--out-dir", str(out_stock), "-t", str(args.threads)],
                capture_output=True,
                text=True,
                check=True,
            )
            m_stock = evaluate_assembly_against_ref(out_stock / "assembly.fasta", args.ref, minimap2_bin)
            info_stock = parse_assembly_info(out_stock / "assembly_info.txt")
            assert_metrics("stock_flye_nanohq", m_stock, info_stock, expected_len, min_id, min_cov)
            report["runs"]["stock_flye_nanohq"] = {"metrics": m_stock, "info": info_stock}

            # 2. HuskyAsm 0.1.0rc1 (--nano-hq)
            out_husky = tmp_path / "husky_nanohq"
            run_huskyasm(
                args.huskyasm,
                ["--nano-hq", str(args.reads), "--out-dir", str(out_husky), "-t", str(args.threads)],
            )
            m_husky = evaluate_assembly_against_ref(out_husky / "assembly.fasta", args.ref, minimap2_bin)
            info_husky = parse_assembly_info(out_husky / "assembly_info.txt")
            assert_metrics("huskyasm_nanohq", m_husky, info_husky, expected_len, min_id, min_cov)
            report["runs"]["huskyasm_nanohq"] = {"metrics": m_husky, "info": info_husky}

            # 3. HuskyAsm 0.1.0rc1 (--pacbio-hifi --read-error 0.03 --memory-budget 2G)
            out_bud = tmp_path / "husky_hifi_budget2g"
            run_huskyasm(
                args.huskyasm,
                [
                    "--pacbio-hifi", str(args.reads),
                    "--read-error", "0.03",
                    "--genome-size", str(expected_len),
                    "--memory-budget", "2G",
                    "--out-dir", str(out_bud),
                    "-t", str(args.threads),
                ],
            )
            log_text = (out_bud / "flye.log").read_text(encoding="utf-8")
            if "[HuskyAsm] Advisory memory budget: 2G" not in log_text:
                raise AssertionError("Expected transparent memory-budget derivation in flye.log")
            m_bud = evaluate_assembly_against_ref(out_bud / "assembly.fasta", args.ref, minimap2_bin)
            info_bud = parse_assembly_info(out_bud / "assembly_info.txt")
            assert_metrics("huskyasm_hifi_budget2g", m_bud, info_bud, expected_len, min_id, min_cov)
            report["runs"]["huskyasm_hifi_budget2g"] = {"metrics": m_bud, "info": info_bud}

            # 4. Also verify direct assembly-to-assembly identity (HuskyAsm vs Stock Flye)
            vs_stock = evaluate_assembly_against_ref(out_husky / "assembly.fasta", out_stock / "assembly.fasta", minimap2_bin)
            if vs_stock["identity"] < 0.998 or vs_stock["ref_coverage"] < 0.995:
                raise AssertionError(f"HuskyAsm vs stock Flye parity failed: {vs_stock}")
            report["husky_vs_stock"] = vs_stock

    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print(json.dumps(report, indent=2))
    print("PARITY CHECK PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
