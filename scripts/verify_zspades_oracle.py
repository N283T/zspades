#!/usr/bin/env python3
"""Independent verification & benchmark suite for zspades.

Simulates Illumina paired-end datasets on 50-500 kb genomes with:
  - exact direct and inverted repeats (40-300 bp)
  - minority SNP branches (bubble collapse test)
  - 0.5-1.0% substitution errors with realistic Phred qualities
  - 30-50x paired-end coverage (gzipped FASTQ inputs)

Verifies:
  1. >95% error reduction via spectral k-mer error correction
  2. >99.5% genome fraction and 0 misassemblies with multi-k + PE scaffolding
  3. Strict GFA v1.0 validity (S/L/kc:i: and exact (k-1)-mer overlaps)
  4. Bit-identical 1-thread vs 8-thread determinism
  5. Large-k multi-k pipeline (k=21,55,77,101 exercising Kmer64/128/256)
  6. Throughput (reads/s, Mbp/s) and peak RSS
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import random
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def random_dna(rng: random.Random, length: int) -> str:
    return "".join(rng.choices("ACGT", k=length))


def mutate_seq(
    rng: random.Random, seq: str, err_rate: float
) -> Tuple[str, str, int]:
    """Apply substitution errors with realistic Phred+33 scores."""
    bases = list(seq)
    quals = []
    n_err = 0
    for i, b in enumerate(bases):
        if rng.random() < err_rate:
            alts = [x for x in "ACGT" if x != b]
            bases[i] = rng.choice(alts)
            quals.append(chr(33 + rng.randint(12, 22)))
            n_err += 1
        else:
            quals.append(chr(33 + rng.randint(34, 40)))
    return "".join(bases), "".join(quals), n_err


def read_fasta(path: Path) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    header: Optional[str] = None
    chunks: List[str] = []
    with path.open() as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks)))
                header = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.upper())
        if header is not None:
            records.append((header, "".join(chunks)))
    return records


def read_fastq(path: Path) -> List[Tuple[str, str, str]]:
    opener = gzip.open if str(path).endswith(".gz") else open
    recs: List[Tuple[str, str, str]] = []
    with opener(path, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            s = fh.readline().strip()
            fh.readline()
            q = fh.readline().strip()
            recs.append((h.strip()[1:], s, q))
    return recs


def build_genome_with_repeats(
    rng: random.Random,
    length: int,
    repeat_specs: List[Tuple[int, bool]],
) -> Tuple[str, List[Tuple[int, int, int, bool]]]:
    """Generate random genome with planted exact direct/inverted repeats.

    repeat_specs: list of (repeat_len, is_inverted)
    Returns (genome, list of (pos1, pos2, rlen, is_inverted)).
    """
    buf = list(random_dna(rng, length))
    placed: List[Tuple[int, int, int, bool]] = []
    spacing = length // (len(repeat_specs) * 2 + 2)
    cursor = spacing
    for rlen, inv in repeat_specs:
        p1 = cursor
        p2 = p1 + max(rlen + 900, spacing)
        if p2 + rlen >= length - 500:
            break
        rep = "".join(buf[p1 : p1 + rlen])
        copy = revcomp(rep) if inv else rep
        buf[p2 : p2 + rlen] = list(copy)
        placed.append((p1, p2, rlen, inv))
        cursor = p2 + rlen + max(900, spacing // 2)
    return "".join(buf), placed


def simulate_pe_reads(
    rng: random.Random,
    genome: str,
    r1_path: Path,
    r2_path: Path,
    coverage: float,
    read_len: int,
    insert_mean: int,
    insert_sd: int,
    err_rate: float,
    snp_positions: Optional[List[Tuple[int, str]]] = None,
) -> Tuple[int, int, List[str], List[str]]:
    """Generate gzipped Illumina FR paired-end reads and return exact truth sequences."""
    glen = len(genome)
    n_pairs = int(round((coverage * glen) / (2 * read_len)))
    truth_r1: List[str] = []
    truth_r2: List[str] = []
    total_err = 0

    snp_map: Dict[int, str] = {}
    if snp_positions:
        for pos, alt in snp_positions:
            snp_map[pos] = alt

    with gzip.open(r1_path, "wt") as f1, gzip.open(r2_path, "wt") as f2:
        for i in range(n_pairs):
            isize = int(round(rng.gauss(insert_mean, insert_sd)))
            isize = max(read_len + 20, min(insert_mean + 4 * insert_sd, isize))
            # Guarantee both genome ends are covered by at least one read.
            if i == 0:
                start = 0
            elif i == 1:
                start = glen - isize
            else:
                start = rng.randint(0, glen - isize)
            frag = genome[start : start + isize]
            # Minority 10% SNP variant injection (creates real bubbles in the cDBG).
            if snp_map and rng.random() < 0.12:
                flist = list(frag)
                changed = False
                for p, alt in snp_map.items():
                    if start <= p < start + isize:
                        flist[p - start] = alt
                        changed = True
                if changed:
                    frag = "".join(flist)

            t1 = frag[:read_len]
            t2 = revcomp(frag[-read_len:])
            truth_r1.append(t1)
            truth_r2.append(t2)

            s1, q1, e1 = mutate_seq(rng, t1, err_rate)
            s2, q2, e2 = mutate_seq(rng, t2, err_rate)
            total_err += e1 + e2

            f1.write(f"@r{i}/1\n{s1}\n+\n{q1}\n")
            f2.write(f"@r{i}/2\n{s2}\n+\n{q2}\n")

    return n_pairs * 2, total_err, truth_r1, truth_r2


def validate_gfa(gfa_path: Path, expected_k: int) -> Tuple[int, int, str]:
    """Validate GFA v1.0 header, segments (LN/kc:i:), and exact (k-1)-mer link overlaps."""
    segs: Dict[str, str] = {}
    n_links = 0
    ov = expected_k - 1
    saw_header = False

    with gfa_path.open() as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            rtype = parts[0]
            if rtype == "H":
                saw_header = True
            elif rtype == "S":
                if len(parts) < 4:
                    return 0, 0, f"line {lineno}: malformed S record"
                sid, seq = parts[1], parts[2].upper()
                if not re.fullmatch(r"[ACGTN]+", seq):
                    return 0, 0, f"line {lineno}: invalid DNA chars in S {sid}"
                tags = dict(t.split(":", 1) for t in parts[3:] if ":" in t)
                if "LN" not in tags or "kc" not in tags:
                    return 0, 0, f"line {lineno}: missing LN:i: or kc:i: tag in S {sid}"
                ln = int(tags["LN"].split(":")[1])
                kc = int(tags["kc"].split(":")[1])
                if ln != len(seq):
                    return 0, 0, f"line {lineno}: LN={ln} != len(seq)={len(seq)}"
                if kc <= 0:
                    return 0, 0, f"line {lineno}: kc={kc} <= 0"
                segs[sid] = seq
            elif rtype == "L":
                if len(parts) < 6:
                    return 0, 0, f"line {lineno}: malformed L record"
                s1, o1, s2, o2, cigar = parts[1:6]
                if s1 not in segs or s2 not in segs:
                    return 0, 0, f"line {lineno}: L references unknown segment {s1}->{s2}"
                if cigar != f"{ov}M":
                    return 0, 0, f"line {lineno}: expected {ov}M overlap, got {cigar}"
                seq1 = segs[s1] if o1 == "+" else revcomp(segs[s1])
                seq2 = segs[s2] if o2 == "+" else revcomp(segs[s2])
                if seq1[-ov:] != seq2[:ov]:
                    return 0, 0, f"line {lineno}: overlap mismatch {s1}{o1}->{s2}{o2}"
                n_links += 1

    if not saw_header:
        return 0, 0, "missing GFA H header"
    if not segs:
        return 0, 0, "no S segments in GFA"
    return len(segs), n_links, "ok"


def evaluate_assembly(
    reference: str,
    scaffolds: List[Tuple[str, str]],
    anchor_k: int = 31,
) -> Dict[str, object]:
    """Evaluate genome fraction (%) and misassemblies via exact unique-anchor alignment.

    Splits scaffolds at N-gaps into contiguous ungapped blocks, checks each block aligns
    collinearly as an exact substring (allowing <=0.1% mismatch tolerance via anchors) of
    reference or revcomp(reference), and verifies gap order across N-gaps.
    """
    ref_rc = revcomp(reference)
    glen = len(reference)
    covered = bytearray(glen)
    misassemblies = 0
    exact_matches = 0
    unaligned_blocks = 0
    total_blocks = 0

    # Index all reference anchor k-mers (mapping k-mer -> list of (pos, is_rc)).
    ref_idx: Dict[str, List[Tuple[int, bool]]] = {}
    for i in range(glen - anchor_k + 1):
        km = reference[i : i + anchor_k]
        ref_idx.setdefault(km, []).append((i, False))
        rkm = revcomp(km)
        if rkm != km:
            ref_idx.setdefault(rkm, []).append((i, True))

    for _, scaf in scaffolds:
        parts = [p for p in re.split(r"N+", scaf.upper()) if len(p) >= anchor_k]
        prev_end: Optional[Tuple[int, bool]] = None
        for part in parts:
            total_blocks += 1
            # Fast exact substring match check first.
            pos_f = reference.find(part)
            if pos_f != -1:
                for p in range(pos_f, pos_f + len(part)):
                    covered[p] = 1
                exact_matches += 1
                if prev_end is not None:
                    pe, p_rc = prev_end
                    if p_rc or pos_f < pe - 200 or pos_f - pe > 2000:
                        misassemblies += 1
                prev_end = (pos_f + len(part), False)
                continue
            pos_r = ref_rc.find(part)
            if pos_r != -1:
                orig_start = glen - (pos_r + len(part))
                orig_end = glen - pos_r
                for p in range(orig_start, orig_end):
                    covered[p] = 1
                exact_matches += 1
                if prev_end is not None:
                    pe, p_rc = prev_end
                    if (not p_rc) or orig_end > pe + 200 or pe - orig_end > 2000:
                        misassemblies += 1
                prev_end = (orig_start, True)
                continue

            # Fallback: tile exact anchor k-mers and check strict collinearity.
            hits_fwd: List[Tuple[int, int]] = []
            hits_rev: List[Tuple[int, int]] = []
            for j in range(0, len(part) - anchor_k + 1, 1):
                km = part[j : j + anchor_k]
                locs = ref_idx.get(km)
                if not locs or len(locs) > 4:
                    continue
                for rpos, is_rc in locs:
                    if not is_rc:
                        hits_fwd.append((j, rpos))
                    else:
                        hits_rev.append((j, rpos))

            # Check if a single offset covers almost all anchors.
            def best_offset(hits: List[Tuple[int, int]], is_rc: bool) -> Tuple[int, int]:
                if not hits:
                    return 0, 0
                counts: Dict[int, int] = {}
                for j, rpos in hits:
                    off = (rpos - j) if not is_rc else (rpos + j)
                    counts[off] = counts.get(off, 0) + 1
                off, cnt = max(counts.items(), key=lambda kv: kv[1])
                return off, cnt

            off_f, cnt_f = best_offset(hits_fwd, False)
            off_r, cnt_r = best_offset(hits_rev, True)
            best_cnt = max(cnt_f, cnt_r)
            if best_cnt == 0:
                unaligned_blocks += 1
                misassemblies += 1
                continue
            is_rc = cnt_r > cnt_f
            off = off_r if is_rc else off_f
            # Check for substantial collinear break (misassembly).
            expected_n = len(part) - anchor_k + 1
            if best_cnt < 0.85 * expected_n:
                misassemblies += 1
            # Mark covered bases matching the dominant offset.
            for j, rpos in (hits_rev if is_rc else hits_fwd):
                cur_off = (rpos + j) if is_rc else (rpos - j)
                if abs(cur_off - off) <= 5:
                    for p in range(rpos, min(glen, rpos + anchor_k)):
                        covered[p] = 1

    gf = 100.0 * sum(covered) / glen
    return {
        "genome_fraction": gf,
        "misassemblies": misassemblies,
        "exact_blocks": exact_matches,
        "total_blocks": total_blocks,
        "unaligned_blocks": unaligned_blocks,
    }


def run_zspades(
    cmd: List[str],
) -> Tuple[float, int, str]:
    """Run zspades and return (wall_seconds, peak_rss_bytes, stderr)."""
    use_mac_time = sys.platform == "darwin" and Path("/usr/bin/time").exists()
    full_cmd = (["/usr/bin/time", "-l"] + cmd) if use_mac_time else cmd
    t0 = time.perf_counter()
    proc = subprocess.run(full_cmd, capture_output=True, text=True, check=False)
    elapsed = time.perf_counter() - t0
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command failed ({proc.returncode}): {' '.join(cmd)}\n"
            f"stdout: {proc.stdout}\nstderr: {proc.stderr}"
        )
    peak_rss = 0
    if use_mac_time:
        m = re.search(r"(\d+)\s+maximum resident set size", proc.stderr)
        if m:
            peak_rss = int(m.group(1))
    return elapsed, peak_rss, proc.stderr


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run_scenario(
    bin_path: Path,
    tmpdir: Path,
    name: str,
    seed: int,
    genome_len: int,
    repeats: List[Tuple[int, bool]],
    coverage: float,
    read_len: int,
    insert_mean: int,
    insert_sd: int,
    err_rate: float,
    k_spec: str,
    n_snps: int = 0,
    check_determinism: bool = False,
) -> Dict[str, object]:
    rng = random.Random(seed)
    genome, placed = build_genome_with_repeats(rng, genome_len, repeats)
    snps: List[Tuple[int, str]] = []
    if n_snps > 0:
        # Place SNPs outside repeat regions.
        rep_ranges = [(p1, p1 + rl) for p1, _, rl, _ in placed] + [
            (p2, p2 + rl) for _, p2, rl, _ in placed
        ]
        while len(snps) < n_snps:
            p = rng.randint(500, genome_len - 500)
            if any(a - 100 <= p <= b + 100 for a, b in rep_ranges):
                continue
            alt = rng.choice([x for x in "ACGT" if x != genome[p]])
            snps.append((p, alt))

    sdir = tmpdir / name
    sdir.mkdir(parents=True, exist_ok=True)
    r1_gz = sdir / "R1.fq.gz"
    r2_gz = sdir / "R2.fq.gz"
    n_reads, injected_errors, truth_r1, truth_r2 = simulate_pe_reads(
        rng,
        genome,
        r1_gz,
        r2_gz,
        coverage,
        read_len,
        insert_mean,
        insert_sd,
        err_rate,
        snps,
    )

    out8 = sdir / "out_t8"
    cmd8 = [
        str(bin_path),
        "assemble",
        "-1",
        str(r1_gz),
        "-2",
        str(r2_gz),
        "-o",
        str(out8),
        "-k",
        k_spec,
        "--threads",
        "8",
        "--emit-corrected",
    ]
    elapsed8, rss8, _ = run_zspades(cmd8)

    # Measure error reduction against true error-free reads.
    corr_r1 = read_fastq(out8 / "corrected_1.fastq")
    corr_r2 = read_fastq(out8 / "corrected_2.fastq")
    rem_err = 0
    for (_, s, _), t in zip(corr_r1, truth_r1):
        rem_err += sum(1 for a, b in zip(s, t) if a != b)
    for (_, s, _), t in zip(corr_r2, truth_r2):
        rem_err += sum(1 for a, b in zip(s, t) if a != b)
    err_reduction = 100.0 * (1.0 - rem_err / max(1, injected_errors))

    # GFA validation
    k_final = int(k_spec.split(",")[-1])
    gfa_segs, gfa_links, gfa_status = validate_gfa(out8 / "assembly_graph.gfa", k_final)

    # Assembly quality
    scaffolds = read_fasta(out8 / "scaffolds.fasta")
    eval_res = evaluate_assembly(genome, scaffolds, anchor_k=31)
    stats = json.loads((out8 / "stats.json").read_text())

    # 1 vs 8 thread determinism
    deterministic = True
    elapsed1 = 0.0
    if check_determinism:
        out1 = sdir / "out_t1"
        cmd1 = [
            str(bin_path),
            "assemble",
            "-1",
            str(r1_gz),
            "-2",
            str(r2_gz),
            "-o",
            str(out1),
            "-k",
            k_spec,
            "--threads",
            "1",
        ]
        elapsed1, _, _ = run_zspades(cmd1)
        for fname in ("contigs.fasta", "scaffolds.fasta", "assembly_graph.gfa"):
            if sha256_file(out1 / fname) != sha256_file(out8 / fname):
                deterministic = False
        s1 = json.loads((out1 / "stats.json").read_text())
        s8 = dict(stats)
        s1.pop("threads", None)
        s8.pop("threads", None)
        if s1 != s8:
            deterministic = False

    total_bp = n_reads * read_len
    reads_per_s = n_reads / max(1e-6, elapsed8)
    mbp_per_s = (total_bp / 1e6) / max(1e-6, elapsed8)

    return {
        "name": name,
        "genome_kb": genome_len / 1000.0,
        "k_spec": k_spec,
        "coverage": coverage,
        "err_rate_pct": err_rate * 100.0,
        "injected_errors": injected_errors,
        "remaining_errors": rem_err,
        "error_reduction_pct": err_reduction,
        "scaffolds": stats["scaffolds"]["contig_count"],
        "n50": stats["scaffolds"]["n50"],
        "l50": stats["scaffolds"]["l50"],
        "total_bp": stats["scaffolds"]["total_bp"],
        "genome_fraction": eval_res["genome_fraction"],
        "misassemblies": eval_res["misassemblies"],
        "repeats_resolved": stats["repeats_resolved"],
        "bubbles_collapsed": stats["bubbles_collapsed"],
        "tips_clipped": stats["tips_clipped"],
        "insert_median": stats["insert_median"],
        "insert_mad": stats["insert_mad"],
        "gfa_segs": gfa_segs,
        "gfa_links": gfa_links,
        "gfa_status": gfa_status,
        "deterministic_1v8": deterministic if check_determinism else None,
        "elapsed_t8_s": elapsed8,
        "elapsed_t1_s": elapsed1 if check_determinism else None,
        "reads_per_s": reads_per_s,
        "mbp_per_s": mbp_per_s,
        "peak_rss_mb": rss8 / (1024 * 1024),
        "r1_gz": r1_gz,
        "scaffolds_fa": out8 / "scaffolds.fasta",
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify zspades against simulated Illumina benchmarks.")
    default_bin = Path(__file__).resolve().parent.parent / "zig-out" / "bin" / "zspades"
    parser.add_argument("--bin", type=Path, default=default_bin, help="Path to zspades binary")
    args = parser.parse_args()

    if not args.bin.exists():
        print(f"ERROR: zspades binary not found at {args.bin}", file=sys.stderr)
        return 1

    failures: List[str] = []
    results: List[Dict[str, object]] = []

    with tempfile.TemporaryDirectory(prefix="zspades_oracle_") as td:
        tmpdir = Path(td)

        scenarios = [
            dict(
                name="50kb_dir_inv_repeats",
                seed=101,
                genome_len=50_000,
                repeats=[(40, False), (120, False), (240, True)],
                coverage=40.0,
                read_len=125,
                insert_mean=480,
                insert_sd=35,
                err_rate=0.005,
                k_spec="21,33,55",
                n_snps=6,
                check_determinism=True,
            ),
            dict(
                name="100kb_snps_1pct_err",
                seed=202,
                genome_len=100_000,
                repeats=[(60, False), (180, False), (280, False)],
                coverage=40.0,
                read_len=125,
                insert_mean=520,
                insert_sd=40,
                err_rate=0.010,
                k_spec="21,33,55",
                n_snps=10,
                check_determinism=True,
            ),
            dict(
                name="200kb_50x_repeats",
                seed=303,
                genome_len=200_000,
                repeats=[(45, False), (150, True), (300, False)],
                coverage=50.0,
                read_len=150,
                insert_mean=550,
                insert_sd=40,
                err_rate=0.008,
                k_spec="21,33,55",
                n_snps=8,
                check_determinism=False,
            ),
            dict(
                name="50kb_largek_101",
                seed=404,
                genome_len=50_000,
                repeats=[(80, False)],
                coverage=40.0,
                read_len=150,
                insert_mean=450,
                insert_sd=30,
                err_rate=0.005,
                k_spec="21,55,77,101",
                n_snps=0,
                check_determinism=False,
            ),
            dict(
                name="500kb_bacterial_stress",
                seed=505,
                genome_len=500_000,
                repeats=[(60, False), (150, True), (240, False), (320, True)],
                coverage=40.0,
                read_len=150,
                insert_mean=550,
                insert_sd=40,
                err_rate=0.008,
                k_spec="21,33,55",
                n_snps=15,
                check_determinism=True,
            ),
        ]

        for sc in scenarios:
            res = run_scenario(args.bin, tmpdir, **sc)
            results.append(res)

            # Check assertions
            if res["error_reduction_pct"] < 95.0:
                failures.append(f"{res['name']}: error reduction {res['error_reduction_pct']:.2f}% < 95%")
            if res["genome_fraction"] < 99.5:
                failures.append(f"{res['name']}: genome fraction {res['genome_fraction']:.3f}% < 99.5%")
            if res["misassemblies"] != 0:
                failures.append(f"{res['name']}: {res['misassemblies']} misassemblies != 0")
            if res["gfa_status"] != "ok":
                failures.append(f"{res['name']}: invalid GFA: {res['gfa_status']}")
            if res["deterministic_1v8"] is False:
                failures.append(f"{res['name']}: 1-thread vs 8-thread output differed")

        # Smoke test `zspades count` and `zspades stats` CLI subcommands
        cnt_proc = subprocess.run(
            [str(args.bin), "count", "-1", str(results[0]["r1_gz"]), "-k", "21", "--json"],
            capture_output=True,
            text=True,
            check=True,
        )
        cnt_json = json.loads(cnt_proc.stdout)
        if cnt_json["unique_kmers"] <= 0 or cnt_json["solid_threshold"] < 2:
            failures.append(f"count subcommand unexpected output: {cnt_json}")

        st_proc = subprocess.run(
            [str(args.bin), "stats", str(results[0]["scaffolds_fa"]), "--json"],
            capture_output=True,
            text=True,
            check=True,
        )
        st_json = json.loads(st_proc.stdout)
        if st_json["total_bp"] < 49_500:
            failures.append(f"stats subcommand unexpected output: {st_json}")

    print("| Scenario | k | Cov | Err% | ErrRed% | GF% | Mis | Scaf | N50 | RepRes | GFA (S/L) | Det | Reads/s | Mbp/s | Peak RSS |")
    print("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---:|---:|---:|")
    for r in results:
        det_str = "-" if r["deterministic_1v8"] is None else ("PASS" if r["deterministic_1v8"] else "FAIL")
        print(
            f"| {r['name']} | {r['k_spec']} | {r['coverage']:.0f}x | {r['err_rate_pct']:.1f}% "
            f"| {r['error_reduction_pct']:.2f}% ({r['remaining_errors']}/{r['injected_errors']}) "
            f"| {r['genome_fraction']:.3f}% | {r['misassemblies']} | {r['scaffolds']} "
            f"| {r['n50']} | {r['repeats_resolved']} | {r['gfa_segs']}/{r['gfa_links']} ({r['gfa_status']}) "
            f"| {det_str} | {r['reads_per_s']:.0f} | {r['mbp_per_s']:.2f} | {r['peak_rss_mb']:.1f} MB |"
        )

    print("\nDetails:")
    for r in results:
        print(
            f"  - {r['name']}: elapsed(t8)={r['elapsed_t8_s']:.3f}s"
            + (f", elapsed(t1)={r['elapsed_t1_s']:.3f}s" if r["elapsed_t1_s"] else "")
            + f", insert={r['insert_median']:.1f}+/-{r['insert_mad']:.1f} bp"
            + f", tips_clipped={r['tips_clipped']}, bubbles_collapsed={r['bubbles_collapsed']}"
        )

    if failures:
        print("\nFAILURES:")
        for f in failures:
            print(f"  - {f}")
        return 1

    print("\nALL ZSPADES ORACLE CHECKS PASSED!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
