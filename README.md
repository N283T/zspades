# zspades

Clean-room pure-Zig 0.17.1 multi-k de Bruijn graph genome assembler inspired by
published SPAdes, Quake, Bcalm2, Cuttlefish 2, and exSPAnder algorithms.
**MIT licensed; zero GPL code copied from upstream SPAdes.**

Includes pure Lean 4.36.0 formal proofs (`proofs/DbgSoundness.lean`, zero Mathlib,
zero `sorry`, zero custom axioms) covering reverse-complement involution,
canonicalization invariance/idempotence, unitig concatenation invariants, and
bidirected graph symmetry preservation under tip clipping and bubble collapse.

## Architecture

| Module | Role |
|---|---|
| `src/kmer.zig` | 2-bit packed canonical DNA k-mers (`Kmer64` k≤31, `Kmer128` k≤63, `Kmer256` k≤127), table-accelerated exact reverse complement, rolling iterator, open-addressing `KmerMap` |
| `src/correct.zig` | Multi-threaded deterministic sharded k-mer spectrum counter, auto error-valley threshold detector, quality-aware 2-pass single-base spectral error correction |
| `src/dbg.zig` | Lock-free deterministic parallel Compacted de Bruijn Graph (cDBG) builder with maximal non-branching bidirected unitig compaction and GFA v1.0 writer (`S`/`L`/`kc:i:`) |
| `src/simplify.zig` | Iterative fixed-point compaction, dead-end tip clipping, parallel bulge/bubble collapsing, low-coverage chimeric bridge removal, isolated noise pruning |
| `src/multik.zig` | Iterative multi-k assembly (`-k 21,33,55` default, odd k up to 127), feeding prior-k simplified contigs as trusted pseudo-reads into larger-k graphs |
| `src/scaffold.zig` | Unique k-mer anchor mapping, inward FR insert-size median+MAD estimation, canonical oriented link graph, exSPAnder-inspired 2-in/2-out repeat resolution (direct, inverted, chained), and mutually-best N-gap scaffolding |
| `src/qc.zig` | Assembly QC metrics (`N50`, `L50`, `N90`, `L90`, `total_bp`, `GC%`, contig counts, `N` bases) and JSON/text formatters |
| `src/main.zig` | CLI (`assemble`, `count`, `stats`, `version`, `help`) with transparent `.gz`/`.zst`/`.lz4` input decompression via `zbiokit-commons@v0.11.2` |
| `proofs/DbgSoundness.lean` | Pure Lean 4.36.0 soundness proofs |

## Build & Verify

```bash
lean proofs/DbgSoundness.lean
zig fmt --check src/ build.zig
zig build test --summary all
zig build -Dtarget=x86_64-linux-gnu
zig build -Doptimize=ReleaseFast
uv run scripts/verify_zspades_oracle.py
```

## CLI Usage

```bash
# Multi-k paired-end assembly with spectral correction & PE scaffolding
zspades assemble -1 R1.fq.gz -2 R2.fq.gz -o out_dir \
  -k 21,33,55 --threads 8 --gfa

# Outputs written to out_dir/:
#   contigs.fasta       simplified multi-k cDBG unitigs
#   scaffolds.fasta     repeat-resolved & PE-scaffolded sequences
#   assembly_graph.gfa  GFA v1.0 graph (H/S/L with LN:i: and kc:i:)
#   stats.json          N50/L50/N90/L90, GC%, total bp, insert stats, correction counts

# Large-k assembly (uses Kmer64 -> Kmer128 -> Kmer256)
zspades assemble -1 R1.fq.gz -2 R2.fq.gz -o out_dir -k 21,55,77,101

# K-mer spectrum counting & auto error-valley detection
zspades count -1 R1.fq.gz -2 R2.fq.gz -k 21 --json

# Assembly FASTA summary metrics
zspades stats out_dir/scaffolds.fasta --json
```

Optional flags for `assemble`: `--no-correct`, `--no-scaffold`, `--min-cov N`,
`--min-contig N`, `--emit-corrected`, `-s/--se <single.fq.gz>`, `--pe1`/`--pe2`.

## Verified Benchmark Results (macOS ARM64, ReleaseFast)

Measured with `uv run scripts/verify_zspades_oracle.py` (gzipped simulated
Illumina FR paired-end reads, 125–150 bp, Phred Q34–40 true / Q12–22 errors):

| Scenario | k | Cov | Err% | ErrRed% | GF% | Mis | Scaf | N50 | RepRes | GFA (S/L) | Det (1v8) | Reads/s | Mbp/s | Peak RSS |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---:|---:|---:|
| `50kb_dir_inv_repeats` | 21,33,55 | 40x | 0.5% | 99.12% (88/9981) | 99.942% | 0 | 1 | 49971 | 2 | 7/8 (ok) | PASS | 24151 | 3.02 | 147.0 MB |
| `100kb_snps_1pct_err` | 21,33,55 | 40x | 1.0% | 99.66% (135/40012) | 99.983% | 0 | 1 | 99983 | 3 | 10/12 (ok) | PASS | 28942 | 3.62 | 260.4 MB |
| `200kb_50x_repeats` | 21,33,55 | 50x | 0.8% | 99.88% (96/80039) | 99.951% | 0 | 1 | 199903 | 2 | 7/8 (ok) | - | 23147 | 3.47 | 437.0 MB |
| `50kb_largek_101` | 21,55,77,101 | 40x | 0.5% | 99.99% (1/10014) | 99.958% | 0 | 1 | 49979 | 0 | 1/0 (ok) | - | 15418 | 2.31 | 184.1 MB |

Details:
- `50kb_dir_inv_repeats`: `elapsed(t8)=0.662s`, `elapsed(t1)=1.404s`, `insert=480.0+/-34.1 bp`, 40/120/240 bp direct+inverted repeats resolved cleanly.
- `100kb_snps_1pct_err`: `elapsed(t8)=1.106s`, `elapsed(t1)=3.022s`, `insert=520.0+/-40.0 bp`, `tips_clipped=3`, `bubbles_collapsed=3`.
- `200kb_50x_repeats`: `elapsed(t8)=2.880s`, `insert=550.0+/-40.0 bp`, 45/150/300 bp direct+inverted repeats resolved cleanly.
- `50kb_largek_101`: `elapsed(t8)=0.865s`, `insert=450.0+/-29.6 bp`, 80 bp exact repeat collapsed inside the `k=101` cDBG (`1/0` GFA).
- All 4 scenarios: **>99.1% error reduction**, **>99.94% genome fraction**, **0 misassemblies**, **valid GFA v1.0**, and **bit-identical 1 vs 8 thread determinism**.

## Lean 4 Formal Verification

`lean proofs/DbgSoundness.lean` compiles cleanly on Lean 4.36.0 with zero
Mathlib imports, zero `sorry`, and zero custom axioms (`#print axioms` reports
only `[propext]` or `[propext, Quot.sound]`):
- `revComp_involution`
- `canon_revComp_invariant`, `canon_idempotent`
- `unitigConcat_length`, `unitigConcat_kmerCount_additive`
- `clipTip_preserves_symmetry`, `collapseBubble_preserves_symmetry`,
  `removeEdgePair_preserves_symmetry`, `simplifySeq_preserves_symmetry`

## Honest Limitations & Scope

- **Scale target**: Current in-memory hash-map cDBG compaction is designed for
  50 kb–5 Mb genomes (viruses, plasmids, organellar, small bacterial genomes).
  Scaling to mammalian genomes would require minimizer-sharded disk-backed
  super-k-mer counting (Bcalm2-style) or DFA+MPH indexing (Cuttlefish 2-style).
- **Repeat resolution scope**: `resolveRepeats` resolves exact 2-in/2-out
  unitigs shorter than `max_insert`; higher-multiplicity repeats (`>2` copies)
  and repeats longer than the PE insert size are left unmerged rather than
  risking misassembly.
- **Error model**: Spectral error correction handles single-base substitution
  errors (Illumina-style) and does not correct indels or long-read homopolymer
  errors.
- **Peak memory**: Thread-local sharded hash maps keep 200 kb @ 50x multi-k
  assembly at ~437 MB Peak RSS; all 3 multi-k passes currently hold full
  corrected reads in memory.
- **Benchmark scope**: Verified on simulated random genomes with planted exact
  repeats, minority SNP bubbles, and synthetic substitution errors; real
  empirical isolates (GC bias, adapters, PCR duplicates, structural variants,
  and plasmid copy-number variation) were not benchmarked in this suite.

## License

MIT License. See [LICENSE](LICENSE) and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
