# Third-Party Notices

`zspades` is a clean-room MIT-licensed pure-Zig implementation inspired by
published genome assembly algorithms. **No GPL or upstream SPAdes source code
is copied or derived from.**

## Published Methods & Specifications Referenced

- **De Bruijn Graph Genome Assembly**: Pevzner, P. A., Tang, H., & Waterman, M. S.
  (2001). An Eulerian path approach to DNA fragment assembly. *PNAS*, 98(17),
  9748–9753.
- **Iterative Multi-k Assembly, Simplification & Repeat Resolution Concepts**:
  Bankevich, A., et al. (2012). SPAdes: A new genome assembly algorithm and its
  applications to single-cell sequencing. *Journal of Computational Biology*,
  19(5), 455–477; and Prjibelski, A. D., et al. (2014). ExSPAnder: a universal
  repeat resolver for DNA fragment assembly. *Bioinformatics*, 30(12),
  i293–i301. (Algorithmic concepts only; zero code copied from the GPL-2.0
  SPAdes repository.)
- **Spectral k-mer Error Correction**: Kelley, D. R., Schatz, M. C., & Salzberg,
  S. L. (2010). Quake: quality-aware detection and correction of sequencing
  errors. *Genome Biology*, 11, R116.
- **Compacted Bidirected de Bruijn Graphs**: Medvedev, P., Georgiou, K., Myers,
  G., & Brudno, M. (2007). Computability of models for sequence assembly.
  *WABI 2007*, LNCS 4645, 289–301; Chikhi, R., Limasset, A., & Medvedev, P.
  (2016). Compacting de Bruijn graphs from sequencing data quickly and in low
  memory. *Bioinformatics*, 32(12), i201–i208 (Bcalm2, MIT); Khan, J., Kokot,
  M., Deorowicz, S., & Patro, R. (2022). Scalable, ultra-fast, and low-memory
  construction of compacted de Bruijn graphs with Cuttlefish 2. *Genome
  Biology*, 23, 250 (BSD-3-Clause).
- **GFA v1.0 Format Specification**: Li, H. et al. Graphical Fragment Assembly
  (GFA) v1.0 specification (`https://gfa-spec.github.io/GFA-spec/GFA1.html`).

## Direct Dependencies

- `zbiokit-commons` (`v0.11.2`, MIT License) — sequence I/O (FASTA/FASTQ),
  transparent compression (gzip/zstd/lz4), and parallel loop primitives.
