const std = @import("std");
const build_options = @import("build_options");
const commons = @import("zbiokit_commons");
const zspades = @import("zspades");

const Allocator = std.mem.Allocator;
const max_input_bytes: usize = 512 * 1024 * 1024;

const usage_text =
    \\zspades {s} — Clean-room pure-Zig multi-k de Bruijn graph genome assembler
    \\
    \\USAGE:
    \\  zspades assemble -1 R1.fq[.gz] -2 R2.fq[.gz] -o OUT_DIR [OPTIONS]
    \\  zspades count    -1 R1.fq[.gz] [-2 R2.fq[.gz]] [-k 21] [OPTIONS]
    \\  zspades stats    <contigs.fasta[.gz]> [--json]
    \\  zspades version
    \\  zspades help
    \\
    \\ASSEMBLE OPTIONS:
    \\  -1, --pe1 PATH          Forward paired-end FASTQ/FASTA (.gz/.zst/.lz4 supported)
    \\  -2, --pe2 PATH          Reverse paired-end FASTQ/FASTA (.gz/.zst/.lz4 supported)
    \\  -s, --se PATH           Single-end FASTQ/FASTA (alternative to -1/-2)
    \\  -o, --out DIR           Output directory (required)
    \\  -k, --kmer LIST         Comma-separated odd k-mer sizes (default: 21,33,55; max 127)
    \\  -t, --threads N         Worker threads (default: 0 = auto)
    \\      --no-correct        Disable spectral k-mer error correction
    \\      --no-scaffold       Disable paired-end repeat resolution & scaffolding
    \\      --gfa               Emit assembly_graph.gfa (emitted by default)
    \\      --emit-corrected    Also emit corrected_1.fastq / corrected_2.fastq in OUT_DIR
    \\      --min-cov N         Override minimum k-mer coverage threshold (0 = auto)
    \\      --min-contig N      Minimum contig/scaffold length in FASTA output (default: 100)
    \\
    \\COUNT OPTIONS:
    \\  -1, --pe1 PATH          Input FASTQ/FASTA file
    \\  -2, --pe2 PATH          Optional mate FASTQ/FASTA file
    \\  -k, --kmer K            Odd k-mer size (default: 21; max 127)
    \\  -o, --out PATH          Write histogram/spectrum TSV (default: stdout)
    \\  -t, --threads N         Worker threads (default: 0 = auto)
    \\      --json              Emit JSON summary to stdout
    \\
    \\STATS OPTIONS:
    \\      --json              Emit machine-readable JSON to stdout
    \\
    \\GENERAL:
    \\  -h, --help              Show help
    \\  -V, --version           Show version
    \\
;

fn fail(comptime fmt: []const u8, args: anytype) noreturn {
    std.debug.print("Error: " ++ fmt ++ "\n", args);
    std.process.exit(2);
}

fn nextArg(args: []const []const u8, idx: *usize, flag: []const u8) []const u8 {
    idx.* += 1;
    if (idx.* >= args.len) fail("{s} requires a value", .{flag});
    return args[idx.*];
}

fn parseUsize(flag: []const u8, s: []const u8) usize {
    return std.fmt.parseInt(usize, s, 10) catch fail("invalid integer for {s}: {s}", .{ flag, s });
}

fn parseU32(flag: []const u8, s: []const u8) u32 {
    return std.fmt.parseInt(u32, s, 10) catch fail("invalid integer for {s}: {s}", .{ flag, s });
}

fn writeFileBytes(io: std.Io, path: []const u8, bytes: []const u8) !void {
    const file = try std.Io.Dir.cwd().createFile(io, path, .{});
    defer file.close(io);
    var buf: [32 * 1024]u8 = undefined;
    var w = file.writer(io, &buf);
    try w.interface.writeAll(bytes);
    try w.interface.flush();
}

fn writeStdout(io: std.Io, bytes: []const u8) !void {
    var buf: [16 * 1024]u8 = undefined;
    var w = std.Io.File.stdout().writer(io, &buf);
    try w.interface.writeAll(bytes);
    try w.interface.flush();
}

const LoadedReads = struct {
    raw: []u8,
    reads: []zspades.correct.Read,

    fn deinit(self: *LoadedReads, alloc: Allocator) void {
        for (self.reads) |r| {
            alloc.free(r.seq);
            if (r.qual.len > 0) alloc.free(r.qual);
        }
        alloc.free(self.reads);
        alloc.free(self.raw);
        self.* = undefined;
    }
};

fn loadReadsFile(alloc: Allocator, io: std.Io, path: []const u8) !LoadedReads {
    const raw = commons.io.compress.readFileMaybeCompressed(alloc, io, path, max_input_bytes) catch |err| {
        fail("failed to read {s}: {s}", .{ path, @errorName(err) });
    };
    errdefer alloc.free(raw);

    // Sniff first non-whitespace byte: '@' => FASTQ, '>' => FASTA.
    var first: u8 = 0;
    for (raw) |c| {
        if (c != ' ' and c != '\t' and c != '\r' and c != '\n') {
            first = c;
            break;
        }
    }

    var list: std.ArrayList(zspades.correct.Read) = .empty;
    errdefer {
        for (list.items) |r| {
            alloc.free(r.seq);
            if (r.qual.len > 0) alloc.free(r.qual);
        }
        list.deinit(alloc);
    }

    if (first == '@') {
        var it = commons.io.seq.fastq.Iterator.init(raw);
        while (try it.next()) |rec| {
            const seq = try alloc.dupe(u8, rec.seq);
            errdefer alloc.free(seq);
            const qual = try alloc.dupe(u8, rec.qual);
            errdefer alloc.free(qual);
            try list.append(alloc, .{ .id = rec.id, .seq = seq, .qual = qual });
        }
    } else if (first == '>') {
        var it = commons.io.seq.fasta.Iterator.init(raw);
        while (try it.next(alloc)) |rec| {
            try list.append(alloc, .{ .id = rec.id, .seq = rec.seq, .qual = "" });
        }
    } else if (first != 0) {
        fail("unrecognized sequence format in {s} (expected FASTQ '@' or FASTA '>')", .{path});
    }

    return .{
        .raw = raw,
        .reads = try list.toOwnedSlice(alloc),
    };
}

fn writeFastqFile(alloc: Allocator, io: std.Io, path: []const u8, reads: []const zspades.correct.Read) !void {
    var out: std.Io.Writer.Allocating = .init(alloc);
    defer out.deinit();
    for (reads) |r| {
        try out.writer.print("@{s}\n{s}\n+\n", .{ r.id, r.seq });
        if (r.qual.len == r.seq.len) {
            try out.writer.writeAll(r.qual);
        } else {
            try out.writer.splatByteAll('I', r.seq.len);
        }
        try out.writer.writeByte('\n');
    }
    try writeFileBytes(io, path, out.written());
}

fn cmdAssemble(alloc: Allocator, io: std.Io, args: []const []const u8) !void {
    var r1_path: ?[]const u8 = null;
    var r2_path: ?[]const u8 = null;
    var se_path: ?[]const u8 = null;
    var out_dir: ?[]const u8 = null;
    var k_spec: []const u8 = "21,33,55";
    var threads: usize = 0;
    var do_correct: bool = true;
    var do_scaffold: bool = true;
    var emit_corrected: bool = false;
    var min_cov: u32 = 0;
    var min_contig: usize = 100;

    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const a = args[i];
        if (std.mem.eql(u8, a, "-1") or std.mem.eql(u8, a, "--pe1")) {
            r1_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "-2") or std.mem.eql(u8, a, "--pe2")) {
            r2_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "-s") or std.mem.eql(u8, a, "--se")) {
            se_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "-o") or std.mem.eql(u8, a, "--out")) {
            out_dir = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "-k") or std.mem.eql(u8, a, "--kmer")) {
            k_spec = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "-t") or std.mem.eql(u8, a, "--threads")) {
            threads = parseUsize(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "--no-correct")) {
            do_correct = false;
        } else if (std.mem.eql(u8, a, "--no-scaffold")) {
            do_scaffold = false;
        } else if (std.mem.eql(u8, a, "--gfa")) {
            // GFA is emitted by default.
        } else if (std.mem.eql(u8, a, "--emit-corrected")) {
            emit_corrected = true;
        } else if (std.mem.eql(u8, a, "--min-cov")) {
            min_cov = parseU32(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "--min-contig")) {
            min_contig = parseUsize(a, nextArg(args, &i, a));
        } else {
            fail("unknown option for assemble: {s}", .{a});
        }
    }

    const odir = out_dir orelse fail("missing required -o / --out directory", .{});
    const k_list = zspades.multik.parseKList(alloc, k_spec) catch |err| {
        fail("invalid -k specification '{s}': {s}", .{ k_spec, @errorName(err) });
    };
    defer alloc.free(k_list);

    const has_pe = (r1_path != null and r2_path != null);
    if (!has_pe and se_path == null and r1_path == null) {
        fail("provide paired-end (-1 and -2) or single-end (-s) reads", .{});
    }

    var lr1: ?LoadedReads = null;
    var lr2: ?LoadedReads = null;
    defer if (lr1) |*l| l.deinit(alloc);
    defer if (lr2) |*l| l.deinit(alloc);

    if (r1_path) |p1| {
        lr1 = try loadReadsFile(alloc, io, p1);
    } else if (se_path) |ps| {
        lr1 = try loadReadsFile(alloc, io, ps);
    }
    if (r2_path) |p2| {
        lr2 = try loadReadsFile(alloc, io, p2);
    }

    const n1 = if (lr1) |l| l.reads.len else 0;
    const n2 = if (lr2) |l| l.reads.len else 0;
    const all_reads = try alloc.alloc(zspades.correct.Read, n1 + n2);
    defer alloc.free(all_reads);
    if (lr1) |l| @memcpy(all_reads[0..n1], l.reads);
    if (lr2) |l| @memcpy(all_reads[n1 .. n1 + n2], l.reads);

    var total_bases: usize = 0;
    for (all_reads) |r| total_bases += r.seq.len;

    // Step 1: spectral k-mer error correction (using smallest k <= 31 for highest sensitivity).
    var corr_thresh: u32 = 0;
    var errors_corrected: usize = 0;
    if (do_correct and all_reads.len > 0) {
        const corr_k = @min(k_list[0], 31);
        const corr_k_odd = if (corr_k % 2 == 0) corr_k - 1 else corr_k;
        const c_res = try zspades.correct.correctReads(
            zspades.kmer.Kmer64,
            alloc,
            all_reads,
            corr_k_odd,
            threads,
            if (min_cov > 0) min_cov else null,
        );
        corr_thresh = c_res.stats.solid_threshold;
        errors_corrected = c_res.errors_corrected;
    }

    try std.Io.Dir.cwd().createDirPath(io, odir);

    if (emit_corrected) {
        if (lr1) |l| {
            const p = try std.fmt.allocPrint(alloc, "{s}/corrected_1.fastq", .{odir});
            defer alloc.free(p);
            try writeFastqFile(alloc, io, p, all_reads[0..l.reads.len]);
        }
        if (lr2) |l| {
            const p = try std.fmt.allocPrint(alloc, "{s}/corrected_2.fastq", .{odir});
            defer alloc.free(p);
            try writeFastqFile(alloc, io, p, all_reads[n1 .. n1 + l.reads.len]);
        }
    }

    // Step 2: iterative multi-k cDBG assembly + simplification.
    var mk_res = try zspades.multik.assembleMultiK(alloc, all_reads, .{
        .k_list = k_list,
        .threads = threads,
        .min_kmer_cov = min_cov,
    });
    defer mk_res.deinit();

    // Collect contigs >= min_contig for QC and output.
    var contig_slices: std.ArrayList([]const u8) = .empty;
    defer contig_slices.deinit(alloc);
    for (mk_res.graph.unitigs.items) |*u| {
        if (!u.active or u.seq.len < min_contig) continue;
        try contig_slices.append(alloc, u.seq);
    }
    const contig_stats = try zspades.qc.computeStats(alloc, contig_slices.items);

    // Step 3: paired-end repeat resolution & N-gap scaffolding.
    var scaff_res: ?zspades.scaffold.ScaffoldResult = null;
    defer if (scaff_res) |*sr| sr.deinit(alloc);

    if (do_scaffold and lr1 != null and lr2 != null) {
        scaff_res = try zspades.scaffold.resolveAndScaffold(
            alloc,
            &mk_res.graph,
            all_reads[0..n1],
            all_reads[n1 .. n1 + n2],
            .{ .threads = threads },
        );
    }

    // Write contigs.fasta
    {
        var buf: std.Io.Writer.Allocating = .init(alloc);
        defer buf.deinit();
        try mk_res.graph.writeFasta(&buf.writer, min_contig, "NODE");
        const p = try std.fmt.allocPrint(alloc, "{s}/contigs.fasta", .{odir});
        defer alloc.free(p);
        try writeFileBytes(io, p, buf.written());
    }

    // Write scaffolds.fasta
    var scaff_stats: ?zspades.qc.AssemblyStats = null;
    {
        var buf: std.Io.Writer.Allocating = .init(alloc);
        defer buf.deinit();
        if (scaff_res) |sr| {
            var ss: std.ArrayList([]const u8) = .empty;
            defer ss.deinit(alloc);
            for (sr.scaffolds) |s| if (s.len >= min_contig) try ss.append(alloc, s);
            scaff_stats = try zspades.qc.computeStats(alloc, ss.items);
            try zspades.scaffold.writeScaffoldsFasta(&buf.writer, sr.scaffolds, min_contig, "SCAFFOLD");
        } else {
            try mk_res.graph.writeFasta(&buf.writer, min_contig, "SCAFFOLD");
            scaff_stats = contig_stats;
        }
        const p = try std.fmt.allocPrint(alloc, "{s}/scaffolds.fasta", .{odir});
        defer alloc.free(p);
        try writeFileBytes(io, p, buf.written());
    }

    // Write assembly_graph.gfa
    {
        var buf: std.Io.Writer.Allocating = .init(alloc);
        defer buf.deinit();
        try mk_res.graph.writeGfa(&buf.writer);
        const p = try std.fmt.allocPrint(alloc, "{s}/assembly_graph.gfa", .{odir});
        defer alloc.free(p);
        try writeFileBytes(io, p, buf.written());
    }

    // Write stats.json
    {
        var buf: std.Io.Writer.Allocating = .init(alloc);
        defer buf.deinit();
        const resolved_threads = commons.thread.resolveThreadCount(threads, all_reads.len, 1);
        const meta: zspades.qc.RunMetadata = .{
            .k_list = k_list,
            .threads = resolved_threads,
            .error_correction_enabled = do_correct,
            .error_threshold = if (corr_thresh > 0) corr_thresh else mk_res.last_threshold,
            .reads_processed = all_reads.len,
            .bases_processed = total_bases,
            .errors_corrected = errors_corrected,
            .insert_median = if (scaff_res) |sr| sr.insert_median else 0.0,
            .insert_mad = if (scaff_res) |sr| sr.insert_mad else 0.0,
            .insert_n_pairs = if (scaff_res) |sr| sr.insert_n_pairs else 0,
            .repeats_resolved = if (scaff_res) |sr| sr.repeats_resolved else 0,
            .scaffold_links_used = if (scaff_res) |sr| sr.scaffold_links_used else 0,
            .unitigs_raw = mk_res.raw_unitigs,
            .unitigs_simplified = mk_res.simplified_unitigs,
            .tips_clipped = mk_res.tips_clipped,
            .bubbles_collapsed = mk_res.bubbles_collapsed,
            .chimeric_removed = mk_res.chimeric_removed,
        };
        try zspades.qc.writeStatsJson(&buf.writer, contig_stats, scaff_stats, meta);
        const p = try std.fmt.allocPrint(alloc, "{s}/stats.json", .{odir});
        defer alloc.free(p);
        try writeFileBytes(io, p, buf.written());
    }
}

fn runCountWithWidth(
    comptime K: type,
    alloc: Allocator,
    io: std.Io,
    reads: []const zspades.correct.Read,
    k: usize,
    threads: usize,
    out_path: ?[]const u8,
    as_json: bool,
) !void {
    var spec = zspades.correct.ShardedSpectrum(K).init(alloc, k);
    defer spec.deinit();
    try spec.countReads(reads, threads);
    const st = spec.analyzeSpectrum();

    var out: std.Io.Writer.Allocating = .init(alloc);
    defer out.deinit();
    if (as_json) {
        try out.writer.print(
            "{{\"k\": {d}, \"total_kmers\": {d}, \"unique_kmers\": {d}, \"singleton_kmers\": {d}, \"error_valley\": {d}, \"solid_threshold\": {d}, \"genomic_peak\": {d}}}\n",
            .{
                st.k,
                st.total_kmers,
                st.unique_kmers,
                st.singleton_kmers,
                st.error_valley,
                st.solid_threshold,
                st.genomic_peak,
            },
        );
    } else {
        try out.writer.print(
            "# k={d} total={d} unique={d} singletons={d} valley={d} solid_threshold={d} peak={d}\nmultiplicity\tcount\n",
            .{
                st.k,
                st.total_kmers,
                st.unique_kmers,
                st.singleton_kmers,
                st.error_valley,
                st.solid_threshold,
                st.genomic_peak,
            },
        );
        for (1..st.histogram.len) |f| {
            if (st.histogram[f] > 0) {
                try out.writer.print("{d}\t{d}\n", .{ f, st.histogram[f] });
            }
        }
    }

    if (out_path) |p| {
        try writeFileBytes(io, p, out.written());
    } else {
        try writeStdout(io, out.written());
    }
}

fn cmdCount(alloc: Allocator, io: std.Io, args: []const []const u8) !void {
    var r1_path: ?[]const u8 = null;
    var r2_path: ?[]const u8 = null;
    var k: usize = 21;
    var threads: usize = 0;
    var out_path: ?[]const u8 = null;
    var as_json: bool = false;

    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const a = args[i];
        if (std.mem.eql(u8, a, "-1") or std.mem.eql(u8, a, "--pe1")) {
            r1_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "-2") or std.mem.eql(u8, a, "--pe2")) {
            r2_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "-k") or std.mem.eql(u8, a, "--kmer")) {
            k = parseUsize(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "-t") or std.mem.eql(u8, a, "--threads")) {
            threads = parseUsize(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "-o") or std.mem.eql(u8, a, "--out")) {
            out_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "--json")) {
            as_json = true;
        } else if (a.len > 0 and a[0] != '-' and r1_path == null) {
            r1_path = a;
        } else {
            fail("unknown option for count: {s}", .{a});
        }
    }

    const p1 = r1_path orelse fail("missing input file (-1 / path)", .{});
    const width = zspades.kmer.KmerWidth.forK(k) catch fail("invalid k={d} (must be odd in 3..127)", .{k});

    var lr1 = try loadReadsFile(alloc, io, p1);
    defer lr1.deinit(alloc);
    var lr2: ?LoadedReads = null;
    defer if (lr2) |*l| l.deinit(alloc);
    if (r2_path) |p2| lr2 = try loadReadsFile(alloc, io, p2);

    const n2 = if (lr2) |l| l.reads.len else 0;
    const all = try alloc.alloc(zspades.correct.Read, lr1.reads.len + n2);
    defer alloc.free(all);
    @memcpy(all[0..lr1.reads.len], lr1.reads);
    if (lr2) |l| @memcpy(all[lr1.reads.len..], l.reads);

    switch (width) {
        .u64 => try runCountWithWidth(zspades.kmer.Kmer64, alloc, io, all, k, threads, out_path, as_json),
        .u128 => try runCountWithWidth(zspades.kmer.Kmer128, alloc, io, all, k, threads, out_path, as_json),
        .u256 => try runCountWithWidth(zspades.kmer.Kmer256, alloc, io, all, k, threads, out_path, as_json),
    }
}

fn cmdStats(alloc: Allocator, io: std.Io, args: []const []const u8) !void {
    var input_path: ?[]const u8 = null;
    var as_json: bool = false;

    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const a = args[i];
        if (std.mem.eql(u8, a, "--json")) {
            as_json = true;
        } else if (a.len > 0 and a[0] != '-' and input_path == null) {
            input_path = a;
        } else {
            fail("unknown option for stats: {s}", .{a});
        }
    }

    const p = input_path orelse fail("missing contigs FASTA path", .{});
    const raw = commons.io.compress.readFileMaybeCompressed(alloc, io, p, max_input_bytes) catch |err| {
        fail("failed to read {s}: {s}", .{ p, @errorName(err) });
    };
    defer alloc.free(raw);

    var seqs: std.ArrayList([]u8) = .empty;
    defer {
        for (seqs.items) |s| alloc.free(s);
        seqs.deinit(alloc);
    }
    var it = commons.io.seq.fasta.Iterator.init(raw);
    while (try it.next(alloc)) |rec| {
        try seqs.append(alloc, rec.seq);
    }

    const slices = try alloc.alloc([]const u8, seqs.items.len);
    defer alloc.free(slices);
    for (seqs.items, 0..) |s, idx| slices[idx] = s;

    const st = try zspades.qc.computeStats(alloc, slices);
    var out: std.Io.Writer.Allocating = .init(alloc);
    defer out.deinit();
    if (as_json) {
        try zspades.qc.writeStatsJson(&out.writer, st, null, null);
    } else {
        try zspades.qc.writeStatsText(&out.writer, st);
    }
    try writeStdout(io, out.written());
}

pub fn main(init: std.process.Init) !void {
    const alloc = init.gpa;
    const io = init.io;
    const args = try init.minimal.args.toSlice(init.arena.allocator());

    if (args.len < 2) {
        std.debug.print(usage_text, .{build_options.version});
        std.process.exit(2);
    }

    const cmd = args[1];
    if (std.mem.eql(u8, cmd, "help") or std.mem.eql(u8, cmd, "-h") or std.mem.eql(u8, cmd, "--help")) {
        try writeStdout(io, "");
        std.debug.print(usage_text, .{build_options.version});
        return;
    }
    if (std.mem.eql(u8, cmd, "version") or std.mem.eql(u8, cmd, "-V") or std.mem.eql(u8, cmd, "--version")) {
        var buf: [64]u8 = undefined;
        try writeStdout(io, std.fmt.bufPrint(&buf, "zspades {s}\n", .{build_options.version}) catch unreachable);
        return;
    }

    if (std.mem.eql(u8, cmd, "assemble")) {
        try cmdAssemble(alloc, io, args[2..]);
    } else if (std.mem.eql(u8, cmd, "count")) {
        try cmdCount(alloc, io, args[2..]);
    } else if (std.mem.eql(u8, cmd, "stats")) {
        try cmdStats(alloc, io, args[2..]);
    } else {
        fail("unknown subcommand '{s}' (try: assemble, count, stats, version, help)", .{cmd});
    }
}
