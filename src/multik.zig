//! Iterative multi-k de Bruijn graph assembler (default `-k 21,33,55`, up to `k=127`).
//! Feeds simplified contigs from smaller `k` as trusted pseudo-reads into larger `k`
//! graphs, automatically dispatching `Kmer64` (<=31), `Kmer128` (<=63), or `Kmer256` (<=127).

const std = @import("std");
const Allocator = std.mem.Allocator;
const kmer_mod = @import("kmer.zig");
const correct_mod = @import("correct.zig");
const dbg_mod = @import("dbg.zig");
const simplify_mod = @import("simplify.zig");

pub const MultiKOptions = struct {
    k_list: []const usize = &.{ 21, 33, 55 },
    threads: usize = 0,
    min_kmer_cov: u32 = 0, // 0 = auto per k from error-valley threshold
    simplify: simplify_mod.SimplifyOptions = .{},
};

pub const MultiKResult = struct {
    graph: dbg_mod.Cdbg,
    k_final: usize,
    raw_unitigs: usize,
    simplified_unitigs: usize,
    tips_clipped: usize,
    bubbles_collapsed: usize,
    chimeric_removed: usize,
    last_threshold: u32,
    last_median_cov: f64,

    pub fn deinit(self: *MultiKResult) void {
        self.graph.deinit();
        self.* = undefined;
    }
};

fn validateKList(k_list: []const usize) !void {
    if (k_list.len == 0) return error.EmptyKList;
    var prev: usize = 0;
    for (k_list) |k| {
        if (k < 3 or k > 127 or k % 2 == 0) return error.InvalidKmerSize;
        if (prev > 0 and k <= prev) return error.KListNotIncreasing;
        prev = k;
    }
}

fn assembleSingleK(
    comptime K: type,
    allocator: Allocator,
    reads: []const correct_mod.Read,
    prev_contigs: []const []const u8,
    k: usize,
    opts: MultiKOptions,
    is_final_k: bool,
) !struct { graph: dbg_mod.Cdbg, simp: simplify_mod.SimplifyStats, threshold: u32 } {
    var spectrum = correct_mod.ShardedSpectrum(K).init(allocator, k);
    defer spectrum.deinit();

    try spectrum.countReads(reads, opts.threads);
    const sp_stats = spectrum.analyzeSpectrum();
    const min_cov: u32 = if (opts.min_kmer_cov > 0)
        opts.min_kmer_cov
    else if (prev_contigs.len == 0)
        // First k: use auto threshold (clamped gently so 30x genomes stay fully connected).
        @max(@as(u32, 2), @min(sp_stats.solid_threshold, 6))
    else
        // Later k with prior-k trusted contigs: slightly lower raw threshold preserves repeat flanks.
        @max(@as(u32, 2), @min(sp_stats.solid_threshold, 4));

    // Inject prior-k simplified contigs as trusted pseudo-reads ensuring coverage >= min_cov.
    if (prev_contigs.len > 0) {
        try spectrum.boostTrustedSequences(prev_contigs, min_cov);
    }

    var graph = try dbg_mod.buildCdbg(K, allocator, &spectrum, min_cov, opts.threads);
    errdefer graph.deinit();

    const simp = try simplify_mod.simplifyGraph(&graph, opts.simplify);
    _ = is_final_k;
    return .{
        .graph = graph,
        .simp = simp,
        .threshold = min_cov,
    };
}

/// Run iterative multi-k assembly over `opts.k_list`, returning the final simplified cDBG.
pub fn assembleMultiK(
    allocator: Allocator,
    reads: []const correct_mod.Read,
    opts: MultiKOptions,
) !MultiKResult {
    try validateKList(opts.k_list);

    var prev_contigs: std.ArrayList([]u8) = .empty;
    defer {
        for (prev_contigs.items) |s| allocator.free(s);
        prev_contigs.deinit(allocator);
    }

    var final_graph: ?dbg_mod.Cdbg = null;
    errdefer if (final_graph) |*g| g.deinit();

    var total_tips: usize = 0;
    var total_bubbles: usize = 0;
    var total_chimeric: usize = 0;
    var last_raw: usize = 0;
    var last_simp: usize = 0;
    var last_thresh: u32 = 0;
    var last_med_cov: f64 = 0.0;

    for (opts.k_list, 0..) |k, ki| {
        const is_final = (ki + 1 == opts.k_list.len);
        const width = try kmer_mod.KmerWidth.forK(k);

        // Borrow prev contig slices as const.
        const prev_slices = try allocator.alloc([]const u8, prev_contigs.items.len);
        defer allocator.free(prev_slices);
        for (prev_contigs.items, 0..) |s, i| prev_slices[i] = s;

        var step = switch (width) {
            .u64 => try assembleSingleK(kmer_mod.Kmer64, allocator, reads, prev_slices, k, opts, is_final),
            .u128 => try assembleSingleK(kmer_mod.Kmer128, allocator, reads, prev_slices, k, opts, is_final),
            .u256 => try assembleSingleK(kmer_mod.Kmer256, allocator, reads, prev_slices, k, opts, is_final),
        };

        total_tips += step.simp.tips_clipped;
        total_bubbles += step.simp.bubbles_collapsed;
        total_chimeric += step.simp.chimeric_removed;
        last_raw = step.simp.unitigs_before;
        last_simp = step.simp.unitigs_after;
        last_thresh = step.threshold;
        last_med_cov = step.simp.median_cov;

        if (is_final) {
            final_graph = step.graph;
        } else {
            // Collect trusted contigs from this k for the next larger k.
            for (prev_contigs.items) |s| allocator.free(s);
            prev_contigs.clearRetainingCapacity();
            const min_trusted_len = k + 20;
            const min_trusted_cov = @max(@as(f64, 2.0), step.simp.median_cov * 0.25);
            for (step.graph.unitigs.items) |*u| {
                if (!u.active) continue;
                if (u.seq.len >= min_trusted_len and u.cov >= min_trusted_cov) {
                    try prev_contigs.append(allocator, try allocator.dupe(u8, u.seq));
                }
            }
            step.graph.deinit();
        }
    }

    return .{
        .graph = final_graph.?,
        .k_final = opts.k_list[opts.k_list.len - 1],
        .raw_unitigs = last_raw,
        .simplified_unitigs = last_simp,
        .tips_clipped = total_tips,
        .bubbles_collapsed = total_bubbles,
        .chimeric_removed = total_chimeric,
        .last_threshold = last_thresh,
        .last_median_cov = last_med_cov,
    };
}

/// Parse a comma-separated list of odd k-mer sizes (e.g. "21,33,55").
pub fn parseKList(allocator: Allocator, spec: []const u8) ![]usize {
    var list: std.ArrayList(usize) = .empty;
    errdefer list.deinit(allocator);
    var it = std.mem.splitScalar(u8, spec, ',');
    while (it.next()) |tok| {
        const t = std.mem.trim(u8, tok, " \t");
        if (t.len == 0) continue;
        const k = std.fmt.parseInt(usize, t, 10) catch return error.InvalidKmerSize;
        try list.append(allocator, k);
    }
    try validateKList(list.items);
    return list.toOwnedSlice(allocator);
}

// ============================================================================
// Tests
// ============================================================================

test "assembleMultiK resolves a repeat shorter than k_final (k=21,33,55)" {
    const alloc = std.testing.allocator;
    // Genome contains an exact 40 bp repeat (longer than k=21 and k=33, shorter than k=55!).
    var prng = std.Random.DefaultPrng.init(12345);
    const rng = prng.random();
    const bases = "ACGT";

    const genome_len = 1500;
    var genome: [genome_len]u8 = undefined;
    for (0..genome_len) |i| genome[i] = bases[rng.intRangeLessThan(usize, 0, 4)];
    // Copy 40 bp exact repeat from pos 300 to pos 900.
    @memcpy(genome[900..940], genome[300..340]);

    const read_len = 120;
    const n_reads = 400; // ~32x
    var reads = try alloc.alloc(correct_mod.Read, n_reads);
    for (0..n_reads) |i| {
        const start = rng.intRangeLessThan(usize, 0, genome_len - read_len);
        const s = try alloc.dupe(u8, genome[start .. start + read_len]);
        reads[i] = .{ .id = "r", .seq = s, .qual = "" };
    }
    defer {
        for (reads) |r| alloc.free(r.seq);
        alloc.free(reads);
    }

    var res = try assembleMultiK(alloc, reads, .{
        .k_list = &.{ 21, 33, 55 },
        .threads = 2,
        .min_kmer_cov = 2,
    });
    defer res.deinit();

    try std.testing.expectEqual(@as(usize, 1), res.graph.activeCount());
    try std.testing.expect(res.graph.unitigs.items[0].seq.len >= genome_len - 50);
    try std.testing.expect(res.graph.checkSymmetry());
}
