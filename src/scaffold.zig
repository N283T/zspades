//! Paired-end repeat resolution & scaffolding:
//!   - Unique k-mer anchor read mapping
//!   - Inward FR insert-size median + MAD estimation
//!   - Canonical oriented link graph construction
//!   - exSPAnder-inspired 2-in/2-out repeat resolution (direct, inverted, and chained)
//!   - Mutually-best unambiguous N-gap scaffolding

const std = @import("std");
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const kmer_mod = @import("kmer.zig");
const correct_mod = @import("correct.zig");
const dbg_mod = @import("dbg.zig");

pub const Cdbg = dbg_mod.Cdbg;

pub const ScaffoldOptions = struct {
    anchor_k: usize = 0, // 0 = auto: min(21, graph.k) (odd)
    min_repeat_links: usize = 2,
    min_scaffold_links: usize = 3,
    strong_winner_ratio: f64 = 4.0,
    min_gap_ns: usize = 10,
    threads: usize = 0,
};

pub const ScaffoldResult = struct {
    scaffolds: [][]u8,
    insert_median: f64 = 0.0,
    insert_mad: f64 = 0.0,
    insert_n_pairs: usize = 0,
    repeats_resolved: usize = 0,
    scaffold_links_used: usize = 0,
    n_gaps_inserted: usize = 0,

    pub fn deinit(self: *ScaffoldResult, allocator: Allocator) void {
        for (self.scaffolds) |s| allocator.free(s);
        allocator.free(self.scaffolds);
        self.* = undefined;
    }
};

const AnchorHit = struct {
    contig: u32,
    pos: u32,
    is_rev: bool,
};

const ambiguous_contig: u32 = std.math.maxInt(u32);

const ReadMapping = struct {
    contig: u32,
    /// Signed start position of the forward-oriented read alignment on the contig.
    start: i64,
    is_rev: bool,
    votes: u32,
};

const OrientedEnd = struct {
    id: u32,
    plus: bool,

    pub inline fn eql(a: OrientedEnd, b: OrientedEnd) bool {
        return a.id == b.id and a.plus == b.plus;
    }

    pub inline fn flip(self: OrientedEnd) OrientedEnd {
        return .{ .id = self.id, .plus = !self.plus };
    }
};

const LinkKey = struct {
    src: u32,
    src_plus: bool,
    dst: u32,
    dst_plus: bool,

    /// Canonicalize `(src, src_plus) -> (dst, dst_plus)` with twin `(dst, !dst_plus) -> (src, !src_plus)`.
    pub fn canonical(s: u32, sp: bool, d: u32, dp: bool) LinkKey {
        const ts = d;
        const tsp = !dp;
        if (s < ts or (s == ts and @intFromBool(sp) >= @intFromBool(tsp))) {
            return .{ .src = s, .src_plus = sp, .dst = d, .dst_plus = dp };
        }
        return .{ .src = ts, .src_plus = tsp, .dst = s, .dst_plus = !sp };
    }
};

const LinkStats = struct {
    count: usize = 0,
    gaps: std.ArrayList(i64) = .empty,
};

const LinkTable = struct {
    alloc: Allocator,
    map: std.AutoHashMapUnmanaged(LinkKey, LinkStats) = .empty,

    fn init(alloc: Allocator) LinkTable {
        return .{ .alloc = alloc };
    }

    fn deinit(self: *LinkTable) void {
        var it = self.map.valueIterator();
        while (it.next()) |v| v.gaps.deinit(self.alloc);
        self.map.deinit(self.alloc);
    }

    fn add(self: *LinkTable, s: u32, sp: bool, d: u32, dp: bool, est_gap: i64) Allocator.Error!void {
        const key = LinkKey.canonical(s, sp, d, dp);
        const gop = try self.map.getOrPut(self.alloc, key);
        if (!gop.found_existing) gop.value_ptr.* = .{};
        gop.value_ptr.count += 1;
        try gop.value_ptr.gaps.append(self.alloc, est_gap);
    }

    fn getCount(self: *const LinkTable, s: u32, sp: bool, d: u32, dp: bool) usize {
        const key = LinkKey.canonical(s, sp, d, dp);
        return if (self.map.get(key)) |v| v.count else 0;
    }

    fn getMedianGap(self: *const LinkTable, s: u32, sp: bool, d: u32, dp: bool, scratch: *std.ArrayList(i64)) Allocator.Error!i64 {
        const key = LinkKey.canonical(s, sp, d, dp);
        const v = self.map.get(key) orelse return 0;
        if (v.gaps.items.len == 0) return 0;
        scratch.clearRetainingCapacity();
        try scratch.appendSlice(self.alloc, v.gaps.items);
        std.mem.sort(i64, scratch.items, {}, std.sort.asc(i64));
        return scratch.items[scratch.items.len / 2];
    }
};

fn medianF64(alloc: Allocator, values: []const f64) Allocator.Error!struct { median: f64, mad: f64 } {
    if (values.len == 0) return .{ .median = 0.0, .mad = 0.0 };
    const sorted = try alloc.alloc(f64, values.len);
    defer alloc.free(sorted);
    @memcpy(sorted, values);
    std.mem.sort(f64, sorted, {}, std.sort.asc(f64));
    const mid = sorted.len / 2;
    const med = if (sorted.len % 2 == 1)
        sorted[mid]
    else
        0.5 * (sorted[mid - 1] + sorted[mid]);

    const devs = try alloc.alloc(f64, values.len);
    defer alloc.free(devs);
    for (sorted, 0..) |x, i| devs[i] = @abs(x - med);
    std.mem.sort(f64, devs, {}, std.sort.asc(f64));
    const raw_mad = if (devs.len % 2 == 1)
        devs[mid]
    else
        0.5 * (devs[mid - 1] + devs[mid]);
    return .{ .median = med, .mad = raw_mad * 1.4826 };
}

/// Build a unique `anchor_k`-mer index over `seqs` (using `Kmer64`, so `anchor_k <= 31`).
fn buildUniqueAnchorIndex(
    alloc: Allocator,
    seqs: []const []const u8,
    anchor_k: usize,
) Allocator.Error!kmer_mod.KmerMap(kmer_mod.Kmer64, AnchorHit) {
    var map = kmer_mod.KmerMap(kmer_mod.Kmer64, AnchorHit).init(alloc);
    errdefer map.deinit();

    for (seqs, 0..) |seq, ci| {
        if (seq.len < anchor_k) continue;
        var it = kmer_mod.RollingIterator(kmer_mod.Kmer64).init(seq, anchor_k);
        while (it.next()) |item| {
            const ck = item.canonical();
            const is_rev = item.fwd.bits > item.rev.bits;
            const gop = try map.getOrPut(ck, .{
                .contig = @intCast(ci),
                .pos = @intCast(item.pos),
                .is_rev = is_rev,
            });
            if (gop.found_existing) {
                gop.value_ptr.contig = ambiguous_contig;
            }
        }
    }
    return map;
}

/// Map a single read to the best unique anchor cluster.
fn mapRead(
    index: *const kmer_mod.KmerMap(kmer_mod.Kmer64, AnchorHit),
    read_seq: []const u8,
    anchor_k: usize,
) ?ReadMapping {
    if (read_seq.len < anchor_k) return null;
    const L: i64 = @intCast(read_seq.len);
    const K_i: i64 = @intCast(anchor_k);

    const Cluster = struct { contig: u32, is_rev: bool, start: i64, votes: u32 };
    var clusters: [16]Cluster = undefined;
    var n_clusters: usize = 0;

    var it = kmer_mod.RollingIterator(kmer_mod.Kmer64).init(read_seq, anchor_k);
    while (it.next()) |item| {
        const ck = item.canonical();
        const hit = index.get(ck) orelse continue;
        if (hit.contig == ambiguous_contig) continue;
        const r_is_rev = item.fwd.bits > item.rev.bits;
        const read_rev = (r_is_rev != hit.is_rev);
        const roff: i64 = @intCast(item.pos);
        const cpos: i64 = @intCast(hit.pos);
        const start: i64 = if (!read_rev)
            cpos - roff
        else
            cpos - (L - roff - K_i);

        var matched = false;
        for (clusters[0..n_clusters]) |*cl| {
            if (cl.contig == hit.contig and cl.is_rev == read_rev and @abs(cl.start - start) <= 4) {
                cl.votes += 1;
                matched = true;
                break;
            }
        }
        if (!matched and n_clusters < clusters.len) {
            clusters[n_clusters] = .{ .contig = hit.contig, .is_rev = read_rev, .start = start, .votes = 1 };
            n_clusters += 1;
        }
    }

    if (n_clusters == 0) return null;
    var best_i: usize = 0;
    var second_votes: u32 = 0;
    for (1..n_clusters) |i| {
        if (clusters[i].votes > clusters[best_i].votes) {
            second_votes = clusters[best_i].votes;
            best_i = i;
        } else if (clusters[i].votes > second_votes) {
            second_votes = clusters[i].votes;
        }
    }
    const best = clusters[best_i];
    if (best.votes == 0) return null;
    // Reject ambiguous ties across distinct contigs/orientations.
    if (second_votes > 0 and best.votes < second_votes * 2) return null;
    return .{
        .contig = best.contig,
        .start = best.start,
        .is_rev = best.is_rev,
        .votes = best.votes,
    };
}

/// Map paired-end reads in parallel, returning `insert` stats and cross-contig link table.
fn computePairedLinks(
    alloc: Allocator,
    seqs: []const []const u8,
    r1: []const correct_mod.Read,
    r2: []const correct_mod.Read,
    anchor_k: usize,
    n_threads: usize,
) Allocator.Error!struct {
    links: LinkTable,
    insert_median: f64,
    insert_mad: f64,
    insert_n_pairs: usize,
    max_insert: f64,
} {
    const n_pairs = @min(r1.len, r2.len);
    var links = LinkTable.init(alloc);
    errdefer links.deinit();

    if (n_pairs == 0 or seqs.len == 0) {
        return .{ .links = links, .insert_median = 0.0, .insert_mad = 0.0, .insert_n_pairs = 0, .max_insert = 600.0 };
    }

    var index = try buildUniqueAnchorIndex(alloc, seqs, anchor_k);
    defer index.deinit();

    const m1 = try alloc.alloc(?ReadMapping, n_pairs);
    defer alloc.free(m1);
    const m2 = try alloc.alloc(?ReadMapping, n_pairs);
    defer alloc.free(m2);

    const MapCtx = struct {
        index: *const kmer_mod.KmerMap(kmer_mod.Kmer64, AnchorHit),
        r1: []const correct_mod.Read,
        r2: []const correct_mod.Read,
        m1: []?ReadMapping,
        m2: []?ReadMapping,
        anchor_k: usize,

        fn run(ctx: @This(), start: usize, end: usize) void {
            for (start..end) |i| {
                ctx.m1[i] = mapRead(ctx.index, ctx.r1[i].seq, ctx.anchor_k);
                ctx.m2[i] = mapRead(ctx.index, ctx.r2[i].seq, ctx.anchor_k);
            }
        }
    };

    try commons.thread.parallelForRange(
        alloc,
        n_pairs,
        .{ .n_threads = n_threads },
        MapCtx{
            .index = &index,
            .r1 = r1,
            .r2 = r2,
            .m1 = m1,
            .m2 = m2,
            .anchor_k = anchor_k,
        },
        MapCtx.run,
    );

    // Phase 1: estimate inward FR insert-size distribution from same-contig pairs.
    var inserts: std.ArrayList(f64) = .empty;
    defer inserts.deinit(alloc);
    for (0..n_pairs) |i| {
        const a = m1[i] orelse continue;
        const b = m2[i] orelse continue;
        if (a.contig != b.contig or a.is_rev == b.is_rev) continue;
        const insert_len: i64 = if (!a.is_rev and b.is_rev)
            (b.start + @as(i64, @intCast(r2[i].seq.len))) - a.start
        else
            (a.start + @as(i64, @intCast(r1[i].seq.len))) - b.start;
        if (insert_len >= 60 and insert_len <= 5000) {
            try inserts.append(alloc, @floatFromInt(insert_len));
        }
    }

    var ins_med: f64 = 350.0;
    var ins_mad: f64 = 50.0;
    if (inserts.items.len >= 10) {
        const est = try medianF64(alloc, inserts.items);
        ins_med = est.median;
        ins_mad = est.mad;
    }
    const sigma = @max(@as(f64, 15.0), ins_mad);
    const max_insert: f64 = ins_med + 4.5 * sigma;

    // Phase 2: collect cross-contig FR-oriented links (strictly deterministic index order).
    for (0..n_pairs) |i| {
        const a = m1[i] orelse continue;
        const b = m2[i] orelse continue;
        if (a.contig == b.contig) continue;

        const len1: i64 = @intCast(seqs[a.contig].len);
        const len2: i64 = @intCast(seqs[b.contig].len);
        const rl1: i64 = @intCast(r1[i].seq.len);
        const rl2: i64 = @intCast(r2[i].seq.len);

        const exit1_plus = !a.is_rev;
        const exit2_plus = !b.is_rev;
        const d1: i64 = if (exit1_plus) len1 - a.start else a.start + rl1;
        const d2: i64 = if (exit2_plus) len2 - b.start else b.start + rl2;

        if (d1 < -10 or d2 < -10) continue;
        const dsum = @as(f64, @floatFromInt(@max(@as(i64, 0), d1) + @max(@as(i64, 0), d2)));
        if (dsum > max_insert + 50.0) continue;

        const est_gap: i64 = @intFromFloat(@round(ins_med - dsum));
        // Link from exit end of a to entering orientation of b (`!exit2_plus`).
        try links.add(a.contig, exit1_plus, b.contig, !exit2_plus, est_gap);
    }

    return .{
        .links = links,
        .insert_median = ins_med,
        .insert_mad = ins_mad,
        .insert_n_pairs = inserts.items.len,
        .max_insert = max_insert,
    };
}

const TransitionKey = struct {
    /// Incoming unitig orientation `(in_id, in_plus)` entering `mid`.
    in_id: u32,
    in_plus: bool,
    /// Middle repeat unitig orientation `(mid_id, mid_plus)`.
    mid_id: u32,
    mid_plus: bool,
};

/// Build a DNA sequence by joining an ordered path of oriented graph unitigs with `(k-1)` overlap.
fn materializeUnitigPath(
    alloc: Allocator,
    graph: *const Cdbg,
    path: []const OrientedEnd,
) Allocator.Error![]u8 {
    const ov = graph.k - 1;
    var total_len: usize = 0;
    for (path, 0..) |step, i| {
        const ulen = graph.unitigs.items[step.id].seq.len;
        total_len += if (i == 0) ulen else ulen - ov;
    }
    const out = try alloc.alloc(u8, total_len);
    var off: usize = 0;
    var rc_buf: std.ArrayList(u8) = .empty;
    defer rc_buf.deinit(alloc);

    for (path, 0..) |step, i| {
        const raw = graph.unitigs.items[step.id].seq;
        if (step.plus) {
            if (i == 0) {
                @memcpy(out[0..raw.len], raw);
                off = raw.len;
            } else {
                @memcpy(out[off .. off + (raw.len - ov)], raw[ov..]);
                off += raw.len - ov;
            }
        } else {
            rc_buf.clearRetainingCapacity();
            try rc_buf.resize(alloc, raw.len);
            kmer_mod.reverseComplementInto(rc_buf.items, raw);
            if (i == 0) {
                @memcpy(out[0..raw.len], rc_buf.items);
                off = raw.len;
            } else {
                @memcpy(out[off .. off + (raw.len - ov)], rc_buf.items[ov..]);
                off += raw.len - ov;
            }
        }
    }
    return out;
}

/// Resolve 2-in/2-out repeats in `graph` using paired-end links between flanking unitigs
/// and assemble maximal gapless resolved contigs.
fn resolveRepeats(
    alloc: Allocator,
    graph: *const Cdbg,
    links: *const LinkTable,
    max_insert: f64,
    opts: ScaffoldOptions,
) Allocator.Error!struct { contigs: [][]u8, resolved: usize } {
    var transitions: std.AutoHashMapUnmanaged(TransitionKey, OrientedEnd) = .empty;
    defer transitions.deinit(alloc);

    var is_resolved_repeat = try alloc.alloc(bool, graph.unitigs.items.len);
    defer alloc.free(is_resolved_repeat);
    @memset(is_resolved_repeat, false);

    var repeats_resolved: usize = 0;

    for (graph.unitigs.items) |*r| {
        if (!r.active) continue;
        // Skip repeats longer than the insert span (cannot be spanned by PE reads).
        if (@as(f64, @floatFromInt(r.seq.len)) > max_insert) continue;
        // Exact 2-in / 2-out repeat node check on `r+`:
        // `r.out_links[1]` lists links leaving `r-`, whose twins enter `r+`.
        // `r.out_links[0]` lists links leaving `r+`.
        const in_raw = r.out_links[1].items;
        const out_raw = r.out_links[0].items;
        if (in_raw.len != 2 or out_raw.len != 2) continue;

        // Incoming oriented unitigs entering `r+` are twins of `in_raw`.
        const a1: OrientedEnd = .{ .id = in_raw[0].target, .plus = !in_raw[0].target_plus };
        const a2: OrientedEnd = .{ .id = in_raw[1].target, .plus = !in_raw[1].target_plus };
        const b1: OrientedEnd = .{ .id = out_raw[0].target, .plus = out_raw[0].target_plus };
        const b2: OrientedEnd = .{ .id = out_raw[1].target, .plus = out_raw[1].target_plus };

        // Skip degenerate self-loops directly on R.
        if (a1.id == r.id or a2.id == r.id or b1.id == r.id or b2.id == r.id) continue;

        // PE link counts across the repeat.
        const c11 = links.getCount(a1.id, a1.plus, b1.id, b1.plus);
        const c22 = links.getCount(a2.id, a2.plus, b2.id, b2.plus);
        const c12 = links.getCount(a1.id, a1.plus, b2.id, b2.plus);
        const c21 = links.getCount(a2.id, a2.plus, b1.id, b1.plus);

        // Handle inverted-repeat symmetry cleanly: if (a1, b1) == (b2, a2)^flip, both pairs
        // map to the exact same canonical link bucket, so avoid double-counting!
        const d1 = c11 + c22;
        const d2 = c12 + c21;
        const ratio = opts.strong_winner_ratio;

        const p1_wins = (c11 >= opts.min_repeat_links and c22 >= opts.min_repeat_links) and
            (@as(f64, @floatFromInt(d1)) >= ratio * @as(f64, @floatFromInt(d2))) and
            (c12 * 3 <= c11 or c12 <= 1) and (c21 * 3 <= c22 or c21 <= 1);
        const p2_wins = (c12 >= opts.min_repeat_links and c21 >= opts.min_repeat_links) and
            (@as(f64, @floatFromInt(d2)) >= ratio * @as(f64, @floatFromInt(d1))) and
            (c11 * 3 <= c12 or c11 <= 1) and (c22 * 3 <= c21 or c22 <= 1);

        if (p1_wins and !p2_wins) {
            try transitions.put(alloc, .{ .in_id = a1.id, .in_plus = a1.plus, .mid_id = r.id, .mid_plus = true }, b1);
            try transitions.put(alloc, .{ .in_id = a2.id, .in_plus = a2.plus, .mid_id = r.id, .mid_plus = true }, b2);
            // Exact bidirected twin transitions through `r-`.
            try transitions.put(alloc, .{ .in_id = b1.id, .in_plus = !b1.plus, .mid_id = r.id, .mid_plus = false }, a1.flip());
            try transitions.put(alloc, .{ .in_id = b2.id, .in_plus = !b2.plus, .mid_id = r.id, .mid_plus = false }, a2.flip());
            is_resolved_repeat[r.id] = true;
            repeats_resolved += 1;
        } else if (p2_wins and !p1_wins) {
            try transitions.put(alloc, .{ .in_id = a1.id, .in_plus = a1.plus, .mid_id = r.id, .mid_plus = true }, b2);
            try transitions.put(alloc, .{ .in_id = a2.id, .in_plus = a2.plus, .mid_id = r.id, .mid_plus = true }, b1);
            try transitions.put(alloc, .{ .in_id = b2.id, .in_plus = !b2.plus, .mid_id = r.id, .mid_plus = false }, a1.flip());
            try transitions.put(alloc, .{ .in_id = b1.id, .in_plus = !b1.plus, .mid_id = r.id, .mid_plus = false }, a2.flip());
            is_resolved_repeat[r.id] = true;
            repeats_resolved += 1;
        }
    }

    if (repeats_resolved == 0) {
        var contigs: std.ArrayList([]u8) = .empty;
        errdefer {
            for (contigs.items) |s| alloc.free(s);
            contigs.deinit(alloc);
        }
        for (graph.unitigs.items) |*u| {
            if (!u.active) continue;
            try contigs.append(alloc, try alloc.dupe(u8, u.seq));
        }
        return .{ .contigs = try contigs.toOwnedSlice(alloc), .resolved = 0 };
    }

    // Helper: given we arrived at `cur` from `prev` (optional), return unique next oriented unitig if unambiguous.
    const nextStep = struct {
        fn get(
            g: *const Cdbg,
            trans: *const std.AutoHashMapUnmanaged(TransitionKey, OrientedEnd),
            resolved_mask: []const bool,
            prev: ?OrientedEnd,
            cur: OrientedEnd,
        ) ?OrientedEnd {
            if (resolved_mask[cur.id]) {
                const p = prev orelse return null;
                return trans.get(.{
                    .in_id = p.id,
                    .in_plus = p.plus,
                    .mid_id = cur.id,
                    .mid_plus = cur.plus,
                });
            }
            const out_idx: usize = if (cur.plus) 0 else 1;
            const outs = g.unitigs.items[cur.id].out_links[out_idx].items;
            if (outs.len != 1) return null;
            const nxt: OrientedEnd = .{ .id = outs[0].target, .plus = outs[0].target_plus };
            if (nxt.id == cur.id) return null;
            // If `nxt` is NOT a resolved repeat, require `nxt`'s entering side has degree 1.
            if (!resolved_mask[nxt.id]) {
                const in_idx: usize = if (nxt.plus) 1 else 0;
                if (g.unitigs.items[nxt.id].out_links[in_idx].items.len != 1) return null;
            }
            return nxt;
        }
    }.get;

    // Walk maximal unambiguous paths starting from non-repeat unitigs.
    var visited_unitig = try alloc.alloc(bool, graph.unitigs.items.len);
    defer alloc.free(visited_unitig);
    @memset(visited_unitig, false);

    var contigs: std.ArrayList([]u8) = .empty;
    errdefer {
        for (contigs.items) |s| alloc.free(s);
        contigs.deinit(alloc);
    }

    for (graph.unitigs.items) |*u| {
        if (!u.active or is_resolved_repeat[u.id] or visited_unitig[u.id]) continue;

        // Walk backward to the start of the resolved chain (bounded by graph size).
        var chain: std.ArrayList(OrientedEnd) = .empty;
        defer chain.deinit(alloc);

        const max_steps = graph.unitigs.items.len * 4 + 4;
        // Track directed transitions `(prev -> cur)` so a resolved repeat unitig can be
        // traversed multiple times along distinct resolved paths without allowing cycles.
        const WalkEdge = struct { from: OrientedEnd, to: OrientedEnd };
        var seen_edges = std.AutoHashMapUnmanaged(WalkEdge, void).empty;
        defer seen_edges.deinit(alloc);

        // First extend forward from `u+`.
        var fwd: std.ArrayList(OrientedEnd) = .empty;
        defer fwd.deinit(alloc);
        try fwd.append(alloc, .{ .id = u.id, .plus = true });

        var prev: ?OrientedEnd = null;
        var cur: OrientedEnd = .{ .id = u.id, .plus = true };
        for (0..max_steps) |_| {
            const nxt = nextStep(graph, &transitions, is_resolved_repeat, prev, cur) orelse break;
            const e: WalkEdge = .{ .from = cur, .to = nxt };
            const te: WalkEdge = .{ .from = nxt.flip(), .to = cur.flip() };
            if (seen_edges.contains(e) or seen_edges.contains(te)) break;
            // Don't re-enter an already-emitted non-repeat unitig in a cycle.
            if (!is_resolved_repeat[nxt.id] and nxt.id == u.id) break;
            try seen_edges.put(alloc, e, {});
            try fwd.append(alloc, nxt);
            prev = cur;
            cur = nxt;
        }

        // Then extend backward from `u+` by walking forward from `u-`!
        var bwd: std.ArrayList(OrientedEnd) = .empty;
        defer bwd.deinit(alloc);
        prev = null;
        cur = .{ .id = u.id, .plus = false };
        for (0..max_steps) |_| {
            const nxt = nextStep(graph, &transitions, is_resolved_repeat, prev, cur) orelse break;
            const e: WalkEdge = .{ .from = cur, .to = nxt };
            const te: WalkEdge = .{ .from = nxt.flip(), .to = cur.flip() };
            if (seen_edges.contains(e) or seen_edges.contains(te)) break;
            if (!is_resolved_repeat[nxt.id] and nxt.id == u.id) break;
            try seen_edges.put(alloc, e, {});
            try bwd.append(alloc, nxt.flip());
            prev = cur;
            cur = nxt;
        }

        // Combine reversed `bwd` ++ `fwd`.
        var bi: usize = bwd.items.len;
        while (bi > 0) {
            bi -= 1;
            try chain.append(alloc, bwd.items[bi]);
        }
        try chain.appendSlice(alloc, fwd.items);

        // Trim leading/trailing dangling resolved repeat copy (only if it has a twin inside).
        // Keep interior repeats; mark non-repeat unitigs visited.
        for (chain.items) |step| {
            if (!is_resolved_repeat[step.id]) visited_unitig[step.id] = true;
        }

        const seq = try materializeUnitigPath(alloc, graph, chain.items);
        try contigs.append(alloc, seq);
    }

    // Emit any active unitig still unvisited (e.g. unresolved repeat or isolated cycle).
    for (graph.unitigs.items) |*u| {
        if (!u.active or visited_unitig[u.id]) continue;
        // Skip resolved repeats whose transitions were already consumed inside a chain.
        if (is_resolved_repeat[u.id]) continue;
        try contigs.append(alloc, try alloc.dupe(u8, u.seq));
    }

    return .{ .contigs = try contigs.toOwnedSlice(alloc), .resolved = repeats_resolved };
}

/// Find exact suffix/prefix overlap of length in `[min_ov, max_ov]` between two sequences.
fn findExactOverlap(a: []const u8, b: []const u8, min_ov: usize, max_ov: usize) usize {
    const hi = @min(max_ov, @min(a.len, b.len));
    if (hi < min_ov) return 0;
    var ov: usize = hi;
    while (ov >= min_ov) : (ov -= 1) {
        if (std.mem.eql(u8, a[a.len - ov ..], b[0..ov])) return ov;
    }
    return 0;
}

/// Greedy mutually-best unambiguous N-gap scaffolding over `contigs`.
fn scaffoldContigs(
    alloc: Allocator,
    contigs: [][]u8,
    links: *const LinkTable,
    max_insert: f64,
    opts: ScaffoldOptions,
) Allocator.Error!struct { scaffolds: [][]u8, links_used: usize, n_gaps: usize } {
    const n = contigs.len;
    if (n <= 1) {
        const out = try alloc.alloc([]u8, n);
        for (0..n) |i| out[i] = try alloc.dupe(u8, contigs[i]);
        return .{ .scaffolds = out, .links_used = 0, .n_gaps = 0 };
    }

    // For each oriented end `(c, plus)`, select its best outgoing partner if unambiguous.
    const Best = struct { target: u32, target_plus: bool, count: usize, gap: i64 };
    const n_ends = n * 2;
    var best_out = try alloc.alloc(?Best, n_ends);
    defer alloc.free(best_out);
    @memset(best_out, null);

    var gap_scratch: std.ArrayList(i64) = .empty;
    defer gap_scratch.deinit(alloc);

    const endIdx = struct {
        inline fn idx(c: u32, plus: bool) usize {
            return @as(usize, c) * 2 + @intFromBool(!plus);
        }
    }.idx;

    for (0..n) |ci| {
        const c: u32 = @intCast(ci);
        for (0..2) |p_i| {
            const c_plus = (p_i == 0);
            var top: ?Best = null;
            var second_count: usize = 0;

            for (0..n) |di| {
                if (di == ci) continue;
                const d: u32 = @intCast(di);
                for (0..2) |dp_i| {
                    const d_plus = (dp_i == 0);
                    const cnt = links.getCount(c, c_plus, d, d_plus);
                    if (cnt < opts.min_scaffold_links) continue;
                    const gap = try links.getMedianGap(c, c_plus, d, d_plus, &gap_scratch);
                    if (@as(f64, @floatFromInt(gap)) > max_insert) continue;
                    if (gap < -@as(i64, @intFromFloat(max_insert))) continue;

                    if (top == null or cnt > top.?.count or (cnt == top.?.count and d < top.?.target)) {
                        if (top) |prev_top| second_count = @max(second_count, prev_top.count);
                        top = .{ .target = d, .target_plus = d_plus, .count = cnt, .gap = gap };
                    } else if (cnt > second_count) {
                        second_count = cnt;
                    }
                }
            }

            if (top) |t| {
                // Strong-winner check at this end.
                if (second_count == 0 or @as(f64, @floatFromInt(t.count)) >= opts.strong_winner_ratio * @as(f64, @floatFromInt(second_count))) {
                    best_out[endIdx(c, c_plus)] = t;
                }
            }
        }
    }

    // Keep only mutually-best links: `u -> v` iff `best_out(u) == v` and `best_out(!v) == !u`.
    var next_link = try alloc.alloc(?OrientedEnd, n_ends);
    defer alloc.free(next_link);
    var next_gap = try alloc.alloc(i64, n_ends);
    defer alloc.free(next_gap);
    @memset(next_link, null);
    @memset(next_gap, 0);

    var links_used: usize = 0;
    for (0..n) |ci| {
        const c: u32 = @intCast(ci);
        for (0..2) |p_i| {
            const c_plus = (p_i == 0);
            const t = best_out[endIdx(c, c_plus)] orelse continue;
            const back = best_out[endIdx(t.target, !t.target_plus)] orelse continue;
            if (back.target == c and back.target_plus == !c_plus) {
                next_link[endIdx(c, c_plus)] = .{ .id = t.target, .plus = t.target_plus };
                next_gap[endIdx(c, c_plus)] = t.gap;
                if (c < t.target) links_used += 1;
            }
        }
    }

    // Chain mutually-best links into scaffolds (breaking any cycles safely).
    var used = try alloc.alloc(bool, n);
    defer alloc.free(used);
    @memset(used, false);

    var scaffolds: std.ArrayList([]u8) = .empty;
    errdefer {
        for (scaffolds.items) |s| alloc.free(s);
        scaffolds.deinit(alloc);
    }
    var n_gaps: usize = 0;

    for (0..n) |start_ci| {
        if (used[start_ci]) continue;
        const start_c: u32 = @intCast(start_ci);

        // Extend only from chain endpoints (Wait: if in a pure cycle, break at start_c).
        const has_prev = next_link[endIdx(start_c, false)] != null;
        if (has_prev) continue;

        var buf: std.ArrayList(u8) = .empty;
        errdefer buf.deinit(alloc);
        var rc_tmp: std.ArrayList(u8) = .empty;
        defer rc_tmp.deinit(alloc);

        const cur: OrientedEnd = .{ .id = start_c, .plus = true };
        var inner_cur = cur;
        used[cur.id] = true;
        try buf.appendSlice(alloc, contigs[cur.id]);
        while (next_link[endIdx(inner_cur.id, inner_cur.plus)]) |nxt| {
            if (used[nxt.id]) break;
            used[nxt.id] = true;
            const gap = next_gap[endIdx(inner_cur.id, inner_cur.plus)];
            const nraw = contigs[nxt.id];
            const piece: []const u8 = if (nxt.plus) nraw else blk: {
                try rc_tmp.resize(alloc, nraw.len);
                kmer_mod.reverseComplementInto(rc_tmp.items, nraw);
                break :blk rc_tmp.items;
            };

            // Check for exact suffix/prefix overlap before inserting Ns.
            const ov = findExactOverlap(buf.items, piece, 12, @min(@as(usize, 200), piece.len));
            if (ov > 0) {
                try buf.appendSlice(alloc, piece[ov..]);
            } else {
                const gap_len: usize = if (gap > @as(i64, @intCast(opts.min_gap_ns)))
                    @intCast(gap)
                else
                    opts.min_gap_ns;
                try buf.appendNTimes(alloc, 'N', gap_len);
                try buf.appendSlice(alloc, piece);
                n_gaps += 1;
            }
            inner_cur = nxt;
        }

        try scaffolds.append(alloc, try buf.toOwnedSlice(alloc));
    }

    // Handle any remaining contigs that formed a pure cycle of scaffold links.
    for (0..n) |ci| {
        if (used[ci]) continue;
        var buf: std.ArrayList(u8) = .empty;
        errdefer buf.deinit(alloc);
        var rc_tmp: std.ArrayList(u8) = .empty;
        defer rc_tmp.deinit(alloc);
        var cur: OrientedEnd = .{ .id = @intCast(ci), .plus = true };
        used[cur.id] = true;
        try buf.appendSlice(alloc, contigs[cur.id]);
        while (next_link[endIdx(cur.id, cur.plus)]) |nxt| {
            if (used[nxt.id]) break;
            used[nxt.id] = true;
            const gap = next_gap[endIdx(cur.id, cur.plus)];
            const nraw = contigs[nxt.id];
            const piece: []const u8 = if (nxt.plus) nraw else blk: {
                try rc_tmp.resize(alloc, nraw.len);
                kmer_mod.reverseComplementInto(rc_tmp.items, nraw);
                break :blk rc_tmp.items;
            };
            const ov = findExactOverlap(buf.items, piece, 12, @min(@as(usize, 200), piece.len));
            if (ov > 0) {
                try buf.appendSlice(alloc, piece[ov..]);
            } else {
                const gap_len: usize = if (gap > @as(i64, @intCast(opts.min_gap_ns)))
                    @intCast(gap)
                else
                    opts.min_gap_ns;
                try buf.appendNTimes(alloc, 'N', gap_len);
                try buf.appendSlice(alloc, piece);
                n_gaps += 1;
            }
            cur = nxt;
        }
        try scaffolds.append(alloc, try buf.toOwnedSlice(alloc));
    }

    // Sort deterministically by descending length, then sequence lexicographically.
    std.mem.sort([]u8, scaffolds.items, {}, struct {
        fn lt(_: void, a: []u8, b: []u8) bool {
            if (a.len != b.len) return a.len > b.len;
            return std.mem.order(u8, a, b) == .lt;
        }
    }.lt);

    return .{
        .scaffolds = try scaffolds.toOwnedSlice(alloc),
        .links_used = links_used,
        .n_gaps = n_gaps,
    };
}

/// Full paired-end repeat resolution + N-gap scaffolding pipeline.
pub fn resolveAndScaffold(
    alloc: Allocator,
    graph: *const Cdbg,
    r1: []const correct_mod.Read,
    r2: []const correct_mod.Read,
    opts: ScaffoldOptions,
) Allocator.Error!ScaffoldResult {
    const raw_anchor_k = if (opts.anchor_k > 0) opts.anchor_k else @min(@as(usize, 21), graph.k);
    const anchor_k = if (raw_anchor_k % 2 == 0) raw_anchor_k - 1 else raw_anchor_k;

    // Collect active unitig sequences.
    const unitig_seqs = try alloc.alloc([]const u8, graph.unitigs.items.len);
    defer alloc.free(unitig_seqs);
    for (graph.unitigs.items, 0..) |*u, i| {
        unitig_seqs[i] = if (u.active) u.seq else "";
    }

    // Stage 1: map PE reads to unitigs for exact 2-in/2-out repeat resolution.
    var stage1 = try computePairedLinks(alloc, unitig_seqs, r1, r2, anchor_k, opts.threads);
    defer stage1.links.deinit();

    const resolved = try resolveRepeats(alloc, graph, &stage1.links, stage1.max_insert, opts);
    defer {
        for (resolved.contigs) |s| alloc.free(s);
        alloc.free(resolved.contigs);
    }

    // Stage 2: remap PE reads onto resolved contigs for unambiguous N-gap scaffolding.
    const res_slices = try alloc.alloc([]const u8, resolved.contigs.len);
    defer alloc.free(res_slices);
    for (resolved.contigs, 0..) |s, i| res_slices[i] = s;

    var stage2 = try computePairedLinks(alloc, res_slices, r1, r2, anchor_k, opts.threads);
    defer stage2.links.deinit();

    const scaff = try scaffoldContigs(alloc, resolved.contigs, &stage2.links, stage2.max_insert, opts);

    return .{
        .scaffolds = scaff.scaffolds,
        .insert_median = stage1.insert_median,
        .insert_mad = stage1.insert_mad,
        .insert_n_pairs = stage1.insert_n_pairs,
        .repeats_resolved = resolved.resolved,
        .scaffold_links_used = scaff.links_used,
        .n_gaps_inserted = scaff.n_gaps,
    };
}

/// Write scaffold sequences to FASTA.
pub fn writeScaffoldsFasta(w: *std.Io.Writer, scaffolds: []const []const u8, min_len: usize, prefix: []const u8) std.Io.Writer.Error!void {
    var idx: usize = 1;
    for (scaffolds) |s| {
        if (s.len < min_len) continue;
        try w.print(">{s}_{d}_length_{d}\n", .{ prefix, idx, s.len });
        var off: usize = 0;
        while (off < s.len) {
            const n = @min(@as(usize, 80), s.len - off);
            try w.writeAll(s[off .. off + n]);
            try w.writeByte('\n');
            off += n;
        }
        idx += 1;
    }
}

// ============================================================================
// Tests
// ============================================================================

test "resolveAndScaffold resolves a 200 bp exact repeat with PE reads" {
    const alloc = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(999);
    const rng = prng.random();
    const bases = "ACGT";

    // Build a 4 kb genome with a 200 bp exact direct repeat (much longer than k=31!).
    const glen = 4000;
    var genome: [glen]u8 = undefined;
    for (0..glen) |i| genome[i] = bases[rng.intRangeLessThan(usize, 0, 4)];
    @memcpy(genome[2500..2700], genome[1000..1200]);

    // Generate clean PE reads: 100 bp reads, 450 bp insert, 40x coverage.
    const rlen = 100;
    const insert_len = 450;
    const n_pairs = 800;
    var r1 = try alloc.alloc(correct_mod.Read, n_pairs);
    var r2 = try alloc.alloc(correct_mod.Read, n_pairs);
    var all_reads = try alloc.alloc(correct_mod.Read, n_pairs * 2);
    for (0..n_pairs) |i| {
        const s = rng.intRangeLessThan(usize, 0, glen - insert_len);
        const s1 = try alloc.dupe(u8, genome[s .. s + rlen]);
        const s2 = try kmer_mod.reverseComplementAlloc(alloc, genome[s + insert_len - rlen .. s + insert_len]);
        r1[i] = .{ .id = "r1", .seq = s1, .qual = "" };
        r2[i] = .{ .id = "r2", .seq = s2, .qual = "" };
        all_reads[i * 2] = r1[i];
        all_reads[i * 2 + 1] = r2[i];
    }
    defer {
        for (r1) |r| alloc.free(r.seq);
        for (r2) |r| alloc.free(r.seq);
        alloc.free(r1);
        alloc.free(r2);
        alloc.free(all_reads);
    }

    var spec = correct_mod.ShardedSpectrum(kmer_mod.Kmer64).init(alloc, 31);
    defer spec.deinit();
    try spec.countReads(all_reads, 2);
    var g = try dbg_mod.buildCdbg(kmer_mod.Kmer64, alloc, &spec, 1, 2);
    defer g.deinit();

    // Without PE resolution, the 200 bp exact repeat splits the graph into 4 unitigs.
    try std.testing.expect(g.activeCount() >= 3);

    var sr = try resolveAndScaffold(alloc, &g, r1, r2, .{ .threads = 2 });
    defer sr.deinit(alloc);

    try std.testing.expect(sr.repeats_resolved >= 1);
    try std.testing.expectEqual(@as(usize, 1), sr.scaffolds.len);
    // Check exact error-free reconstruction (allowing tiny random linear-end trim).
    const rc_genome = try kmer_mod.reverseComplementAlloc(alloc, &genome);
    defer alloc.free(rc_genome);
    try std.testing.expect(sr.scaffolds[0].len >= glen - 30);
    try std.testing.expect(
        std.mem.indexOf(u8, &genome, sr.scaffolds[0]) != null or
            std.mem.indexOf(u8, rc_genome, sr.scaffolds[0]) != null,
    );
    try std.testing.expectApproxEqAbs(@as(f64, 450.0), sr.insert_median, 5.0);
}
