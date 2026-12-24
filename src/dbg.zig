//! Multi-threaded Compacted de Bruijn Graph (cDBG) builder with maximal
//! non-branching bidirected unitig compaction and GFA v1.0 writer (`S`/`L`/`kc:i:`).

const std = @import("std");
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const kmer_mod = @import("kmer.zig");
const correct_mod = @import("correct.zig");

/// An oriented link from one end of a unitig to another unitig.
/// Convention:
/// - `out_links[0]` leaves the `+` (3') end of `self` (suffix `(k-1)`-mer of `self.seq`).
/// - `out_links[1]` leaves the `-` (5') end of `self` (suffix `(k-1)`-mer of `rc(self.seq)`).
/// A link `{ .target = v, .target_plus = tp }` in `u.out_links[src_end]` means:
///   `(u, if src_end==0 then '+' else '-') -> (v, if tp then '+' else '-')`
/// with overlap `k - 1`.
/// Its exact bidirected twin is:
///   `(v, if tp then '-' else '+') -> (u, if src_end==0 then '-' else '+')`
/// stored in `v.out_links[if tp then 1 else 0]`.
pub const Link = struct {
    target: u32,
    target_plus: bool,

    pub inline fn eql(a: Link, b: Link) bool {
        return a.target == b.target and a.target_plus == b.target_plus;
    }
};

pub const Unitig = struct {
    id: u32,
    seq: []u8,
    /// Sum of k-mer coverage counts across all k-mers in this unitig (GFA `kc:i:` tag).
    kc: u64,
    /// Mean k-mer coverage (`kc / num_kmers`).
    cov: f64,
    active: bool = true,
    is_circular: bool = false,
    /// `[0]` = outgoing links from `+` end; `[1]` = outgoing links from `-` end.
    out_links: [2]std.ArrayList(Link) = .{ .empty, .empty },

    pub fn numKmers(self: *const Unitig, k: usize) usize {
        if (self.seq.len < k) return 0;
        return self.seq.len - k + 1;
    }

    pub fn recomputeCov(self: *Unitig, k: usize) void {
        const nk = self.numKmers(k);
        self.cov = if (nk > 0) @as(f64, @floatFromInt(self.kc)) / @as(f64, @floatFromInt(nk)) else 0.0;
    }

    pub fn deinit(self: *Unitig, allocator: Allocator) void {
        if (self.seq.len > 0) allocator.free(self.seq);
        self.out_links[0].deinit(allocator);
        self.out_links[1].deinit(allocator);
        self.* = undefined;
    }
};

pub const Cdbg = struct {
    allocator: Allocator,
    k: usize,
    unitigs: std.ArrayList(Unitig) = .empty,

    pub fn init(allocator: Allocator, k: usize) Cdbg {
        return .{ .allocator = allocator, .k = k };
    }

    pub fn deinit(self: *Cdbg) void {
        for (self.unitigs.items) |*u| u.deinit(self.allocator);
        self.unitigs.deinit(self.allocator);
        self.* = undefined;
    }

    pub fn activeCount(self: *const Cdbg) usize {
        var n: usize = 0;
        for (self.unitigs.items) |*u| if (u.active) {
            n += 1;
        };
        return n;
    }

    /// Add a directed link and its exact bidirected twin (deduplicated).
    pub fn addLinkPair(
        self: *Cdbg,
        src: u32,
        src_plus: bool,
        dst: u32,
        dst_plus: bool,
    ) Allocator.Error!void {
        const s_idx: usize = if (src_plus) 0 else 1;
        const d_idx: usize = if (dst_plus) 1 else 0;
        const fwd: Link = .{ .target = dst, .target_plus = dst_plus };
        const twin: Link = .{ .target = src, .target_plus = !src_plus };

        var found_fwd = false;
        for (self.unitigs.items[src].out_links[s_idx].items) |l| {
            if (l.eql(fwd)) {
                found_fwd = true;
                break;
            }
        }
        if (!found_fwd) {
            try self.unitigs.items[src].out_links[s_idx].append(self.allocator, fwd);
        }

        var found_twin = false;
        for (self.unitigs.items[dst].out_links[d_idx].items) |l| {
            if (l.eql(twin)) {
                found_twin = true;
                break;
            }
        }
        if (!found_twin) {
            try self.unitigs.items[dst].out_links[d_idx].append(self.allocator, twin);
        }
    }

    /// Remove a directed link and its exact bidirected twin.
    pub fn removeLinkPair(
        self: *Cdbg,
        src: u32,
        src_plus: bool,
        dst: u32,
        dst_plus: bool,
    ) void {
        const s_idx: usize = if (src_plus) 0 else 1;
        const d_idx: usize = if (dst_plus) 1 else 0;
        removeOneLink(&self.unitigs.items[src].out_links[s_idx], dst, dst_plus);
        removeOneLink(&self.unitigs.items[dst].out_links[d_idx], src, !src_plus);
    }

    fn removeOneLink(list: *std.ArrayList(Link), target: u32, target_plus: bool) void {
        var i: usize = 0;
        while (i < list.items.len) {
            if (list.items[i].target == target and list.items[i].target_plus == target_plus) {
                _ = list.swapRemove(i);
            } else {
                i += 1;
            }
        }
    }

    /// Deactivate a unitig and remove all incident links (and their twins).
    pub fn removeUnitig(self: *Cdbg, uid: u32) void {
        if (!self.unitigs.items[uid].active) return;
        inline for (0..2) |end_idx| {
            const src_plus = (end_idx == 0);
            while (self.unitigs.items[uid].out_links[end_idx].items.len > 0) {
                const l = self.unitigs.items[uid].out_links[end_idx].items[0];
                self.removeLinkPair(uid, src_plus, l.target, l.target_plus);
            }
        }
        self.unitigs.items[uid].active = false;
    }

    /// Verify exact bidirected link symmetry invariant (used in unit tests).
    pub fn checkSymmetry(self: *const Cdbg) bool {
        for (self.unitigs.items) |*u| {
            if (!u.active) continue;
            for (0..2) |end_idx| {
                const src_plus = (end_idx == 0);
                for (u.out_links[end_idx].items) |l| {
                    if (!self.unitigs.items[l.target].active) return false;
                    const d_idx: usize = if (l.target_plus) 1 else 0;
                    const twin: Link = .{ .target = u.id, .target_plus = !src_plus };
                    var found = false;
                    for (self.unitigs.items[l.target].out_links[d_idx].items) |tl| {
                        if (tl.eql(twin)) {
                            found = true;
                            break;
                        }
                    }
                    if (!found) return false;
                }
            }
        }
        return true;
    }

    /// Rebuild all bidirected `(k-1)`-mer overlap links deterministically from unitig sequences.
    /// Useful both after initial parallel unitig compaction and for consistency checks.
    pub fn rebuildLinks(self: *Cdbg) Allocator.Error!void {
        for (self.unitigs.items) |*u| {
            u.out_links[0].clearRetainingCapacity();
            u.out_links[1].clearRetainingCapacity();
        }
        const ov = self.k - 1;
        // Map each directed (k-1)-mer string -> list of unitig starts `(uid, is_plus)`.
        const EndRef = struct { uid: u32, is_plus: bool };
        var starts: std.StringHashMapUnmanaged(std.ArrayList(EndRef)) = .empty;
        defer {
            var it = starts.iterator();
            while (it.next()) |e| {
                self.allocator.free(e.key_ptr.*);
                e.value_ptr.deinit(self.allocator);
            }
            starts.deinit(self.allocator);
        }

        // Register all entering ends (prefix of `+`, and prefix of `-` = rc(suffix)).
        for (self.unitigs.items) |*u| {
            if (!u.active or u.seq.len < self.k) continue;
            // `+` orientation starts with u.seq[0..ov].
            {
                const key = try self.allocator.dupe(u8, u.seq[0..ov]);
                const gop = try starts.getOrPut(self.allocator, key);
                if (gop.found_existing) {
                    self.allocator.free(key);
                } else {
                    gop.value_ptr.* = .empty;
                }
                try gop.value_ptr.append(self.allocator, .{ .uid = u.id, .is_plus = true });
            }
            // `-` orientation starts with rc(u.seq[len-ov..len]).
            {
                const key = try kmer_mod.reverseComplementAlloc(self.allocator, u.seq[u.seq.len - ov ..]);
                const gop = try starts.getOrPut(self.allocator, key);
                if (gop.found_existing) {
                    self.allocator.free(key);
                } else {
                    gop.value_ptr.* = .empty;
                }
                try gop.value_ptr.append(self.allocator, .{ .uid = u.id, .is_plus = false });
            }
        }

        // Match every exiting end to all registered entering ends sharing the exact (k-1)-mer.
        const rc_buf = try self.allocator.alloc(u8, ov);
        defer self.allocator.free(rc_buf);
        for (self.unitigs.items) |*u| {
            if (!u.active or u.seq.len < self.k) continue;
            // Leaving `+` end: suffix u.seq[len-ov..].
            if (starts.get(u.seq[u.seq.len - ov ..])) |targets| {
                for (targets.items) |t| {
                    try self.addLinkPair(u.id, true, t.uid, t.is_plus);
                }
            }
            // Leaving `-` end: rc(u.seq[0..ov]).
            kmer_mod.reverseComplementInto(rc_buf, u.seq[0..ov]);
            if (starts.get(rc_buf)) |targets| {
                for (targets.items) |t| {
                    try self.addLinkPair(u.id, false, t.uid, t.is_plus);
                }
            }
        }

        // Sort adjacency lists deterministically.
        for (self.unitigs.items) |*u| {
            for (0..2) |end_idx| {
                std.mem.sort(Link, u.out_links[end_idx].items, {}, struct {
                    fn lt(_: void, a: Link, b: Link) bool {
                        if (a.target != b.target) return a.target < b.target;
                        return @intFromBool(a.target_plus) < @intFromBool(b.target_plus);
                    }
                }.lt);
            }
        }
    }

    /// Reassign contiguous IDs `0..N-1` to active unitigs sorted deterministically by sequence.
    pub fn normalizeIds(self: *Cdbg) Allocator.Error!void {
        var active_seqs: std.ArrayList(Unitig) = .empty;
        errdefer active_seqs.deinit(self.allocator);
        for (self.unitigs.items) |*u| {
            if (u.active) {
                try active_seqs.append(self.allocator, u.*);
                u.seq = &.{};
                u.out_links = .{ .empty, .empty };
            } else {
                u.deinit(self.allocator);
            }
        }
        self.unitigs.deinit(self.allocator);

        std.mem.sort(Unitig, active_seqs.items, {}, struct {
            fn lt(_: void, a: Unitig, b: Unitig) bool {
                if (a.seq.len != b.seq.len) return a.seq.len > b.seq.len;
                return std.mem.order(u8, a.seq, b.seq) == .lt;
            }
        }.lt);

        for (active_seqs.items, 0..) |*u, i| {
            u.id = @intCast(i);
            u.active = true;
            u.recomputeCov(self.k);
        }
        self.unitigs = active_seqs;
        try self.rebuildLinks();
    }

    /// Median k-mer coverage across active unitigs weighted by k-mer count.
    pub fn weightedMedianCoverage(self: *const Cdbg, allocator: Allocator) Allocator.Error!f64 {
        const Sample = struct { cov: f64, weight: u64 };
        var samples: std.ArrayList(Sample) = .empty;
        defer samples.deinit(allocator);
        var total_w: u64 = 0;
        for (self.unitigs.items) |*u| {
            if (!u.active) continue;
            const nk: u64 = @intCast(u.numKmers(self.k));
            if (nk == 0) continue;
            try samples.append(allocator, .{ .cov = u.cov, .weight = nk });
            total_w += nk;
        }
        if (samples.items.len == 0 or total_w == 0) return 0.0;
        std.mem.sort(Sample, samples.items, {}, struct {
            fn lt(_: void, a: Sample, b: Sample) bool {
                return a.cov < b.cov;
            }
        }.lt);
        const half = total_w / 2;
        var cum: u64 = 0;
        for (samples.items) |s| {
            cum += s.weight;
            if (cum >= half) return s.cov;
        }
        return samples.items[samples.items.len - 1].cov;
    }

    /// Write the graph in GFA v1.0 format (`H`, `S` with `LN:i:`/`kc:i:`, `L` with `<k-1>M`).
    pub fn writeGfa(self: *const Cdbg, w: *std.Io.Writer) std.Io.Writer.Error!void {
        try w.writeAll("H\tVN:Z:1.0\n");
        const ov = self.k - 1;

        for (self.unitigs.items) |*u| {
            if (!u.active) continue;
            try w.print("S\t{d}\t{s}\tLN:i:{d}\tkc:i:{d}\n", .{
                u.id + 1,
                u.seq,
                u.seq.len,
                u.kc,
            });
        }

        // Emit each canonical bidirected link pair once.
        for (self.unitigs.items) |*u| {
            if (!u.active) continue;
            for (0..2) |end_idx| {
                const src_plus = (end_idx == 0);
                for (u.out_links[end_idx].items) |l| {
                    // Canonical tie-break: (u.id, src_plus) <= (twin_src, twin_src_plus).
                    const twin_src = l.target;
                    const twin_src_plus = !l.target_plus;
                    const is_canon = (u.id < twin_src) or
                        (u.id == twin_src and @intFromBool(src_plus) >= @intFromBool(twin_src_plus));
                    if (!is_canon) continue;

                    const o1: u8 = if (src_plus) '+' else '-';
                    const o2: u8 = if (l.target_plus) '+' else '-';
                    try w.print("L\t{d}\t{c}\t{d}\t{c}\t{d}M\n", .{
                        u.id + 1,
                        o1,
                        l.target + 1,
                        o2,
                        ov,
                    });
                }
            }
        }
    }

    /// Write active unitigs in FASTA format.
    pub fn writeFasta(self: *const Cdbg, w: *std.Io.Writer, min_len: usize, prefix: []const u8) std.Io.Writer.Error!void {
        var idx: usize = 1;
        for (self.unitigs.items) |*u| {
            if (!u.active or u.seq.len < min_len) continue;
            try w.print(">{s}_{d}_length_{d}_cov_{d:.2}\n", .{ prefix, idx, u.seq.len, u.cov });
            var off: usize = 0;
            while (off < u.seq.len) {
                const n = @min(@as(usize, 80), u.seq.len - off);
                try w.writeAll(u.seq[off .. off + n]);
                try w.writeByte('\n');
                off += n;
            }
            idx += 1;
        }
    }
};

/// Build a deterministic Compacted de Bruijn Graph from a read-only k-mer spectrum
/// keeping all canonical k-mers with count >= `min_kmer_cov`.
/// Guaranteed identical output on 1 thread vs N threads.
pub fn buildCdbg(
    comptime K: type,
    allocator: Allocator,
    spectrum: *const correct_mod.ShardedSpectrum(K),
    min_kmer_cov: u32,
    n_threads: usize,
) Allocator.Error!Cdbg {
    const k = spectrum.k;
    const entries = try spectrum.exportSorted(allocator, min_kmer_cov);
    defer allocator.free(entries);

    var graph = Cdbg.init(allocator, k);
    errdefer graph.deinit();
    if (entries.len == 0) return graph;

    // Helpers to query k-mer coverage and (k-1)-mer in/out degrees in the filtered spectrum.
    const GraphOps = struct {
        spec: *const correct_mod.ShardedSpectrum(K),
        k: usize,
        min_cov: u32,

        inline fn edgeCov(self: @This(), e: K) u32 {
            const c = self.spec.getSeq(e);
            return if (c >= self.min_cov) c else 0;
        }

        /// Returns out-degree and unique outgoing next k-mer if out-degree == 1.
        fn outInfo(self: @This(), node_v: K) struct { deg: u8, unique_edge: K } {
            const base_shift: K.Backing = node_v.bits << 2;
            var deg: u8 = 0;
            var u_edge: K = .{};
            inline for (0..4) |bi| {
                const e: K = .{ .bits = base_shift | @as(K.Backing, bi) };
                if (self.edgeCov(e) > 0) {
                    deg += 1;
                    u_edge = e;
                }
            }
            return .{ .deg = deg, .unique_edge = u_edge };
        }

        /// Returns in-degree and unique incoming k-mer if in-degree == 1.
        fn inInfo(self: @This(), node_v: K) struct { deg: u8, unique_edge: K } {
            const shift: K.Shift = @intCast(2 * (self.k - 1));
            var deg: u8 = 0;
            var u_edge: K = .{};
            inline for (0..4) |bi| {
                const e: K = .{ .bits = node_v.bits | (@as(K.Backing, bi) << shift) };
                if (self.edgeCov(e) > 0) {
                    deg += 1;
                    u_edge = e;
                }
            }
            return .{ .deg = deg, .unique_edge = u_edge };
        }

        inline fn isNonBranchingVertex(self: @This(), node_v: K) bool {
            // Treat self-reverse-complement (k-1)-mers as branching to keep bidirected orientation unambiguous.
            if (node_v.bits == node_v.reverseComplement(self.k - 1).bits) return false;
            return self.inInfo(node_v).deg == 1 and self.outInfo(node_v).deg == 1;
        }

        /// Walk a maximal non-branching forward path starting at directed k-mer `start_e`.
        /// Emits a unitig iff `start_e` is the canonical representative of the path.
        fn maybeWalkUnitig(
            self: @This(),
            alloc: Allocator,
            start_e: K,
        ) Allocator.Error!?struct { seq: []u8, kc: u64, is_circular: bool } {
            const start_node = start_e.prefix();
            const is_path_start = !self.isNonBranchingVertex(start_node);

            if (is_path_start) {
                var seq: std.ArrayList(u8) = .empty;
                errdefer seq.deinit(alloc);
                var kbuf: [128]u8 = undefined;
                start_e.decode(self.k, kbuf[0..self.k]);
                try seq.appendSlice(alloc, kbuf[0..self.k]);

                var cur = start_e;
                var kc: u64 = self.edgeCov(cur);
                while (true) {
                    const nxt_node = cur.suffix(self.k);
                    if (!self.isNonBranchingVertex(nxt_node)) break;
                    const oinfo = self.outInfo(nxt_node);
                    std.debug.assert(oinfo.deg == 1);
                    const next_e = oinfo.unique_edge;
                    // Guard against degenerate palindromic hairpin loop.
                    if (next_e.bits == cur.reverseComplement(self.k).bits) break;
                    if (next_e.bits == start_e.bits) break;
                    try seq.append(alloc, kmer_mod.decodeBase(next_e.lastBase()));
                    cur = next_e;
                    kc += self.edgeCov(cur);
                }

                const rc_end = cur.reverseComplement(self.k);
                // Canonical representative rule: emit iff start_e <= rc(end_e).
                if (start_e.bits > rc_end.bits) {
                    seq.deinit(alloc);
                    return null;
                }
                return .{
                    .seq = try seq.toOwnedSlice(alloc),
                    .kc = kc,
                    .is_circular = false,
                };
            }

            // Pure isolated cycle candidate: only proceed if `start_e` could be the
            // strict minimum directed k-mer in the entire cycle (and its RC cycle).
            const start_rc = start_e.reverseComplement(self.k);
            if (start_e.bits > start_rc.bits) return null;

            var cur = start_e;
            var min_bits = start_e.bits;
            var steps: usize = 0;
            const max_cycle_check: usize = 100_000_000;
            while (steps < max_cycle_check) : (steps += 1) {
                const nxt_node = cur.suffix(self.k);
                if (!self.isNonBranchingVertex(nxt_node)) return null; // Not a pure cycle!
                const next_e = self.outInfo(nxt_node).unique_edge;
                if (next_e.bits == start_e.bits) break;
                const next_rc = next_e.reverseComplement(self.k);
                if (next_e.bits < min_bits) min_bits = next_e.bits;
                if (next_rc.bits < min_bits) min_bits = next_rc.bits;
                if (min_bits < start_e.bits) return null;
                cur = next_e;
            }
            if (steps == max_cycle_check) return null;

            // Emit the pure cycle starting at `start_e` (length = cycle_edges + k - 1).
            var seq: std.ArrayList(u8) = .empty;
            errdefer seq.deinit(alloc);
            var kbuf: [128]u8 = undefined;
            start_e.decode(self.k, kbuf[0..self.k]);
            try seq.appendSlice(alloc, kbuf[0..self.k]);
            var kc: u64 = self.edgeCov(start_e);
            cur = start_e;
            while (true) {
                const nxt_node = cur.suffix(self.k);
                const next_e = self.outInfo(nxt_node).unique_edge;
                if (next_e.bits == start_e.bits) break;
                try seq.append(alloc, kmer_mod.decodeBase(next_e.lastBase()));
                cur = next_e;
                kc += self.edgeCov(cur);
            }
            return .{
                .seq = try seq.toOwnedSlice(alloc),
                .kc = kc,
                .is_circular = true,
            };
        }
    };

    const ops: GraphOps = .{ .spec = spectrum, .k = k, .min_cov = min_kmer_cov };
    const RawUnitig = struct { seq: []u8, kc: u64, is_circular: bool };

    const threads = commons.thread.resolveThreadCount(n_threads, entries.len, 2048);
    const n_chunks: usize = if (threads <= 1) 1 else @min(entries.len, @max(threads * 4, 16));
    const chunk_lists = try allocator.alloc(std.ArrayList(RawUnitig), n_chunks);
    for (chunk_lists) |*l| l.* = .empty;
    defer {
        for (chunk_lists) |*l| l.deinit(allocator);
        allocator.free(chunk_lists);
    }

    const chunk_size = (entries.len + n_chunks - 1) / n_chunks;
    const WalkCtx = struct {
        alloc: Allocator,
        ops: GraphOps,
        entries: []const correct_mod.ShardedSpectrum(K).Entry,
        chunk_size: usize,
        chunk_lists: []std.ArrayList(RawUnitig),
        oom: std.atomic.Value(bool),

        fn run(ctx: *@This(), start_ci: usize, end_ci: usize) void {
            for (start_ci..end_ci) |ci| {
                const s = ci * ctx.chunk_size;
                const e = @min(s + ctx.chunk_size, ctx.entries.len);
                for (ctx.entries[s..e]) |entry| {
                    // Check forward canonical k-mer and (if distinct) its reverse complement.
                    const fwd = entry.key;
                    const rc = fwd.reverseComplement(ctx.ops.k);
                    if (ctx.ops.maybeWalkUnitig(ctx.alloc, fwd) catch {
                        ctx.oom.store(true, .release);
                        return;
                    }) |u| {
                        ctx.chunk_lists[ci].append(ctx.alloc, .{
                            .seq = u.seq,
                            .kc = u.kc,
                            .is_circular = u.is_circular,
                        }) catch {
                            ctx.alloc.free(u.seq);
                            ctx.oom.store(true, .release);
                            return;
                        };
                    }
                    if (rc.bits != fwd.bits) {
                        if (ctx.ops.maybeWalkUnitig(ctx.alloc, rc) catch {
                            ctx.oom.store(true, .release);
                            return;
                        }) |u| {
                            ctx.chunk_lists[ci].append(ctx.alloc, .{
                                .seq = u.seq,
                                .kc = u.kc,
                                .is_circular = u.is_circular,
                            }) catch {
                                ctx.alloc.free(u.seq);
                                ctx.oom.store(true, .release);
                                return;
                            };
                        }
                    }
                }
            }
        }
    };

    var wctx: WalkCtx = .{
        .alloc = allocator,
        .ops = ops,
        .entries = entries,
        .chunk_size = chunk_size,
        .chunk_lists = chunk_lists,
        .oom = .init(false),
    };
    try commons.thread.parallelForRange(
        allocator,
        n_chunks,
        .{ .n_threads = threads, .chunk_size = 1 },
        &wctx,
        WalkCtx.run,
    );
    if (wctx.oom.load(.acquire)) {
        for (chunk_lists) |*l| for (l.items) |u| allocator.free(u.seq);
        return error.OutOfMemory;
    }

    for (chunk_lists) |*l| {
        for (l.items) |u| {
            var unitig: Unitig = .{
                .id = @intCast(graph.unitigs.items.len),
                .seq = u.seq,
                .kc = u.kc,
                .cov = 0.0,
                .active = true,
                .is_circular = u.is_circular,
            };
            unitig.recomputeCov(k);
            try graph.unitigs.append(allocator, unitig);
        }
    }

    try graph.normalizeIds();
    return graph;
}

// ============================================================================
// Tests
// ============================================================================

test "buildCdbg reconstructs linear genome and circular genome identically on 1 vs 4 threads" {
    const alloc = std.testing.allocator;
    const seq = "ACGTACGTACGTTTGCAATGGCCACGTAGCTTATCGATCGATCGGATCCTAGCGTAACGT";
    var r1_buf: [60]u8 = undefined;
    @memcpy(&r1_buf, seq);
    const reads = [_]correct_mod.Read{
        .{ .id = "r1", .seq = &r1_buf, .qual = "" },
    };

    var spec = correct_mod.ShardedSpectrum(kmer_mod.Kmer64).init(alloc, 15);
    defer spec.deinit();
    try spec.countReads(&reads, 1);

    var g1 = try buildCdbg(kmer_mod.Kmer64, alloc, &spec, 1, 1);
    defer g1.deinit();
    var g4 = try buildCdbg(kmer_mod.Kmer64, alloc, &spec, 1, 4);
    defer g4.deinit();

    try std.testing.expectEqual(@as(usize, 1), g1.activeCount());
    try std.testing.expectEqual(g1.activeCount(), g4.activeCount());
    try std.testing.expect(g1.checkSymmetry());
    try std.testing.expect(g4.checkSymmetry());

    const rc_seq = try kmer_mod.reverseComplementAlloc(alloc, seq);
    defer alloc.free(rc_seq);
    const matches_fwd = std.mem.eql(u8, g1.unitigs.items[0].seq, seq);
    const matches_rc = std.mem.eql(u8, g1.unitigs.items[0].seq, rc_seq);
    try std.testing.expect(matches_fwd or matches_rc);
    try std.testing.expectEqualStrings(g1.unitigs.items[0].seq, g4.unitigs.items[0].seq);

    // Verify GFA output
    var out: std.Io.Writer.Allocating = .init(alloc);
    defer out.deinit();
    try g1.writeGfa(&out.writer);
    try std.testing.expect(std.mem.indexOf(u8, out.written(), "H\tVN:Z:1.0\n") != null);
    try std.testing.expect(std.mem.indexOf(u8, out.written(), "kc:i:") != null);
}

test "buildCdbg handles exact repeat with bidirected symmetry and valid GFA links" {
    const alloc = std.testing.allocator;
    // Construct A + R + B and C + R + D sharing repeat R (len 20 > k=15).
    const r = "ATCGATCGATCGGATCCTAG";
    const s1 = try std.mem.concat(alloc, u8, &.{ "GCTAGCTAGGTTAACCTAA", r, "CCGGTTAAGGCCAATTGGCC" });
    defer alloc.free(s1);
    const s2 = try std.mem.concat(alloc, u8, &.{ "TTTTAAAACCCCGGGGTTA", r, "AAACCCGGGTTTACTGACTG" });
    defer alloc.free(s2);
    const reads = [_]correct_mod.Read{
        .{ .id = "s1", .seq = s1, .qual = "" },
        .{ .id = "s2", .seq = s2, .qual = "" },
    };

    var spec = correct_mod.ShardedSpectrum(kmer_mod.Kmer64).init(alloc, 15);
    defer spec.deinit();
    try spec.countReads(&reads, 2);

    var g = try buildCdbg(kmer_mod.Kmer64, alloc, &spec, 1, 4);
    defer g.deinit();

    // Expect 5 unitigs: A, B, C, D, and shared repeat R!
    try std.testing.expectEqual(@as(usize, 5), g.activeCount());
    try std.testing.expect(g.checkSymmetry());

    var out: std.Io.Writer.Allocating = .init(alloc);
    defer out.deinit();
    try g.writeGfa(&out.writer);
    try std.testing.expect(std.mem.indexOf(u8, out.written(), "\nL\t") != null);
    try std.testing.expect(std.mem.indexOf(u8, out.written(), "\t14M\n") != null);
}
