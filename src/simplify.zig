//! Bidirected compacted de Bruijn graph simplification:
//!   - Iterative non-branching unitig compaction
//!   - Tip clipping (dead-end low-coverage/short branches)
//!   - Bulge/bubble collapsing (parallel paths sharing start/end)
//!   - Low-coverage chimeric bridge removal
//!   - Low-coverage isolated noise fragment removal
//!
//! All mutations preserve exact bidirected link symmetry via `Cdbg.addLinkPair`,
//! `Cdbg.removeLinkPair`, and `Cdbg.removeUnitig`.

const std = @import("std");
const Allocator = std.mem.Allocator;
const kmer_mod = @import("kmer.zig");
const dbg_mod = @import("dbg.zig");

pub const Cdbg = dbg_mod.Cdbg;
pub const Link = dbg_mod.Link;

pub const SimplifyOptions = struct {
    max_rounds: usize = 16,
    max_tip_len: usize = 0, // 0 = auto: max(2 * k + 10, 120)
    max_tip_cov: f64 = 0.0, // 0 = auto: max(3.0, 0.30 * median_cov)
    max_bubble_len: usize = 0, // 0 = auto: max(3 * k + 20, 250)
    max_bubble_len_diff: usize = 0, // 0 = auto: max(15, k / 2)
    min_bubble_identity: f64 = 0.85,
    chimeric_cov: f64 = 0.0, // 0 = auto: max(2.0, 0.15 * median_cov)
    min_isolated_len: usize = 0, // 0 = auto: 2 * k + 20
    min_isolated_cov: f64 = 0.0, // 0 = auto: max(2.5, 0.20 * median_cov)
};

pub const SimplifyStats = struct {
    unitigs_before: usize = 0,
    unitigs_after: usize = 0,
    median_cov: f64 = 0.0,
    tips_clipped: usize = 0,
    bubbles_collapsed: usize = 0,
    chimeric_removed: usize = 0,
    isolated_removed: usize = 0,
    merges: usize = 0,
    rounds: usize = 0,
};

fn orientedSeq(alloc: Allocator, seq: []const u8, plus: bool) Allocator.Error![]u8 {
    if (plus) return alloc.dupe(u8, seq);
    return kmer_mod.reverseComplementAlloc(alloc, seq);
}

/// Fast similarity check between two DNA sequences (exact Hamming if equal length,
/// else banded Levenshtein similarity).
fn sequenceIdentity(alloc: Allocator, a: []const u8, b: []const u8) Allocator.Error!f64 {
    const max_len = @max(a.len, b.len);
    if (max_len == 0) return 1.0;
    if (a.len == b.len) {
        var matches: usize = 0;
        for (a, b) |ca, cb| if (ca == cb) {
            matches += 1;
        };
        return @as(f64, @floatFromInt(matches)) / @as(f64, @floatFromInt(max_len));
    }
    const diff = if (a.len > b.len) a.len - b.len else b.len - a.len;
    const band = diff + 8;
    if (a.len > 1024 or b.len > 1024) {
        // Fallback prefix/suffix check for very long sequences.
        const min_len = @min(a.len, b.len);
        var matches: usize = 0;
        for (0..min_len) |i| if (a[i] == b[i]) {
            matches += 1;
        };
        return @as(f64, @floatFromInt(matches)) / @as(f64, @floatFromInt(max_len));
    }

    const m = a.len;
    const n = b.len;
    const inf: usize = m + n + 1;
    var prev = try alloc.alloc(usize, n + 1);
    defer alloc.free(prev);
    var curr = try alloc.alloc(usize, n + 1);
    defer alloc.free(curr);

    for (0..n + 1) |j| prev[j] = j;
    for (1..m + 1) |i| {
        @memset(curr, inf);
        const j_lo = if (i > band) i - band else 0;
        const j_hi = @min(n, i + band);
        if (j_lo == 0) curr[0] = i;
        var j = if (j_lo == 0) @as(usize, 1) else j_lo;
        while (j <= j_hi) : (j += 1) {
            const cost: usize = if (a[i - 1] == b[j - 1]) 0 else 1;
            const sub = prev[j - 1] + cost;
            const del = prev[j] + 1;
            const ins = curr[j - 1] + 1;
            curr[j] = @min(sub, @min(del, ins));
        }
        const tmp = prev;
        prev = curr;
        curr = tmp;
    }
    const dist = prev[n];
    if (dist >= max_len) return 0.0;
    return @as(f64, @floatFromInt(max_len - dist)) / @as(f64, @floatFromInt(max_len));
}

/// Iteratively merge all maximal non-branching adjacent unitig pairs.
pub fn compact(graph: *Cdbg) Allocator.Error!usize {
    const alloc = graph.allocator;
    const ov = graph.k - 1;
    var total_merges: usize = 0;

    var changed = true;
    while (changed) {
        changed = false;
        var uid: u32 = 0;
        while (uid < graph.unitigs.items.len) : (uid += 1) {
            if (!graph.unitigs.items[uid].active) continue;
            for (0..2) |end_idx| {
                if (!graph.unitigs.items[uid].active) continue;
                const u_plus = (end_idx == 0);
                if (graph.unitigs.items[uid].out_links[end_idx].items.len != 1) continue;
                const link = graph.unitigs.items[uid].out_links[end_idx].items[0];
                const vid = link.target;
                const v_plus = link.target_plus;
                if (vid == uid or !graph.unitigs.items[vid].active) continue;

                // Check v's entering side has degree 1 (only back to u).
                const v_enter_idx: usize = if (v_plus) 1 else 0;
                if (graph.unitigs.items[vid].out_links[v_enter_idx].items.len != 1) continue;
                const back = graph.unitigs.items[vid].out_links[v_enter_idx].items[0];
                if (back.target != uid or back.target_plus != !u_plus) continue;

                // Merge (u, u_plus) ++ (v, v_plus)[ov..] into unitig `uid` (always stored as `+`).
                const su = try orientedSeq(alloc, graph.unitigs.items[uid].seq, u_plus);
                defer alloc.free(su);
                const sv = try orientedSeq(alloc, graph.unitigs.items[vid].seq, v_plus);
                defer alloc.free(sv);

                // Verify exact (k-1)-mer overlap before merging.
                if (su.len < ov or sv.len < ov) continue;
                if (!std.mem.eql(u8, su[su.len - ov ..], sv[0..ov])) continue;

                // Collect entering links on u (`!u_plus` side) and exiting links on v (`v_plus` side).
                const u_enter_idx: usize = if (u_plus) 1 else 0;
                const v_exit_idx: usize = if (v_plus) 0 else 1;

                var enter_links: std.ArrayList(Link) = .empty;
                defer enter_links.deinit(alloc);
                var exit_links: std.ArrayList(Link) = .empty;
                defer exit_links.deinit(alloc);
                var forms_cycle = false;

                for (graph.unitigs.items[uid].out_links[u_enter_idx].items) |l| {
                    if (l.target == vid and l.target_plus == !v_plus) {
                        forms_cycle = true;
                    } else {
                        try enter_links.append(alloc, l);
                    }
                }
                for (graph.unitigs.items[vid].out_links[v_exit_idx].items) |l| {
                    if (l.target == uid and l.target_plus == u_plus) {
                        forms_cycle = true;
                    } else {
                        try exit_links.append(alloc, l);
                    }
                }

                // Allocate new merged sequence.
                const new_seq = try alloc.alloc(u8, su.len + sv.len - ov);
                @memcpy(new_seq[0..su.len], su);
                @memcpy(new_seq[su.len..], sv[ov..]);

                // Disconnect old u and v cleanly (preserves symmetry everywhere else).
                graph.removeUnitig(uid);
                graph.removeUnitig(vid);

                // Replace uid with merged unitig.
                alloc.free(graph.unitigs.items[uid].seq);
                graph.unitigs.items[uid].seq = new_seq;
                graph.unitigs.items[uid].kc += graph.unitigs.items[vid].kc;
                graph.unitigs.items[uid].recomputeCov(graph.k);
                graph.unitigs.items[uid].active = true;
                if (forms_cycle) graph.unitigs.items[uid].is_circular = true;

                // Reattach entering links onto new uid's `-` end (twins of `src -> uid+`).
                for (enter_links.items) |l| {
                    // `l` was leaving `u` at `!u_plus` going to `(l.target, l.target_plus)`,
                    // so its twin enters new `uid+` from `(l.target, !l.target_plus)`.
                    try graph.addLinkPair(uid, false, l.target, l.target_plus);
                }
                // Reattach exiting links onto new uid's `+` end.
                for (exit_links.items) |l| {
                    try graph.addLinkPair(uid, true, l.target, l.target_plus);
                }
                if (forms_cycle) {
                    try graph.addLinkPair(uid, true, uid, true);
                }

                total_merges += 1;
                changed = true;
            }
        }
    }
    return total_merges;
}

/// Remove dead-end tip unitigs attached to a branching vertex.
pub fn clipTips(graph: *Cdbg, max_len: usize, max_cov: f64) Allocator.Error!usize {
    const alloc = graph.allocator;
    const Cand = struct { uid: u32, cov: f64, len: usize };
    var cands: std.ArrayList(Cand) = .empty;
    defer cands.deinit(alloc);

    for (graph.unitigs.items) |*u| {
        if (!u.active) continue;
        if (u.seq.len > max_len) continue;
        const d0 = u.out_links[0].items.len;
        const d1 = u.out_links[1].items.len;
        if ((d0 == 0 and d1 >= 1) or (d1 == 0 and d0 >= 1)) {
            try cands.append(alloc, .{ .uid = u.id, .cov = u.cov, .len = u.seq.len });
        }
    }

    // Deterministic removal order: lowest coverage first, then shortest length, then id.
    std.mem.sort(Cand, cands.items, {}, struct {
        fn lt(_: void, a: Cand, b: Cand) bool {
            if (a.cov != b.cov) return a.cov < b.cov;
            if (a.len != b.len) return a.len < b.len;
            return a.uid < b.uid;
        }
    }.lt);

    var removed: usize = 0;
    for (cands.items) |c| {
        const u = &graph.unitigs.items[c.uid];
        if (!u.active) continue;
        const d0 = u.out_links[0].items.len;
        const d1 = u.out_links[1].items.len;
        // Must still be a dead-end tip attached to a branch.
        if (!((d0 == 0 and d1 >= 1) or (d1 == 0 and d0 >= 1))) continue;

        const attach_idx: usize = if (d0 >= 1) 0 else 1;
        const attach_plus = (attach_idx == 0);
        // Find max coverage among sibling branches leaving the attachment vertex.
        var max_sibling_cov: f64 = 0.0;
        var has_branch_sibling = false;
        for (u.out_links[attach_idx].items) |p| {
            const p_enter_idx: usize = if (p.target_plus) 1 else 0;
            for (graph.unitigs.items[p.target].out_links[p_enter_idx].items) |sib| {
                if (sib.target == c.uid and sib.target_plus == !attach_plus) continue;
                has_branch_sibling = true;
                const sc = graph.unitigs.items[sib.target].cov;
                if (sc > max_sibling_cov) max_sibling_cov = sc;
            }
        }

        // Only clip if it genuinely has a sibling branch at the junction.
        if (!has_branch_sibling) continue;

        const is_short_tip = u.seq.len <= graph.k * 2 + 2;
        const allow_clip = (u.cov <= max_cov) or
            (is_short_tip and max_sibling_cov >= u.cov * 3.0) or
            (max_sibling_cov >= u.cov * 5.0);
        if (!allow_clip) continue;

        graph.removeUnitig(c.uid);
        removed += 1;
    }
    return removed;
}

/// Collapse simple parallel bubbles (2 unitigs sharing exact oriented start and end).
pub fn collapseBubbles(
    graph: *Cdbg,
    max_len: usize,
    max_len_diff: usize,
    min_identity: f64,
) Allocator.Error!usize {
    const alloc = graph.allocator;
    var collapsed: usize = 0;

    for (0..graph.unitigs.items.len) |su_idx| {
        const su: u32 = @intCast(su_idx);
        if (!graph.unitigs.items[su].active) continue;
        for (0..2) |s_end| {
            if (!graph.unitigs.items[su].active) continue;
            const s_plus = (s_end == 0);
            const outs = graph.unitigs.items[su].out_links[s_end].items;
            if (outs.len < 2) continue;

            // Snapshot outgoing candidate links so removals don't invalidate iteration.
            const snap = try alloc.dupe(Link, outs);
            defer alloc.free(snap);

            for (0..snap.len) |i| {
                const a = snap[i];
                if (!graph.unitigs.items[a.target].active) continue;
                if (a.target == su) continue;
                const ua = &graph.unitigs.items[a.target];
                if (ua.seq.len > max_len) continue;
                const a_in_idx: usize = if (a.target_plus) 1 else 0;
                const a_out_idx: usize = if (a.target_plus) 0 else 1;
                if (ua.out_links[a_in_idx].items.len != 1 or ua.out_links[a_out_idx].items.len != 1) continue;
                const a_end = ua.out_links[a_out_idx].items[0];
                if (a_end.target == a.target or !graph.unitigs.items[a_end.target].active) continue;

                for (i + 1..snap.len) |j| {
                    const b = snap[j];
                    if (b.target == a.target or b.target == su) continue;
                    if (!graph.unitigs.items[b.target].active) continue;
                    if (!graph.unitigs.items[a.target].active) break;

                    const ub = &graph.unitigs.items[b.target];
                    if (ub.seq.len > max_len) continue;
                    const b_in_idx: usize = if (b.target_plus) 1 else 0;
                    const b_out_idx: usize = if (b.target_plus) 0 else 1;
                    if (ub.out_links[b_in_idx].items.len != 1 or ub.out_links[b_out_idx].items.len != 1) continue;
                    const b_end = ub.out_links[b_out_idx].items[0];
                    if (!a_end.eql(b_end)) continue;

                    // Verify both actually come from (su, s_plus).
                    const aback = ua.out_links[a_in_idx].items[0];
                    const bback = ub.out_links[b_in_idx].items[0];
                    if (aback.target != su or aback.target_plus != !s_plus) continue;
                    if (bback.target != su or bback.target_plus != !s_plus) continue;

                    const ldiff = if (ua.seq.len > ub.seq.len) ua.seq.len - ub.seq.len else ub.seq.len - ua.seq.len;
                    if (ldiff > max_len_diff) continue;

                    const sa = try orientedSeq(alloc, ua.seq, a.target_plus);
                    defer alloc.free(sa);
                    const sb = try orientedSeq(alloc, ub.seq, b.target_plus);
                    defer alloc.free(sb);
                    const ident = try sequenceIdentity(alloc, sa, sb);
                    if (ident < min_identity) continue;

                    // Pick winner deterministically: higher coverage, then longer, then smaller seq.
                    const a_wins = if (ua.cov != ub.cov)
                        ua.cov > ub.cov
                    else if (ua.seq.len != ub.seq.len)
                        ua.seq.len > ub.seq.len
                    else
                        std.mem.order(u8, sa, sb) == .lt;

                    const winner_id = if (a_wins) a.target else b.target;
                    const loser_id = if (a_wins) b.target else a.target;
                    graph.unitigs.items[winner_id].kc += graph.unitigs.items[loser_id].kc;
                    graph.unitigs.items[winner_id].recomputeCov(graph.k);
                    graph.removeUnitig(loser_id);
                    collapsed += 1;
                }
            }
        }
    }
    return collapsed;
}

/// Remove low-coverage internal chimeric edges bridging much higher-coverage branches.
pub fn removeLowCovChimeric(graph: *Cdbg, max_chimeric_cov: f64) Allocator.Error!usize {
    const alloc = graph.allocator;
    const Cand = struct { uid: u32, cov: f64, len: usize };
    var cands: std.ArrayList(Cand) = .empty;
    defer cands.deinit(alloc);

    for (graph.unitigs.items) |*u| {
        if (!u.active) continue;
        if (u.cov > max_chimeric_cov) continue;
        if (u.out_links[0].items.len >= 1 and u.out_links[1].items.len >= 1) {
            try cands.append(alloc, .{ .uid = u.id, .cov = u.cov, .len = u.seq.len });
        }
    }

    std.mem.sort(Cand, cands.items, {}, struct {
        fn lt(_: void, a: Cand, b: Cand) bool {
            if (a.cov != b.cov) return a.cov < b.cov;
            if (a.len != b.len) return a.len < b.len;
            return a.uid < b.uid;
        }
    }.lt);

    var removed: usize = 0;
    for (cands.items) |c| {
        const u = &graph.unitigs.items[c.uid];
        if (!u.active) continue;
        if (u.out_links[0].items.len == 0 or u.out_links[1].items.len == 0) continue;

        // Require both ends to connect to solid (>= 3.5x cov) branches that remain connected.
        var strong_ends: u8 = 0;
        inline for (0..2) |end_idx| {
            var has_strong = false;
            for (u.out_links[end_idx].items) |nb| {
                if (nb.target == c.uid) continue;
                const nb_cov = graph.unitigs.items[nb.target].cov;
                const nb_enter: usize = if (nb.target_plus) 1 else 0;
                const nb_deg = graph.unitigs.items[nb.target].out_links[nb_enter].items.len;
                if (nb_cov >= u.cov * 3.5 and nb_deg >= 2) {
                    has_strong = true;
                    break;
                }
            }
            if (has_strong) strong_ends += 1;
        }
        if (strong_ends == 2) {
            graph.removeUnitig(c.uid);
            removed += 1;
        }
    }
    return removed;
}

/// Remove very short, low-coverage isolated noise unitigs.
pub fn removeLowCovIsolated(graph: *Cdbg, max_len: usize, max_cov: f64) usize {
    var removed: usize = 0;
    for (graph.unitigs.items) |*u| {
        if (!u.active) continue;
        if (u.out_links[0].items.len == 0 and u.out_links[1].items.len == 0) {
            if (u.seq.len <= max_len and u.cov < max_cov) {
                u.active = false;
                removed += 1;
            }
        }
    }
    return removed;
}

/// Run iterative graph simplification until fixed point (or `max_rounds`).
pub fn simplifyGraph(graph: *Cdbg, opts: SimplifyOptions) Allocator.Error!SimplifyStats {
    const alloc = graph.allocator;
    const k = graph.k;
    const med_cov = try graph.weightedMedianCoverage(alloc);
    const tip_len = if (opts.max_tip_len > 0) opts.max_tip_len else @max(2 * k + 10, 120);
    const tip_cov = if (opts.max_tip_cov > 0.0) opts.max_tip_cov else @max(3.0, 0.30 * med_cov);
    const bubble_len = if (opts.max_bubble_len > 0) opts.max_bubble_len else @max(3 * k + 20, 250);
    const bubble_diff = if (opts.max_bubble_len_diff > 0) opts.max_bubble_len_diff else @max(@as(usize, 15), k / 2);
    const chim_cov = if (opts.chimeric_cov > 0.0) opts.chimeric_cov else @max(2.0, 0.15 * med_cov);
    const iso_len = if (opts.min_isolated_len > 0) opts.min_isolated_len else 2 * k + 20;
    const iso_cov = if (opts.min_isolated_cov > 0.0) opts.min_isolated_cov else @max(2.5, 0.20 * med_cov);

    var st: SimplifyStats = .{
        .unitigs_before = graph.activeCount(),
        .median_cov = med_cov,
    };

    for (0..opts.max_rounds) |r| {
        st.rounds = r + 1;
        const m0 = try compact(graph);
        const tips = try clipTips(graph, tip_len, tip_cov);
        const m1 = try compact(graph);
        const bubbles = try collapseBubbles(graph, bubble_len, bubble_diff, opts.min_bubble_identity);
        const m2 = try compact(graph);
        const chim = try removeLowCovChimeric(graph, chim_cov);
        const m3 = try compact(graph);

        st.tips_clipped += tips;
        st.bubbles_collapsed += bubbles;
        st.chimeric_removed += chim;
        st.merges += m0 + m1 + m2 + m3;

        if (tips == 0 and bubbles == 0 and chim == 0 and (m0 + m1 + m2 + m3) == 0) break;
    }

    st.isolated_removed = removeLowCovIsolated(graph, iso_len, iso_cov);
    try graph.normalizeIds();
    st.unitigs_after = graph.activeCount();
    return st;
}

// ============================================================================
// Tests
// ============================================================================

test "simplifyGraph clips short low-cov tip and collapses SNP bubble preserving symmetry" {
    const alloc = std.testing.allocator;
    const k = 15;
    var g = Cdbg.init(alloc, k);
    defer g.deinit();

    // Build a genome with a 1-bp SNP bubble in the middle and a short low-cov tip.
    const prefix = "GCTAGCTAGGTTAACCTAAAGCTAG"; // 25 bp
    const mid_a = prefix[prefix.len - (k - 1) ..];
    const suf_head = "CCGGTTAAGGCCAATTGGCCAA"; // 22 bp

    // Bubble arms sharing (k-1) prefix and suffix.
    const arm_hi = try std.mem.concat(alloc, u8, &.{ mid_a, "A", suf_head[0 .. k - 1] });
    defer alloc.free(arm_hi);
    const arm_lo = try std.mem.concat(alloc, u8, &.{ mid_a, "C", suf_head[0 .. k - 1] });
    defer alloc.free(arm_lo);

    // Dead-end low-cov tip branching off prefix's suffix.
    const tip = try std.mem.concat(alloc, u8, &.{ mid_a, "TTTTGGCC" });
    defer alloc.free(tip);

    const addU = struct {
        fn add(graph: *Cdbg, a: Allocator, s: []const u8, cov: f64) !void {
            const seq = try a.dupe(u8, s);
            const nk = seq.len - graph.k + 1;
            try graph.unitigs.append(a, .{
                .id = @intCast(graph.unitigs.items.len),
                .seq = seq,
                .kc = @intFromFloat(@round(cov * @as(f64, @floatFromInt(nk)))),
                .cov = cov,
                .active = true,
            });
        }
    }.add;

    try addU(&g, alloc, prefix, 40.0);
    try addU(&g, alloc, arm_hi, 35.0);
    try addU(&g, alloc, arm_lo, 5.0);
    try addU(&g, alloc, suf_head, 40.0);
    try addU(&g, alloc, tip, 2.0);
    try g.rebuildLinks();
    try std.testing.expect(g.checkSymmetry());

    const st = try simplifyGraph(&g, .{});
    try std.testing.expect(g.checkSymmetry());
    try std.testing.expectEqual(@as(usize, 1), st.tips_clipped);
    try std.testing.expectEqual(@as(usize, 1), st.bubbles_collapsed);
    try std.testing.expectEqual(@as(usize, 1), g.activeCount());

    // Merged contig must equal prefix + "A" + suf_head.
    const expected = try std.mem.concat(alloc, u8, &.{ prefix, "A", suf_head });
    defer alloc.free(expected);
    const rc_exp = try kmer_mod.reverseComplementAlloc(alloc, expected);
    defer alloc.free(rc_exp);
    const got = g.unitigs.items[0].seq;
    try std.testing.expect(std.mem.eql(u8, got, expected) or std.mem.eql(u8, got, rc_exp));
}
