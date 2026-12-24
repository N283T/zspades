//! Assembly quality metrics (N50, L50, N90, L90, GC%, total bp, contig counts)
//! and JSON stats emission.

const std = @import("std");
const Allocator = std.mem.Allocator;

pub const AssemblyStats = struct {
    contig_count: usize = 0,
    total_bp: usize = 0,
    n_bases: usize = 0,
    gc_bases: usize = 0,
    acgt_bases: usize = 0,
    gc_percent: f64 = 0.0,
    max_contig: usize = 0,
    min_contig: usize = 0,
    mean_contig: f64 = 0.0,
    n50: usize = 0,
    l50: usize = 0,
    n90: usize = 0,
    l90: usize = 0,
};

pub const RunMetadata = struct {
    k_list: []const usize = &.{},
    threads: usize = 1,
    error_correction_enabled: bool = true,
    error_threshold: u32 = 0,
    reads_processed: usize = 0,
    bases_processed: usize = 0,
    errors_corrected: usize = 0,
    insert_median: f64 = 0.0,
    insert_mad: f64 = 0.0,
    insert_n_pairs: usize = 0,
    repeats_resolved: usize = 0,
    scaffold_links_used: usize = 0,
    unitigs_raw: usize = 0,
    unitigs_simplified: usize = 0,
    tips_clipped: usize = 0,
    bubbles_collapsed: usize = 0,
    chimeric_removed: usize = 0,
};

pub fn computeStats(allocator: Allocator, seqs: []const []const u8) Allocator.Error!AssemblyStats {
    var st: AssemblyStats = .{};
    if (seqs.len == 0) return st;

    const lens = try allocator.alloc(usize, seqs.len);
    defer allocator.free(lens);

    var min_len: usize = std.math.maxInt(usize);
    var max_len: usize = 0;
    var total_bp: usize = 0;
    var n_bases: usize = 0;
    var gc_bases: usize = 0;
    var acgt_bases: usize = 0;

    for (seqs, 0..) |s, i| {
        lens[i] = s.len;
        total_bp += s.len;
        if (s.len < min_len) min_len = s.len;
        if (s.len > max_len) max_len = s.len;
        for (s) |c| {
            switch (c) {
                'G', 'g', 'C', 'c' => {
                    gc_bases += 1;
                    acgt_bases += 1;
                },
                'A', 'a', 'T', 't', 'U', 'u' => {
                    acgt_bases += 1;
                },
                'N', 'n' => {
                    n_bases += 1;
                },
                else => {},
            }
        }
    }

    // Sort descending for N50/L50/N90/L90.
    std.mem.sort(usize, lens, {}, struct {
        fn gt(_: void, a: usize, b: usize) bool {
            return a > b;
        }
    }.gt);

    var cum: usize = 0;
    var n50: usize = 0;
    var l50: usize = 0;
    var n90: usize = 0;
    var l90: usize = 0;
    const half_target = (total_bp + 1) / 2;
    const ninety_target = (total_bp * 9 + 9) / 10;

    for (lens, 0..) |l, i| {
        cum += l;
        if (l50 == 0 and cum >= half_target) {
            n50 = l;
            l50 = i + 1;
        }
        if (l90 == 0 and cum >= ninety_target) {
            n90 = l;
            l90 = i + 1;
        }
    }

    st.contig_count = seqs.len;
    st.total_bp = total_bp;
    st.n_bases = n_bases;
    st.gc_bases = gc_bases;
    st.acgt_bases = acgt_bases;
    st.gc_percent = if (acgt_bases > 0)
        100.0 * @as(f64, @floatFromInt(gc_bases)) / @as(f64, @floatFromInt(acgt_bases))
    else
        0.0;
    st.max_contig = max_len;
    st.min_contig = min_len;
    st.mean_contig = @as(f64, @floatFromInt(total_bp)) / @as(f64, @floatFromInt(seqs.len));
    st.n50 = n50;
    st.l50 = l50;
    st.n90 = n90;
    st.l90 = l90;
    return st;
}

pub fn writeStatsJson(
    w: *std.Io.Writer,
    contigs: AssemblyStats,
    scaffolds: ?AssemblyStats,
    meta: ?RunMetadata,
) std.Io.Writer.Error!void {
    try w.writeAll("{\n");
    try writeStatsObject(w, "contigs", contigs, true);
    if (scaffolds) |sc| {
        try w.writeAll(",\n");
        try writeStatsObject(w, "scaffolds", sc, true);
    }
    // Top-level convenience fields mirror primary stats (scaffolds if present, else contigs).
    const primary = scaffolds orelse contigs;
    try w.print(
        ",\n  \"contig_count\": {d},\n  \"total_bp\": {d},\n  \"n_bases\": {d},\n  \"gc_percent\": {d:.4},\n  \"max_contig\": {d},\n  \"min_contig\": {d},\n  \"mean_contig\": {d:.2},\n  \"n50\": {d},\n  \"l50\": {d},\n  \"n90\": {d},\n  \"l90\": {d}",
        .{
            primary.contig_count,
            primary.total_bp,
            primary.n_bases,
            primary.gc_percent,
            primary.max_contig,
            primary.min_contig,
            primary.mean_contig,
            primary.n50,
            primary.l50,
            primary.n90,
            primary.l90,
        },
    );
    if (meta) |m| {
        try w.writeAll(",\n  \"k_list\": [");
        for (m.k_list, 0..) |kv, i| {
            if (i > 0) try w.writeAll(", ");
            try w.print("{d}", .{kv});
        }
        try w.print(
            "],\n  \"threads\": {d},\n  \"error_correction\": {s},\n  \"error_threshold\": {d},\n  \"reads_processed\": {d},\n  \"bases_processed\": {d},\n  \"errors_corrected\": {d},\n  \"insert_median\": {d:.2},\n  \"insert_mad\": {d:.2},\n  \"insert_n_pairs\": {d},\n  \"repeats_resolved\": {d},\n  \"scaffold_links_used\": {d},\n  \"unitigs_raw\": {d},\n  \"unitigs_simplified\": {d},\n  \"tips_clipped\": {d},\n  \"bubbles_collapsed\": {d},\n  \"chimeric_removed\": {d}",
            .{
                m.threads,
                if (m.error_correction_enabled) "true" else "false",
                m.error_threshold,
                m.reads_processed,
                m.bases_processed,
                m.errors_corrected,
                m.insert_median,
                m.insert_mad,
                m.insert_n_pairs,
                m.repeats_resolved,
                m.scaffold_links_used,
                m.unitigs_raw,
                m.unitigs_simplified,
                m.tips_clipped,
                m.bubbles_collapsed,
                m.chimeric_removed,
            },
        );
    }
    try w.writeAll("\n}\n");
}

fn writeStatsObject(w: *std.Io.Writer, name: []const u8, st: AssemblyStats, indent: bool) std.Io.Writer.Error!void {
    const pad = if (indent) "  " else "";
    try w.print(
        "{s}\"{s}\": {{\"contig_count\": {d}, \"total_bp\": {d}, \"n_bases\": {d}, \"gc_percent\": {d:.4}, \"max_contig\": {d}, \"min_contig\": {d}, \"n50\": {d}, \"l50\": {d}, \"n90\": {d}, \"l90\": {d}}}",
        .{
            pad,
            name,
            st.contig_count,
            st.total_bp,
            st.n_bases,
            st.gc_percent,
            st.max_contig,
            st.min_contig,
            st.n50,
            st.l50,
            st.n90,
            st.l90,
        },
    );
}

pub fn writeStatsText(w: *std.Io.Writer, st: AssemblyStats) std.Io.Writer.Error!void {
    try w.print(
        \\Contigs:     {d}
        \\Total bp:    {d}
        \\N bases:     {d}
        \\GC%:         {d:.2}%
        \\Max contig:  {d}
        \\Min contig:  {d}
        \\Mean contig: {d:.1}
        \\N50 / L50:   {d} / {d}
        \\N90 / L90:   {d} / {d}
        \\
    ,
        .{
            st.contig_count,
            st.total_bp,
            st.n_bases,
            st.gc_percent,
            st.max_contig,
            st.min_contig,
            st.mean_contig,
            st.n50,
            st.l50,
            st.n90,
            st.l90,
        },
    );
}

test "computeStats N50/L50/N90/L90/GC%" {
    const alloc = std.testing.allocator;
    const seqs = [_][]const u8{
        "GGCC", // 4 bp (100% GC)
        "ATATAT", // 6 bp (0% GC)
        "ACGTACGTAC", // 10 bp (50% GC)
    };
    const st = try computeStats(alloc, &seqs);
    try std.testing.expectEqual(@as(usize, 3), st.contig_count);
    try std.testing.expectEqual(@as(usize, 20), st.total_bp);
    try std.testing.expectEqual(@as(usize, 10), st.max_contig);
    try std.testing.expectEqual(@as(usize, 4), st.min_contig);
    try std.testing.expectEqual(@as(usize, 10), st.n50);
    try std.testing.expectEqual(@as(usize, 1), st.l50);
    try std.testing.expectEqual(@as(usize, 4), st.n90);
    try std.testing.expectEqual(@as(usize, 3), st.l90);
    try std.testing.expectApproxEqAbs(@as(f64, 45.0), st.gc_percent, 1e-6);
}
