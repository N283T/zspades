//! Multi-threaded deterministic k-mer spectrum counter, auto error-valley
//! threshold detector, and quality-aware single-base spectral error correction.

const std = @import("std");
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const kmer_mod = @import("kmer.zig");

pub const num_shards: usize = 64;

pub const Read = struct {
    id: []const u8,
    seq: []u8,
    qual: []const u8,
};

pub const SpectrumStats = struct {
    k: usize,
    total_kmers: u64,
    unique_kmers: u64,
    singleton_kmers: u64,
    error_valley: u32,
    solid_threshold: u32,
    genomic_peak: u32,
    histogram: [256]u64,
};

pub const CorrectionResult = struct {
    stats: SpectrumStats,
    reads_processed: usize,
    bases_processed: usize,
    reads_corrected: usize,
    errors_corrected: usize,
};

/// Sharded canonical k-mer counter with deterministic thread-count-independent counts.
pub fn ShardedSpectrum(comptime K: type) type {
    return struct {
        const Self = @This();
        pub const Map = kmer_mod.KmerMap(K, u32);
        pub const Entry = struct {
            key: K,
            count: u32,
        };

        allocator: Allocator,
        k: usize,
        shards: [num_shards]Map,

        pub fn init(allocator: Allocator, k: usize) Self {
            var shards: [num_shards]Map = undefined;
            for (&shards) |*s| s.* = Map.init(allocator);
            return .{
                .allocator = allocator,
                .k = k,
                .shards = shards,
            };
        }

        pub fn deinit(self: *Self) void {
            for (&self.shards) |*s| s.deinit();
            self.* = undefined;
        }

        pub inline fn shardIndex(key: K) usize {
            return @intCast(key.hash() & (num_shards - 1));
        }

        pub inline fn get(self: *const Self, canonical_key: K) u32 {
            return self.shards[shardIndex(canonical_key)].get(canonical_key) orelse 0;
        }

        pub inline fn getSeq(self: *const Self, kmer_val: K) u32 {
            return self.get(kmer_val.canonical(self.k));
        }

        pub fn addCanonical(self: *Self, canonical_key: K, delta: u32) Allocator.Error!void {
            try self.shards[shardIndex(canonical_key)].addCount(canonical_key, delta);
        }

        /// Count canonical k-mers across `reads` deterministically using `n_threads`.
        /// Counts are identical regardless of thread count.
        pub fn countReads(
            self: *Self,
            reads: []const Read,
            n_threads: usize,
        ) Allocator.Error!void {
            if (reads.len == 0) return;
            const threads = commons.thread.resolveThreadCount(n_threads, reads.len, 128);
            if (threads <= 1) {
                for (reads) |r| {
                    var it = kmer_mod.RollingIterator(K).init(r.seq, self.k);
                    while (it.next()) |item| {
                        try self.addCanonical(item.canonical(), 1);
                    }
                }
                return;
            }

            // Partition reads across `threads` workers, each counting directly into its own
            // thread-local sharded maps (deduplicates immediately for low RSS), then merge
            // each shard independently in parallel (integer addition is associative & commutative).
            const WorkerShards = struct {
                shards: [num_shards]Map,
                oom: bool = false,

                fn init(alloc: Allocator) @This() {
                    var s: [num_shards]Map = undefined;
                    for (&s) |*m| m.* = Map.init(alloc);
                    return .{ .shards = s };
                }

                fn deinit(ws: *@This()) void {
                    for (&ws.shards) |*m| m.deinit();
                }
            };

            const wshards = try self.allocator.alloc(WorkerShards, threads);
            for (wshards) |*ws| ws.* = WorkerShards.init(self.allocator);
            defer {
                for (wshards) |*ws| ws.deinit();
                self.allocator.free(wshards);
            }

            // Phase 1: parallel local counting into per-worker shard maps.
            const WorkerArgs = struct {
                reads: []const Read,
                k: usize,
                ws: *WorkerShards,

                fn run(args: @This()) void {
                    for (args.reads) |r| {
                        var it = kmer_mod.RollingIterator(K).init(r.seq, args.k);
                        while (it.next()) |item| {
                            const ck = item.canonical();
                            const si = shardIndex(ck);
                            args.ws.shards[si].addCount(ck, 1) catch {
                                args.ws.oom = true;
                                return;
                            };
                        }
                    }
                }
            };

            const helpers = try self.allocator.alloc(std.Thread, threads - 1);
            defer self.allocator.free(helpers);
            var spawned: usize = 0;
            {
                defer for (helpers[0..spawned]) |t| t.join();
                const chunk = (reads.len + threads - 1) / threads;
                for (0..threads - 1) |wi| {
                    const s = wi * chunk;
                    const e = @min(s + chunk, reads.len);
                    helpers[wi] = std.Thread.spawn(.{}, WorkerArgs.run, .{WorkerArgs{
                        .reads = reads[s..e],
                        .k = self.k,
                        .ws = &wshards[wi],
                    }}) catch {
                        // Fall back inline on spawn failure.
                        WorkerArgs.run(.{
                            .reads = reads[s..e],
                            .k = self.k,
                            .ws = &wshards[wi],
                        });
                        continue;
                    };
                    spawned += 1;
                }
                const last_s = (threads - 1) * chunk;
                const last_e = @min(last_s + chunk, reads.len);
                if (last_s < last_e) {
                    WorkerArgs.run(.{
                        .reads = reads[last_s..last_e],
                        .k = self.k,
                        .ws = &wshards[threads - 1],
                    });
                }
            }
            for (wshards) |ws| if (ws.oom) return error.OutOfMemory;

            // Phase 2: parallel merge of each shard (zero contention between shards).
            const MergeCtx = struct {
                shards: *[num_shards]Map,
                wshards: []const WorkerShards,
                oom: std.atomic.Value(bool),

                fn run(ctx: *@This(), start: usize, end: usize) void {
                    for (start..end) |si| {
                        var total: usize = 0;
                        for (ctx.wshards) |*ws| total += ws.shards[si].count();
                        ctx.shards[si].reserve(total) catch {
                            ctx.oom.store(true, .release);
                            return;
                        };
                        for (ctx.wshards) |*ws| {
                            var it = ws.shards[si].iterator();
                            while (it.next()) |e| {
                                ctx.shards[si].addCount(e.key, e.val) catch {
                                    ctx.oom.store(true, .release);
                                    return;
                                };
                            }
                        }
                    }
                }
            };

            var mctx: MergeCtx = .{
                .shards = &self.shards,
                .wshards = wshards,
                .oom = .init(false),
            };
            try commons.thread.parallelForRange(
                self.allocator,
                num_shards,
                .{ .n_threads = threads, .chunk_size = 1 },
                &mctx,
                MergeCtx.run,
            );
            if (mctx.oom.load(.acquire)) return error.OutOfMemory;
        }

        /// Inject trusted pseudo-read sequences (e.g., prior-k contigs in multi-k assembly)
        /// ensuring each k-mer has count at least `min_count` without inflating solid counts.
        pub fn boostTrustedSequences(
            self: *Self,
            seqs: []const []const u8,
            min_count: u32,
        ) Allocator.Error!void {
            for (seqs) |s| {
                if (s.len < self.k) continue;
                var it = kmer_mod.RollingIterator(K).init(s, self.k);
                while (it.next()) |item| {
                    const ck = item.canonical();
                    const si = shardIndex(ck);
                    const gop = try self.shards[si].getOrPut(ck, min_count);
                    if (gop.found_existing and gop.value_ptr.* < min_count) {
                        gop.value_ptr.* = min_count;
                    }
                }
            }
        }

        /// Compute k-mer multiplicity histogram and automatically detect the error valley.
        pub fn analyzeSpectrum(self: *const Self) SpectrumStats {
            var hist: [256]u64 = @splat(0);
            var total_kmers: u64 = 0;
            var unique_kmers: u64 = 0;
            var singleton_kmers: u64 = 0;

            for (&self.shards) |*s| {
                var it = s.iterator();
                while (it.next()) |e| {
                    const c = e.val;
                    if (c == 0) continue;
                    total_kmers += c;
                    unique_kmers += 1;
                    if (c == 1) singleton_kmers += 1;
                    const bin: usize = if (c >= hist.len) hist.len - 1 else @intCast(c);
                    hist[bin] += 1;
                }
            }

            const detected = detectErrorValley(hist);
            return .{
                .k = self.k,
                .total_kmers = total_kmers,
                .unique_kmers = unique_kmers,
                .singleton_kmers = singleton_kmers,
                .error_valley = detected.valley,
                .solid_threshold = detected.threshold,
                .genomic_peak = detected.peak,
                .histogram = hist,
            };
        }

        /// Export all canonical k-mers with count >= `min_count` in deterministic sorted order.
        pub fn exportSorted(self: *const Self, allocator: Allocator, min_count: u32) Allocator.Error![]Entry {
            var list: std.ArrayList(Entry) = .empty;
            errdefer list.deinit(allocator);
            for (&self.shards) |*s| {
                var it = s.iterator();
                while (it.next()) |e| {
                    if (e.val >= min_count) {
                        try list.append(allocator, .{ .key = e.key, .count = e.val });
                    }
                }
            }
            std.mem.sort(Entry, list.items, {}, struct {
                fn lt(_: void, a: Entry, b: Entry) bool {
                    return a.key.bits < b.key.bits;
                }
            }.lt);
            return list.toOwnedSlice(allocator);
        }
    };
}

pub const ValleyResult = struct {
    valley: u32,
    threshold: u32,
    peak: u32,
};

/// Detect the error-valley threshold separating low-frequency sequencing errors
/// from the true genomic k-mer coverage distribution.
pub fn detectErrorValley(hist: [256]u64) ValleyResult {
    // Find first local minimum from freq=1 upward (avoiding the overflow bin 255).
    const max_scan: usize = 250;
    var total_low: u64 = 0;
    for (1..max_scan) |f| total_low += hist[f];
    if (total_low == 0) return .{ .valley = 1, .threshold = 2, .peak = 0 };

    // Smooth slightly with 3-bin average to resist tiny sampling dips.
    var smoothed: [256]f64 = @splat(0.0);
    for (1..max_scan) |f| {
        const lo = @as(f64, @floatFromInt(hist[f - 1]));
        const mid = @as(f64, @floatFromInt(hist[f]));
        const hi = @as(f64, @floatFromInt(hist[f + 1]));
        if (f == 1) {
            smoothed[f] = mid;
        } else {
            smoothed[f] = (lo + 2.0 * mid + hi) * 0.25;
        }
    }

    // Descend from freq=1 to the first local minimum where counts rise again.
    var valley: usize = 1;
    var found_valley = false;
    for (2..max_scan - 2) |f| {
        if (hist[f] <= hist[valley]) {
            valley = f;
        } else if (f >= valley + 1) {
            // Confirm a genuine rise toward a genomic peak (not just 1-bin noise).
            var ahead_max: u64 = 0;
            for (f..@min(max_scan, f + 12)) |j| {
                if (hist[j] > ahead_max) ahead_max = hist[j];
            }
            if (ahead_max > hist[valley] * 2 + 5 or ahead_max >= hist[valley] + 20) {
                found_valley = true;
                break;
            }
        }
        // Also accept immediate clean minimum if smoothed curve rises across 2 consecutive bins.
        if (f >= 3 and smoothed[f - 1] < smoothed[f] and smoothed[f] <= smoothed[f + 1] and smoothed[f + 1] > smoothed[f - 1] + 5.0) {
            valley = f - 1;
            found_valley = true;
            break;
        }
    }

    // Locate the genomic peak strictly above the valley (or >= 3 if none found).
    const peak_start: usize = if (found_valley) valley + 1 else 3;
    var peak: usize = peak_start;
    var peak_count: u64 = 0;
    for (peak_start..max_scan) |f| {
        if (hist[f] > peak_count) {
            peak_count = hist[f];
            peak = f;
        }
    }

    if (!found_valley) {
        if (peak_count > 0 and peak >= 6) {
            // Fallback: choose minimum between 1 and peak.
            var best_f: usize = 1;
            var best_c: u64 = hist[1];
            for (2..peak) |f| {
                if (hist[f] < best_c) {
                    best_c = hist[f];
                    best_f = f;
                }
            }
            valley = best_f;
        } else {
            valley = 1;
        }
    }

    // Solid threshold is strictly above the valley, clamped sensibly.
    var threshold: u32 = @intCast(@max(@as(usize, 2), valley + 1));
    if (peak >= 8) {
        const cap: u32 = @intCast(peak / 2);
        if (threshold > cap) threshold = @max(@as(u32, 2), cap);
    }
    // Never let threshold explode on tiny synthetic datasets.
    if (threshold > 25) threshold = 25;
    return .{
        .valley = @intCast(valley),
        .threshold = threshold,
        .peak = @intCast(peak),
    };
}

/// Perform quality-aware single-base spectral error correction on `reads` in-place.
/// Returns detailed counts. Result is 100% deterministic across thread counts.
pub fn correctReads(
    comptime K: type,
    allocator: Allocator,
    reads: []Read,
    k: usize,
    n_threads: usize,
    override_threshold: ?u32,
) Allocator.Error!CorrectionResult {
    var total_bases: usize = 0;
    for (reads) |r| total_bases += r.seq.len;

    var spectrum = ShardedSpectrum(K).init(allocator, k);
    defer spectrum.deinit();
    try spectrum.countReads(reads, n_threads);

    const stats = spectrum.analyzeSpectrum();
    const threshold = override_threshold orelse stats.solid_threshold;
    var final_stats = stats;
    final_stats.solid_threshold = threshold;

    const threads = commons.thread.resolveThreadCount(n_threads, reads.len, 64);

    // Run up to 2 passes against the read-only spectrum (deterministic across threads).
    var total_errors_corrected: usize = 0;
    const read_was_corrected = try allocator.alloc(bool, reads.len);
    defer allocator.free(read_was_corrected);
    @memset(read_was_corrected, false);

    const pass_fixes = try allocator.alloc(usize, reads.len);
    defer allocator.free(pass_fixes);

    const max_passes: usize = 2;
    for (0..max_passes) |_| {
        @memset(pass_fixes, 0);

        const CorrCtx = struct {
            spectrum: *const ShardedSpectrum(K),
            reads: []Read,
            k: usize,
            threshold: u32,
            fixes: []usize,

            fn run(ctx: @This(), start: usize, end: usize) void {
                for (start..end) |ri| {
                    ctx.fixes[ri] = correctSingleRead(K, ctx.spectrum, &ctx.reads[ri], ctx.k, ctx.threshold);
                }
            }
        };

        try commons.thread.parallelForRange(
            allocator,
            reads.len,
            .{ .n_threads = threads },
            CorrCtx{
                .spectrum = &spectrum,
                .reads = reads,
                .k = k,
                .threshold = threshold,
                .fixes = pass_fixes,
            },
            CorrCtx.run,
        );

        var round_fixes: usize = 0;
        for (pass_fixes, 0..) |f, ri| {
            if (f > 0) {
                round_fixes += f;
                read_was_corrected[ri] = true;
            }
        }
        total_errors_corrected += round_fixes;
        if (round_fixes == 0) break;
    }

    var reads_corrected: usize = 0;
    for (read_was_corrected) |c| if (c) {
        reads_corrected += 1;
    };

    return .{
        .stats = final_stats,
        .reads_processed = reads.len,
        .bases_processed = total_bases,
        .reads_corrected = reads_corrected,
        .errors_corrected = total_errors_corrected,
    };
}

fn phredScore(read: *const Read, pos: usize) u8 {
    if (pos >= read.qual.len) return 20;
    const q = read.qual[pos];
    return if (q >= 33) q - 33 else 0;
}

/// Evaluate how many consecutive solid k-mers appear starting at `start_kmer` moving
/// right (`dir = 1`) or left (`dir = -1`) after hypothetically setting `seq[mut_pos] = alt_base`.
fn scoreCandidate(
    comptime K: type,
    spectrum: *const ShardedSpectrum(K),
    seq: []const u8,
    k: usize,
    threshold: u32,
    mut_pos: usize,
    alt_base: u2,
    anchor_kmer: usize,
    dir: isize,
) struct { solid_run: usize, anchor_cov: u32, total_cov: u64, possible: usize } {
    const n_kmers = seq.len - k + 1;
    const max_check: usize = @min(k, if (dir > 0) n_kmers - anchor_kmer else anchor_kmer + 1);

    var solid_run: usize = 0;
    var anchor_cov: u32 = 0;
    var total_cov: u64 = 0;
    var still_solid = true;

    var step: usize = 0;
    while (step < max_check) : (step += 1) {
        const ki: usize = if (dir > 0) anchor_kmer + step else anchor_kmer - step;
        // Encode k-mer `ki` with `mut_pos` substituted.
        var bits: K.Backing = 0;
        var valid = true;
        for (0..k) |j| {
            const p = ki + j;
            const b = if (p == mut_pos) alt_base else (kmer_mod.encodeBase(seq[p]) orelse {
                valid = false;
                break;
            });
            bits = (bits << 2) | @as(K.Backing, b);
        }
        if (!valid) break;
        const cov = spectrum.getSeq(.{ .bits = bits });
        if (step == 0) anchor_cov = cov;
        if (cov >= threshold) {
            if (still_solid) {
                solid_run += 1;
                total_cov += cov;
            }
        } else {
            still_solid = false;
            break;
        }
    }

    return .{
        .solid_run = solid_run,
        .anchor_cov = anchor_cov,
        .total_cov = total_cov,
        .possible = max_check,
    };
}

fn tryFixPosition(
    comptime K: type,
    spectrum: *const ShardedSpectrum(K),
    read: *Read,
    k: usize,
    threshold: u32,
    mut_pos: usize,
    anchor_kmer: usize,
    dir: isize,
) bool {
    const orig_b = kmer_mod.encodeBase(read.seq[mut_pos]) orelse return false;
    const q = phredScore(read, mut_pos);

    var best_b: ?u2 = null;
    var best_run: usize = 0;
    var best_cov: u32 = 0;
    var best_total: u64 = 0;
    var best_possible: usize = 0;
    var second_run: usize = 0;
    var second_cov: u32 = 0;

    for (0..4) |bi| {
        const alt: u2 = @intCast(bi);
        if (alt == orig_b) continue;
        const sc = scoreCandidate(K, spectrum, read.seq, k, threshold, mut_pos, alt, anchor_kmer, dir);
        if (sc.anchor_cov < threshold) continue;

        const is_better = (best_b == null) or
            (sc.solid_run > best_run) or
            (sc.solid_run == best_run and sc.total_cov > best_total) or
            (sc.solid_run == best_run and sc.total_cov == best_total and sc.anchor_cov > best_cov);

        if (is_better) {
            second_run = best_run;
            second_cov = best_cov;
            best_b = alt;
            best_run = sc.solid_run;
            best_cov = sc.anchor_cov;
            best_total = sc.total_cov;
            best_possible = sc.possible;
        } else if (sc.solid_run > second_run or (sc.solid_run == second_run and sc.anchor_cov > second_cov)) {
            second_run = sc.solid_run;
            second_cov = sc.anchor_cov;
        }
    }

    const chosen = best_b orelse return false;

    // Ambiguity & quality guard: avoid flipping ambiguous bases or true high-Q heterozygous sites.
    if (second_run == best_run and second_cov * 2 > best_cov) {
        return false;
    }

    const min_anchor: u32 = if (q >= 30) @max(threshold, 3) else threshold;
    if (best_cov < min_anchor) return false;

    // If only a single k-mer could be checked (extreme read end), demand solid unique support.
    if (best_possible <= 2 and best_cov < @max(threshold, 3)) return false;

    // For interior positions with high Phred quality, prefer multi-kmer confirmation.
    if (q >= 32 and best_possible >= 4 and best_run < 2 and best_cov < threshold * 2) {
        return false;
    }

    read.seq[mut_pos] = kmer_mod.decodeBase(chosen);
    return true;
}

fn kmerCovAt(comptime K: type, spectrum: *const ShardedSpectrum(K), seq: []const u8, pos: usize, k: usize) u32 {
    const km = K.encode(seq[pos .. pos + k]) orelse return 0;
    return spectrum.getSeq(km);
}

fn correctSingleRead(
    comptime K: type,
    spectrum: *const ShardedSpectrum(K),
    read: *Read,
    k: usize,
    threshold: u32,
) usize {
    if (read.seq.len < k) return 0;
    const n_kmers = read.seq.len - k + 1;

    // Find the first solid k-mer to anchor extension.
    var first_solid: ?usize = null;
    for (0..n_kmers) |i| {
        if (kmerCovAt(K, spectrum, read.seq, i, k) >= threshold) {
            first_solid = i;
            break;
        }
    }

    // If no k-mer is solid, attempt to rescue reads with a single error near the center
    // by testing low-quality bases in the lowest-Q window (skipped if read is completely noisy).
    var fixes: usize = 0;
    const anchor_start = first_solid orelse return 0;

    // Extend RIGHT from the first solid k-mer.
    var prev_solid = true;
    var i: usize = anchor_start + 1;
    while (i < n_kmers) : (i += 1) {
        const cov = kmerCovAt(K, spectrum, read.seq, i, k);
        if (cov >= threshold) {
            prev_solid = true;
            continue;
        }
        if (prev_solid) {
            const mut_pos = i + k - 1;
            if (tryFixPosition(K, spectrum, read, k, threshold, mut_pos, i, 1)) {
                fixes += 1;
                prev_solid = true;
                continue;
            }
        }
        prev_solid = false;
    }

    // Extend LEFT from the first solid k-mer.
    if (anchor_start > 0) {
        var next_solid = true;
        var j: usize = anchor_start;
        while (j > 0) {
            j -= 1;
            const cov = kmerCovAt(K, spectrum, read.seq, j, k);
            if (cov >= threshold) {
                next_solid = true;
                continue;
            }
            if (next_solid) {
                const mut_pos = j;
                if (tryFixPosition(K, spectrum, read, k, threshold, mut_pos, j, -1)) {
                    fixes += 1;
                    next_solid = true;
                    continue;
                }
            }
            next_solid = false;
        }
    }

    return fixes;
}

// ============================================================================
// Tests
// ============================================================================

test "detectErrorValley separates error peak from coverage peak" {
    var hist: [256]u64 = @splat(0);
    hist[1] = 5000;
    hist[2] = 600;
    hist[3] = 80;
    hist[4] = 25;
    hist[5] = 18;
    hist[6] = 30;
    hist[10] = 200;
    hist[20] = 1500;
    hist[25] = 2800;
    hist[30] = 1800;
    hist[35] = 500;
    const vr = detectErrorValley(hist);
    try std.testing.expect(vr.threshold >= 5 and vr.threshold <= 8);
    try std.testing.expectEqual(@as(u32, 25), vr.peak);
}

test "correctReads fixes simulated errors and is deterministic across 1 vs 4 threads" {
    const alloc = std.testing.allocator;
    const genome_len = 2000;
    var genome: [genome_len]u8 = undefined;
    var prng = std.Random.DefaultPrng.init(42);
    const rng = prng.random();
    const bases = "ACGT";
    for (0..genome_len) |i| genome[i] = bases[rng.intRangeLessThan(usize, 0, 4)];

    const read_len = 100;
    const n_reads = 600; // 30x coverage

    // Build two identical noisy read sets.
    var reads1 = try alloc.alloc(Read, n_reads);
    var reads2 = try alloc.alloc(Read, n_reads);
    var true_errors: usize = 0;
    for (0..n_reads) |i| {
        const start = rng.intRangeLessThan(usize, 0, genome_len - read_len);
        const s1 = try alloc.dupe(u8, genome[start .. start + read_len]);
        const q1 = try alloc.alloc(u8, read_len);
        @memset(q1, 'I'); // Q40
        // Inject 1% substitution errors with low Q.
        for (0..read_len) |p| {
            if (rng.intRangeLessThan(usize, 0, 100) == 0) {
                const orig = kmer_mod.encodeBase(s1[p]).?;
                const alt: u2 = @intCast((@as(usize, orig) + rng.intRangeLessThan(usize, 1, 4)) % 4);
                s1[p] = kmer_mod.decodeBase(alt);
                q1[p] = '5'; // Q20
                true_errors += 1;
            }
        }
        const s2 = try alloc.dupe(u8, s1);
        const q2 = try alloc.dupe(u8, q1);
        reads1[i] = .{ .id = "r", .seq = s1, .qual = q1 };
        reads2[i] = .{ .id = "r", .seq = s2, .qual = q2 };
    }
    defer {
        for (reads1) |r| {
            alloc.free(r.seq);
            alloc.free(r.qual);
        }
        for (reads2) |r| {
            alloc.free(r.seq);
            alloc.free(r.qual);
        }
        alloc.free(reads1);
        alloc.free(reads2);
    }

    const r1 = try correctReads(kmer_mod.Kmer64, alloc, reads1, 21, 1, null);
    const r2 = try correctReads(kmer_mod.Kmer64, alloc, reads2, 21, 4, null);

    try std.testing.expectEqual(r1.stats.solid_threshold, r2.stats.solid_threshold);
    try std.testing.expectEqual(r1.errors_corrected, r2.errors_corrected);
    try std.testing.expect(r1.errors_corrected * 100 >= true_errors * 90);
    for (0..n_reads) |i| {
        try std.testing.expectEqualStrings(reads1[i].seq, reads2[i].seq);
    }
}
