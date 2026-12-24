//! 2-bit packed canonical DNA k-mers (Kmer64 k<=31, Kmer128 k<=63, Kmer256 k<=127).
//!
//! Encoding: A=00, C=01, G=10, T=11 (complement is `b ^ 3`).
//! Bases are packed MSB-first: the leftmost base of the k-mer occupies bits
//! `[2*k-1 : 2*k-2]` and the rightmost base occupies bits `[1 : 0]`.

const std = @import("std");
const Allocator = std.mem.Allocator;

pub const invalid_base: u2 = 0;

/// Encode ASCII DNA base to 2-bit value, or null for ambiguous/non-ACGT characters.
pub inline fn encodeBase(c: u8) ?u2 {
    return switch (c) {
        'A', 'a' => 0,
        'C', 'c' => 1,
        'G', 'g' => 2,
        'T', 't', 'U', 'u' => 3,
        else => null,
    };
}

/// Decode 2-bit base value to uppercase ASCII.
pub inline fn decodeBase(b: u2) u8 {
    return switch (b) {
        0 => 'A',
        1 => 'C',
        2 => 'G',
        3 => 'T',
    };
}

/// Complement a 2-bit encoded base (A<->T, C<->G).
pub inline fn complementBase(b: u2) u2 {
    return b ^ 3;
}

/// Complement an ASCII DNA base (preserving case for ACGT, mapping unknown to N).
pub inline fn complementChar(c: u8) u8 {
    return switch (c) {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        'T' => 'A',
        'U' => 'A',
        'a' => 't',
        'c' => 'g',
        'g' => 'c',
        't' => 'a',
        'u' => 'a',
        'N' => 'N',
        'n' => 'n',
        else => 'N',
    };
}

/// Allocate and return the reverse complement of an ASCII DNA sequence.
pub fn reverseComplementAlloc(allocator: Allocator, seq: []const u8) Allocator.Error![]u8 {
    const out = try allocator.alloc(u8, seq.len);
    for (seq, 0..) |_, i| {
        out[i] = complementChar(seq[seq.len - 1 - i]);
    }
    return out;
}

/// Write the reverse complement of `seq` into `dst` (`dst.len == seq.len`).
pub fn reverseComplementInto(dst: []u8, seq: []const u8) void {
    std.debug.assert(dst.len == seq.len);
    for (0..seq.len) |i| {
        dst[i] = complementChar(seq[seq.len - 1 - i]);
    }
}

/// Precomputed table reversing the 4 packed 2-bit bases in a byte and complementing them.
const rev_comp_byte: [256]u8 = blk: {
    var tbl: [256]u8 = undefined;
    for (0..256) |i| {
        const b: u8 = @intCast(i);
        const r = ((b & 0x03) << 6) | ((b & 0x0C) << 2) | ((b & 0x30) >> 2) | ((b & 0xC0) >> 6);
        tbl[i] = ~r;
    }
    break :blk tbl;
};

/// Mix 64-bit integer using SplitMix64 finalizer for uniform hash-table distribution.
pub inline fn mix64(x_in: u64) u64 {
    var x = x_in;
    x = (x ^ (x >> 30)) *% 0xbf58476d1ce4e5b9;
    x = (x ^ (x >> 27)) *% 0x94d049bb133111eb;
    return x ^ (x >> 31);
}

/// Generic 2-bit packed DNA k-mer backed by an unsigned integer `Bits`.
pub fn Kmer(comptime Bits: type) type {
    const info = @typeInfo(Bits);
    if (info != .int or info.int.signedness != .unsigned) {
        @compileError("Kmer backing type must be an unsigned integer");
    }
    const total_bits = info.int.bits;
    const byte_count = total_bits / 8;

    return struct {
        const Self = @This();
        pub const Backing = Bits;
        /// Maximum supported k (leaves >= 2 spare high bits so `(1 << 2*k)` never overflows).
        pub const max_k: usize = (total_bits - 2) / 2;
        pub const Shift = std.math.Log2Int(Bits);

        bits: Bits = 0,

        pub inline fn mask(k: usize) Bits {
            std.debug.assert(k >= 1 and k <= max_k);
            return (@as(Bits, 1) << @as(Shift, @intCast(2 * k))) - 1;
        }

        pub inline fn init(bits: Bits) Self {
            return .{ .bits = bits };
        }

        /// Encode a DNA slice of exact length `k`. Returns null if any base is non-ACGT.
        pub fn encode(seq: []const u8) ?Self {
            if (seq.len == 0 or seq.len > max_k) return null;
            var v: Bits = 0;
            for (seq) |c| {
                const b = encodeBase(c) orelse return null;
                v = (v << 2) | @as(Bits, b);
            }
            return .{ .bits = v };
        }

        /// Decode into `dst` (must have `dst.len == k`).
        pub fn decode(self: Self, k: usize, dst: []u8) void {
            std.debug.assert(dst.len == k and k >= 1 and k <= max_k);
            var v = self.bits;
            var i: usize = k;
            while (i > 0) {
                i -= 1;
                dst[i] = decodeBase(@intCast(v & 3));
                v >>= 2;
            }
        }

        /// Append a base on the right and drop the leftmost base.
        pub inline fn pushRight(self: Self, base: u2, k: usize) Self {
            return .{ .bits = ((self.bits << 2) | @as(Bits, base)) & mask(k) };
        }

        /// Prepend a base on the left and drop the rightmost base.
        pub inline fn pushLeft(self: Self, base: u2, k: usize) Self {
            const shift: Shift = @intCast(2 * (k - 1));
            return .{ .bits = (self.bits >> 2) | (@as(Bits, base) << shift) };
        }

        /// Return the rightmost base.
        pub inline fn lastBase(self: Self) u2 {
            return @intCast(self.bits & 3);
        }

        /// Return the leftmost base for a k-mer of length `k`.
        pub inline fn firstBase(self: Self, k: usize) u2 {
            const shift: Shift = @intCast(2 * (k - 1));
            return @intCast((self.bits >> shift) & 3);
        }

        /// Return the (k-1)-mer prefix.
        pub inline fn prefix(self: Self) Self {
            return .{ .bits = self.bits >> 2 };
        }

        /// Return the (k-1)-mer suffix for a k-mer of length `k`.
        pub inline fn suffix(self: Self, k: usize) Self {
            return .{ .bits = self.bits & mask(k - 1) };
        }

        /// Exact reverse complement of a k-mer of length `k`.
        pub fn reverseComplement(self: Self, k: usize) Self {
            std.debug.assert(k >= 1 and k <= max_k);
            const src_bytes: [byte_count]u8 = @bitCast(self.bits);
            var dst_bytes: [byte_count]u8 = undefined;
            for (0..byte_count) |i| {
                dst_bytes[i] = rev_comp_byte[src_bytes[byte_count - 1 - i]];
            }
            const rev_all: Bits = @bitCast(dst_bytes);
            const rshift: Shift = @intCast(total_bits - 2 * k);
            return .{ .bits = rev_all >> rshift };
        }

        /// Canonical k-mer: min(self, reverseComplement(self)).
        pub inline fn canonical(self: Self, k: usize) Self {
            const rc = self.reverseComplement(k);
            return if (self.bits <= rc.bits) self else rc;
        }

        pub inline fn isCanonical(self: Self, k: usize) bool {
            return self.bits <= self.reverseComplement(k).bits;
        }

        pub inline fn eql(self: Self, other: Self) bool {
            return self.bits == other.bits;
        }

        pub inline fn lessThan(self: Self, other: Self) bool {
            return self.bits < other.bits;
        }

        /// Fast, deterministic 64-bit hash suitable for sharding and hash tables.
        pub inline fn hash(self: Self) u64 {
            if (total_bits == 64) {
                return mix64(@intCast(self.bits));
            } else if (total_bits == 128) {
                const lo: u64 = @truncate(self.bits);
                const hi: u64 = @truncate(self.bits >> 64);
                return mix64(lo ^ mix64(hi +% 0x9e3779b97f4a7c15));
            } else {
                const w0: u64 = @truncate(self.bits);
                const w1: u64 = @truncate(self.bits >> 64);
                const w2: u64 = @truncate(self.bits >> 128);
                const w3: u64 = @truncate(self.bits >> 192);
                const a = mix64(w0 ^ mix64(w1 +% 0x9e3779b97f4a7c15));
                const b = mix64(w2 ^ mix64(w3 +% 0x517cc1b727220a95));
                return mix64(a ^ (b +% 0x94d049bb133111eb));
            }
        }
    };
}

pub const Kmer64 = Kmer(u64);
pub const Kmer128 = Kmer(u128);
pub const Kmer256 = Kmer(u256);

pub fn maxKForBits(comptime Bits: type) usize {
    return Kmer(Bits).max_k;
}

/// Rolling canonical k-mer iterator over a DNA sequence (skips windows containing non-ACGT bases).
pub fn RollingIterator(comptime K: type) type {
    return struct {
        const Self = @This();

        seq: []const u8,
        k: usize,
        pos: usize = 0,
        valid_len: usize = 0,
        fwd: K = .{},
        rev: K = .{},
        rev_shift: K.Shift,

        pub fn init(seq: []const u8, k: usize) Self {
            std.debug.assert(k >= 1 and k <= K.max_k);
            return .{
                .seq = seq,
                .k = k,
                .rev_shift = @intCast(2 * (k - 1)),
            };
        }

        pub const Item = struct {
            /// Start coordinate of this k-mer in `seq`.
            pos: usize,
            fwd: K,
            rev: K,

            pub inline fn canonical(self: Item) K {
                return if (self.fwd.bits <= self.rev.bits) self.fwd else self.rev;
            }
        };

        pub fn next(self: *Self) ?Item {
            const m = K.mask(self.k);
            while (self.pos < self.seq.len) {
                const idx = self.pos;
                self.pos += 1;
                const b = encodeBase(self.seq[idx]) orelse {
                    self.valid_len = 0;
                    self.fwd = .{};
                    self.rev = .{};
                    continue;
                };
                const cb: K.Backing = @as(K.Backing, complementBase(b));
                self.fwd = .{ .bits = ((self.fwd.bits << 2) | @as(K.Backing, b)) & m };
                self.rev = .{ .bits = (self.rev.bits >> 2) | (cb << self.rev_shift) };
                self.valid_len += 1;
                if (self.valid_len >= self.k) {
                    return .{
                        .pos = idx + 1 - self.k,
                        .fwd = self.fwd,
                        .rev = self.rev,
                    };
                }
            }
            return null;
        }
    };
}

/// Choose the optimal k-mer backing width class for runtime `k`.
pub const KmerWidth = enum {
    u64,
    u128,
    u256,

    pub fn forK(k: usize) !KmerWidth {
        if (k < 3 or k > 127 or k % 2 == 0) return error.InvalidKmerSize;
        if (k <= Kmer64.max_k) return .u64;
        if (k <= Kmer128.max_k) return .u128;
        return .u256;
    }
};

/// Fast open-addressing canonical k-mer hash map (linear probing, power-of-two capacity).
pub fn KmerMap(comptime K: type, comptime V: type) type {
    return struct {
        const Self = @This();
        const Slot = struct {
            key: K,
            val: V,
            occupied: bool,
        };

        allocator: Allocator,
        slots: []Slot = &.{},
        len: usize = 0,

        pub fn init(allocator: Allocator) Self {
            return .{ .allocator = allocator };
        }

        pub fn initCapacity(allocator: Allocator, min_entries: usize) Allocator.Error!Self {
            var self: Self = .{ .allocator = allocator };
            if (min_entries > 0) {
                try self.reserve(min_entries);
            }
            return self;
        }

        pub fn deinit(self: *Self) void {
            if (self.slots.len > 0) {
                self.allocator.free(self.slots);
            }
            self.* = undefined;
        }

        pub fn count(self: *const Self) usize {
            return self.len;
        }

        fn nextCap(needed: usize) usize {
            var cap: usize = 16;
            const target = (needed * 10 + 6) / 7; // <= 70% load factor
            while (cap < target) cap <<= 1;
            return cap;
        }

        pub fn reserve(self: *Self, extra: usize) Allocator.Error!void {
            const needed = self.len + extra;
            if (self.slots.len > 0 and needed * 10 <= self.slots.len * 7) return;
            const new_cap = @max(if (self.slots.len == 0) @as(usize, 16) else self.slots.len * 2, nextCap(needed));
            try self.rehash(new_cap);
        }

        fn rehash(self: *Self, new_cap: usize) Allocator.Error!void {
            const new_slots = try self.allocator.alloc(Slot, new_cap);
            for (new_slots) |*s| s.occupied = false;
            const mask = new_cap - 1;
            for (self.slots) |s| {
                if (!s.occupied) continue;
                var idx: usize = @intCast(s.key.hash() & mask);
                while (new_slots[idx].occupied) {
                    idx = (idx + 1) & mask;
                }
                new_slots[idx] = s;
            }
            if (self.slots.len > 0) self.allocator.free(self.slots);
            self.slots = new_slots;
        }

        pub fn get(self: *const Self, key: K) ?V {
            if (self.slots.len == 0) return null;
            const mask = self.slots.len - 1;
            var idx: usize = @intCast(key.hash() & mask);
            while (self.slots[idx].occupied) {
                if (self.slots[idx].key.bits == key.bits) return self.slots[idx].val;
                idx = (idx + 1) & mask;
            }
            return null;
        }

        pub fn getPtr(self: *Self, key: K) ?*V {
            if (self.slots.len == 0) return null;
            const mask = self.slots.len - 1;
            var idx: usize = @intCast(key.hash() & mask);
            while (self.slots[idx].occupied) {
                if (self.slots[idx].key.bits == key.bits) return &self.slots[idx].val;
                idx = (idx + 1) & mask;
            }
            return null;
        }

        pub fn contains(self: *const Self, key: K) bool {
            return self.get(key) != null;
        }

        pub fn getOrPut(self: *Self, key: K, default_val: V) Allocator.Error!struct { value_ptr: *V, found_existing: bool } {
            if (self.slots.len == 0 or (self.len + 1) * 10 > self.slots.len * 7) {
                const new_cap = if (self.slots.len == 0) @as(usize, 64) else self.slots.len * 2;
                try self.rehash(new_cap);
            }
            const mask = self.slots.len - 1;
            var idx: usize = @intCast(key.hash() & mask);
            while (self.slots[idx].occupied) {
                if (self.slots[idx].key.bits == key.bits) {
                    return .{ .value_ptr = &self.slots[idx].val, .found_existing = true };
                }
                idx = (idx + 1) & mask;
            }
            self.slots[idx] = .{ .key = key, .val = default_val, .occupied = true };
            self.len += 1;
            return .{ .value_ptr = &self.slots[idx].val, .found_existing = false };
        }

        pub fn put(self: *Self, key: K, val: V) Allocator.Error!void {
            const gop = try self.getOrPut(key, val);
            if (gop.found_existing) gop.value_ptr.* = val;
        }

        pub fn addCount(self: *Self, key: K, delta: V) Allocator.Error!void {
            const gop = try self.getOrPut(key, delta);
            if (gop.found_existing) {
                gop.value_ptr.* = gop.value_ptr.* +| delta;
            }
        }

        pub const Entry = struct {
            key: K,
            val: V,
        };

        pub const Iterator = struct {
            slots: []const Slot,
            idx: usize = 0,

            pub fn next(it: *Iterator) ?Entry {
                while (it.idx < it.slots.len) {
                    const s = it.slots[it.idx];
                    it.idx += 1;
                    if (s.occupied) return .{ .key = s.key, .val = s.val };
                }
                return null;
            }
        };

        pub fn iterator(self: *const Self) Iterator {
            return .{ .slots = self.slots };
        }
    };
}

// ============================================================================
// Tests
// ============================================================================

fn verifyKmerRoundTrip(comptime K: type, seq: []const u8) !void {
    const alloc = std.testing.allocator;
    const k = seq.len;
    const km = K.encode(seq).?;
    const decoded = try alloc.alloc(u8, k);
    defer alloc.free(decoded);
    km.decode(k, decoded);
    try std.testing.expectEqualStrings(seq, decoded);

    const rc_seq = try reverseComplementAlloc(alloc, seq);
    defer alloc.free(rc_seq);
    const rc = km.reverseComplement(k);
    const rc_dec = try alloc.alloc(u8, k);
    defer alloc.free(rc_dec);
    rc.decode(k, rc_dec);
    try std.testing.expectEqualStrings(rc_seq, rc_dec);

    // Involution
    try std.testing.expect(rc.reverseComplement(k).eql(km));
    // Canonicalization invariance & idempotence
    const c1 = km.canonical(k);
    const c2 = rc.canonical(k);
    try std.testing.expect(c1.eql(c2));
    try std.testing.expect(c1.canonical(k).eql(c1));
    try std.testing.expect(c1.isCanonical(k));
    try std.testing.expect(c1.bits <= km.bits and c1.bits <= rc.bits);
}

test "Kmer64, Kmer128, Kmer256 exact encode/decode/revcomp/canonical" {
    try verifyKmerRoundTrip(Kmer64, "ACGT");
    try verifyKmerRoundTrip(Kmer64, "ACGTTGCATGCAACGTTGCAT"); // k=21
    try verifyKmerRoundTrip(Kmer64, "ACGTTGCATGCAACGTTGCATGCAACGTTGC"); // k=31

    const s55 = "ACGTTGCATGCAACGTTGCATGCAACGTTGCATGCAACGTTGCATGCAACGTTGC";
    try std.testing.expectEqual(@as(usize, 55), s55.len);
    try verifyKmerRoundTrip(Kmer128, s55);

    const s63 = "GCTAGCTAGCTAGCATCGATCGATCGATCCGTAACGTTGGCCAATTGGCCAAAATTTTCCCGG";
    try std.testing.expectEqual(@as(usize, 63), s63.len);
    try verifyKmerRoundTrip(Kmer128, s63);

    var s127: [127]u8 = undefined;
    const alphabet = "ACGT";
    for (0..127) |i| {
        s127[i] = alphabet[(i * 7 + (i >> 2)) & 3];
    }
    try verifyKmerRoundTrip(Kmer256, &s127);
}

test "RollingIterator matches direct encoding and skips N bases" {
    const seq = "ACGTACGTNNTTGGCCAACGT";
    const k = 5;
    var it = RollingIterator(Kmer64).init(seq, k);
    var count: usize = 0;
    while (it.next()) |item| {
        const direct = Kmer64.encode(seq[item.pos .. item.pos + k]).?;
        try std.testing.expect(item.fwd.eql(direct));
        try std.testing.expect(item.rev.eql(direct.reverseComplement(k)));
        try std.testing.expect(item.canonical().eql(direct.canonical(k)));
        count += 1;
    }
    // Segments: len 8 -> 4 kmers, len 11 -> 7 kmers => total 11
    try std.testing.expectEqual(@as(usize, 11), count);
}

test "KmerMap basic operations and pushLeft/pushRight" {
    const alloc = std.testing.allocator;
    var map = KmerMap(Kmer64, u32).init(alloc);
    defer map.deinit();

    const k = 21;
    const km = Kmer64.encode("ACGTTGCATGCAACGTTGCAT").?;
    try map.addCount(km, 3);
    try map.addCount(km, 4);
    try std.testing.expectEqual(@as(?u32, 7), map.get(km));
    try std.testing.expectEqual(@as(usize, 1), map.count());

    const pushed = km.pushRight(encodeBase('G').?, k);
    try std.testing.expect(pushed.pushLeft(km.firstBase(k), k).eql(km));
    try std.testing.expect(pushed.prefix().eql(km.suffix(k)));
}
