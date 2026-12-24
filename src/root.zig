//! zspades: clean-room pure-Zig multi-k de Bruijn graph genome assembler.

pub const kmer = @import("kmer.zig");
pub const correct = @import("correct.zig");
pub const dbg = @import("dbg.zig");
pub const simplify = @import("simplify.zig");
pub const multik = @import("multik.zig");
pub const scaffold = @import("scaffold.zig");
pub const qc = @import("qc.zig");

test {
    _ = kmer;
    _ = correct;
    _ = dbg;
    _ = simplify;
    _ = multik;
    _ = scaffold;
    _ = qc;
}
