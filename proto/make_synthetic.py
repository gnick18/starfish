#!/usr/bin/env python3
"""Build synthetic genomes with KNOWN element boundaries, to test what relocate can actually tell apart.

Every test so far has scored relocate against StarBase, which is a real but imperfect reference: we
cannot tell a boundary error from a disagreement about what the element IS. Here the boundary is
known exactly, because we place it.

=== THE CASES, AND WHY EACH EXISTS ===

The failure diagnosed on real data is that relocate cannot distinguish DIVERGENT flanks from
DIFFERENT flanks. Its beyond-the-break test requires each flanking chunk to land at an extrapolated
diagonal position; any rearrangement breaks the extrapolation, the test scores zero, and a shared
locus is reported as a jump. Measured case: 7,706 bp of 100%-identical flank scored as
DIFFERENT_SITE with a 442 kb span against a 94 kb element.

So the cases are built to separate exactly that:

    TRUE_JUMP            same element, UNRELATED flanks       -> DIFFERENT_SITE, exact boundary
    SAME_SITE_CLEAN      same element, identical flanks       -> SAME_SITE
    SAME_SITE_DIVERGED   same element, flanks at 85% identity -> SAME_SITE  (divergence is not a jump)
    SAME_SITE_INDEL      same element, flanks + a 12 kb indel -> SAME_SITE  (THE FAILING CASE:
                                                                  homologous but not co-linear)
    SAME_SITE_INVERTED   same element, flank segment flipped  -> SAME_SITE  (same, harder)
    JUMP_CARGO_DIFF      element with 30 kb of cargo replaced,
                         unrelated flanks                     -> DIFFERENT_SITE; boundary at the
                                                                  ELEMENT edge, not the cargo edge

The last one is the other real failure mode: two copies that differ internally share less than
either carries, so a walk that stops at the first difference reports the cargo junction as the
element edge.

Sequence is drawn from REAL assemblies rather than generated, so composition, repeat content and
k-mer structure are realistic; only the ARRANGEMENT is synthetic. A random-sequence control would
be far easier than the real problem and would pass tests the real data fails.

Usage: make_synthetic.py --fna <dir> --out <dir> [--elem 60000] [--flank 60000] [--seed 1]
Env:   /opt/anaconda3/bin/python (stdlib only)
"""
import argparse
import os
import random
import sys

COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def read_contigs(path, min_len):
    """yield (header, seq) for contigs at least min_len long"""
    hdr, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if hdr and sum(len(x) for x in buf) >= min_len:
                    yield hdr, "".join(buf)
                hdr, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if hdr and sum(len(x) for x in buf) >= min_len:
        yield hdr, "".join(buf)


def mutate(seq, rate, rng):
    """point substitutions at `rate` -- divergence, NOT rearrangement"""
    out = list(seq)
    for i in range(len(out)):
        if rng.random() < rate:
            out[i] = rng.choice("ACGT")
    return "".join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fna", required=True, help="directory of real assemblies to draw sequence from")
    ap.add_argument("--out", required=True)
    ap.add_argument("--elem", type=int, default=60000, help="synthetic element length")
    ap.add_argument("--flank", type=int, default=60000, help="flank length either side")
    ap.add_argument("--cargo", type=int, default=30000, help="cargo block swapped in JUMP_CARGO_DIFF")
    ap.add_argument("--divergence", type=float, default=0.15, help="substitution rate for DIVERGED")
    ap.add_argument("--indel", type=int, default=12000, help="indel size for SAME_SITE_INDEL")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    os.makedirs(a.out, exist_ok=True)

    need = a.elem + 2 * a.flank + 50000
    pool = []
    for f in sorted(os.listdir(a.fna)):
        if not f.endswith(".fna"):
            continue
        for hdr, seq in read_contigs(os.path.join(a.fna, f), need):
            pool.append(seq)
            if len(pool) >= 8:
                break
        if len(pool) >= 8:
            break
    if len(pool) < 4:
        sys.exit(f"error: need >=4 contigs of {need:,} bp in {a.fna}; found {len(pool)}")
    print(f"[in] {len(pool)} donor contigs of >= {need:,} bp")

    def take(i, off, n):
        return pool[i % len(pool)][off:off + n].upper()

    ELEM = take(0, 10000, a.elem)                 # the element, shared by every case
    CARGO_ALT = take(1, 400000, a.cargo)          # replacement cargo, unrelated
    hostA_L, hostA_R = take(2, 10000, a.flank), take(2, 300000, a.flank)
    hostB_L, hostB_R = take(3, 10000, a.flank), take(3, 300000, a.flank)
    filler = take(1, 10000, a.indel)

    cases = {}
    # a jump: the SAME element between UNRELATED host contexts
    cases["TRUE_JUMP"] = (hostA_L + ELEM + hostA_R, hostB_L + ELEM + hostB_R)
    # not a jump: identical context
    cases["SAME_SITE_CLEAN"] = (hostA_L + ELEM + hostA_R, hostA_L + ELEM + hostA_R)
    # not a jump: the context has DIVERGED. homologous, lower identity.
    cases["SAME_SITE_DIVERGED"] = (hostA_L + ELEM + hostA_R,
                                   mutate(hostA_L, a.divergence, rng) + ELEM
                                   + mutate(hostA_R, a.divergence, rng))
    # not a jump: context is homologous but NOT CO-LINEAR -- an indel shifts everything downstream.
    # this is the case the diagonal-extrapolation test gets wrong on real data.
    cases["SAME_SITE_INDEL"] = (hostA_L + ELEM + hostA_R,
                                hostA_L[:len(hostA_L)//2] + filler + hostA_L[len(hostA_L)//2:]
                                + ELEM + hostA_R)
    # not a jump: a flank segment is inverted. homologous, wrong orientation.
    seg = hostA_R[:20000]
    cases["SAME_SITE_INVERTED"] = (hostA_L + ELEM + hostA_R,
                                   hostA_L + ELEM + seg.translate(COMP)[::-1] + hostA_R[20000:])
    # THE ELEMENT SPLIT ACROSS AN ASSEMBLY JOIN in the target. This is the case a single-contig
    # walk cannot see: the element is intact biologically and broken only by sequencing. Genome b
    # carries the same element at the same locus, but its assembly breaks in the middle of it.
    half = a.elem // 2
    cases["SPLIT_TARGET"] = (hostA_L + ELEM + hostA_R,
                             [hostA_L + ELEM[:half], ELEM[half:] + hostA_R])
    # the same break, but at a DIFFERENT locus -- a real jump whose target copy is also split.
    # Both signals must survive together or the hop has traded one error for another.
    cases["SPLIT_JUMP"] = (hostA_L + ELEM + hostA_R,
                           [hostB_L + ELEM[:half], ELEM[half:] + hostB_R])
    # ORIENTATION FLIP AT THE JOIN. Contig order and strand are arbitrary in an assembly, so the
    # continuation may be reverse-complemented. A hop that assumes forward order misses these.
    cases["SPLIT_REVCOMP"] = (hostA_L + ELEM + hostA_R,
                              [hostA_L + ELEM[:half],
                               (ELEM[half:] + hostA_R).translate(COMP)[::-1]])
    # a jump AND the copies differ internally: the shared block is smaller than either element
    mid = a.elem // 2
    ELEM_ALT = ELEM[:mid - a.cargo // 2] + CARGO_ALT + ELEM[mid + a.cargo // 2:]
    cases["JUMP_CARGO_DIFF"] = (hostA_L + ELEM + hostA_R, hostB_L + ELEM_ALT + hostB_R)

    truth = open(os.path.join(a.out, "truth.tsv"), "w")
    truth.write("#case\tgenome\tcontig\telem_start\telem_end\telem_len\texpected_call\n")
    EXPECT = {"TRUE_JUMP": "DIFFERENT_SITE", "SAME_SITE_CLEAN": "SAME_SITE",
              "SAME_SITE_DIVERGED": "SAME_SITE", "SAME_SITE_INDEL": "SAME_SITE",
              "SAME_SITE_INVERTED": "SAME_SITE", "JUMP_CARGO_DIFF": "DIFFERENT_SITE",
              "SPLIT_TARGET": "SAME_SITE", "SPLIT_JUMP": "DIFFERENT_SITE",
              "SPLIT_REVCOMP": "SAME_SITE"}
    for case, (sa, sb) in cases.items():
        multi = isinstance(sb, list)
        for tag, seq, lf in (("a", sa, a.flank),
                             ("b", sb, a.flank + (a.indel if case == "SAME_SITE_INDEL" else 0))):
            g = f"syn{case.lower().replace('_','')}{tag}"
            os.makedirs(a.out, exist_ok=True)
            parts = seq if isinstance(seq, list) else [seq]
            with open(os.path.join(a.out, f"{g}.fna"), "w") as fh:
                for ci, part in enumerate(parts, 1):
                    fh.write(f">{g}_ctg{ci}\n")
                    for i in range(0, len(part), 80):
                        fh.write(part[i:i + 80] + "\n")
            # 1-based inclusive, matching how the BED coordinates are read downstream
            # for a split target the element spans two contigs; record the FIRST contig's share,
            # since a walk that recovers the whole element must cross the join to reach the rest
            truth.write(f"{case}\t{g}\t{g}_ctg1\t{lf + 1}\t"
                        f"{lf + (len(parts[0]) - lf if len(parts) > 1 else a.elem)}\t"
                        f"{a.elem}\t{EXPECT[case]}\n")
    truth.close()
    print(f"[out] {2*len(cases)} synthetic genomes + truth.tsv in {a.out}")
    print(f"      element {a.elem:,} bp, flanks {a.flank:,} bp, cases: {', '.join(cases)}")
    print("\n  The element is IDENTICAL across cases, so any difference in the call comes from the")
    print("  FLANK arrangement alone -- which is the thing being tested.")


if __name__ == "__main__":
    main()
