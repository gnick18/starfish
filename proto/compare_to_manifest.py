#!/usr/bin/env python3
"""Compare `starfish relocate` boundaries against the existing element calls.

This is NOT a gold-standard check, and reading it as one would invert its meaning. The existing
calls come from the k-mer flank route, whose predicted edges were measured to sit ~4.7 kb
(captain side) and ~7.2 kb (far side) INSIDE the true element -- that is the defect relocate was
built to remove. So the manifest is a systematically SHORT reference, not a correct one.

Which makes the informative statistic a signed one. If relocate is working:

    relocate's boundaries should sit systematically OUTSIDE the manifest's, and by roughly the
    known contamination depth.

Agreement to the base pair would actually be the bad outcome -- it would mean relocate had
inherited the same error. A signed offset near zero says the two methods agree; a signed offset
near +4.7/+7.2 kb says relocate independently recovered sequence the k-mer route was cutting off.

Usage: compare_to_manifest.py <relocate.bed> <manifest.tsv> [--max-gap 50000]
"""
import argparse
import csv
import statistics as st
import sys


def read_relocate(path):
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            out.append({"contig": f[0], "begin": int(f[1]), "end": int(f[2]),
                        "captain": f[3], "strand": f[5],
                        "support": int(f[7].split("SUPPORT=")[1].split(";")[0]) if len(f) > 7 else 1})
    return out


def read_manifest(path):
    rows = []
    with open(path) as fh:
        for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"):
            rows.append({"element_id": r["element_id"], "ome": r["ome"], "contig": r["contig"],
                         "begin": int(r["start"]), "end": int(r["end"]),
                         "strand": r.get("captain_strand", "+")})
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("relocate")
    ap.add_argument("manifest")
    ap.add_argument("--max-gap", type=int, default=50000,
                    help="max bp between a relocate call and a manifest element for the two to be "
                         "considered the same locus")
    a = ap.parse_args()

    rel = read_relocate(a.relocate)
    man = read_manifest(a.manifest)
    by_contig = {}
    for m in man:
        by_contig.setdefault(m["contig"], []).append(m)

    print(f"[in] {len(rel)} relocate boundaries, {len(man)} manifest elements")

    matched, unmatched = [], []
    for r in rel:
        cands = by_contig.get(r["contig"], [])
        best, bestd = None, None
        for m in cands:
            # overlap or near-miss on the same contig
            d = max(0, max(r["begin"], m["begin"]) - min(r["end"], m["end"]))
            if bestd is None or d < bestd:
                best, bestd = m, d
        if best is not None and bestd <= a.max_gap:
            matched.append((r, best, bestd))
        else:
            unmatched.append(r)

    print(f"[match] {len(matched)} relocate calls fall on a manifest element "
          f"(within {a.max_gap:,}bp); {len(unmatched)} do not")
    if not matched:
        print("\nNo overlap. Either the two runs cover different captains, or the coordinates are "
              "on different contig-naming conventions -- check before concluding anything.")
        return

    # Signed offsets. POSITIVE means relocate placed the boundary OUTSIDE the manifest's, i.e.
    # called a larger element. That is the direction the contamination measurement predicts.
    out_lo = [m["begin"] - r["begin"] for r, m, _ in matched]
    out_hi = [r["end"] - m["end"] for r, m, _ in matched]
    spans_r = [r["end"] - r["begin"] + 1 for r, _, _ in matched]
    spans_m = [m["end"] - m["begin"] + 1 for _, m, _ in matched]

    def line(label, xs):
        xs = sorted(xs)
        print(f"  {label:34} median {st.median(xs):>+9,.0f}   mean {st.mean(xs):>+9,.0f}   "
              f"n_outside {sum(1 for x in xs if x > 0):>3}/{len(xs)}")

    print("\n=== SIGNED OFFSET, relocate vs manifest (positive = relocate called a LARGER element) ===")
    line("lower edge", out_lo)
    line("upper edge", out_hi)
    print(f"\n  median span  relocate {st.median(spans_r):>10,.0f} bp"
          f"     manifest {st.median(spans_m):>10,.0f} bp")

    both = [a_ + b_ for a_, b_ in zip(out_lo, out_hi)]
    med = st.median(both)
    print(f"  median total extra sequence recovered: {med:+,.0f} bp")
    print("\nInterpretation. The k-mer route's predicted edges were measured to sit 4.7kb "
          "(captain side)\nand 7.2kb (far side) inside the true element, ~11.9kb total. A median "
          "near that value is\nindependent confirmation from a method that shares none of its "
          "machinery. A median near zero\nmeans the two agree -- which, given the manifest is "
          "known to be short, would mean relocate\ninherited the same error rather than that both "
          "are right.")


if __name__ == "__main__":
    sys.exit(main())
