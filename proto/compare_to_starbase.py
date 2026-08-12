#!/usr/bin/env python3
"""GATING TEST: does `starfish relocate` recover StarBase's boundaries, and how closely?

This is the real validation, and unlike the manifest comparison it has a genuine gold standard:
`dr_positive.bed` holds StarBase ships whose boundaries are supported by an empty site -- an
INDEPENDENT line of evidence that shares no machinery with the synteny-breakpoint walk.

=== WHY MATCH ON THE CAPTAIN, NOT ON COORDINATE OVERLAP ===

Both sets are captain-anchored, and dr_positive records captain_start/captain_end. Matching on the
captain is an exact join; matching on element overlap would let a large relocate call absorb a
small StarBase element that happens to fall inside it and score that as agreement. The captain
join asks the right question: given the SAME captain, do the two methods put the edges in the
same place?

=== THE TWO NUMBERS, AND WHY BOTH ARE NEEDED ===

    recovery   of StarBase elements whose captain we also called, how many did we place at all
    accuracy   for those, how far apart are the edges in base pairs

Recovery without accuracy is a set that finds things and mislocates them. Accuracy without
recovery is a method that is precise on the handful it happens to catch. A reference database
needs both, and they fail independently.

Elements whose captain relocate never evaluated are reported SEPARATELY and are not counted as
misses -- not attempting a test is not failing it.

Usage: compare_to_starbase.py <relocate.stats> <dr_positive.bed> [--slop 2000]
"""
import argparse
import collections
import csv
import statistics as st


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stats")
    ap.add_argument("dr")
    ap.add_argument("--slop", type=int, default=2000,
                    help="bp tolerance when matching a relocate captain to a StarBase captain")
    ap.add_argument("--calls", default="DIFFERENT_SITE,DIFFERENT_SITE_WEAK",
                    help="which elementCall values count as a boundary")
    ap.add_argument("--maxlen", type=int, default=800000,
                    help="the --length ceiling relocate was RUN with. StarBase elements above it "
                         "are uncallable BY CONSTRUCTION and are reported separately rather than "
                         "counted as inaccuracy")
    a = ap.parse_args()
    want = set(a.calls.split(","))

    dr = []
    with open(a.dr) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                dr.append({"ome": r["ome"], "contig": r["contig"],
                           "eb": int(r["element_start"]), "ee": int(r["element_end"]),
                           "cb": int(r["captain_start"]), "ce": int(r["captain_end"]),
                           "family": r.get("family", "")})
            except (ValueError, KeyError):
                continue

    rows = []
    with open(a.stats) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rows.append({k.lstrip("#"): v for k, v in r.items()})

    # relocate is one row per (captain, target); collapse to the best boundary per captain
    per_cap = {}
    evaluated = set()
    for r in rows:
        key = (r["srcContig"], int(r["srcBegin"]), int(r["srcEnd"]))
        evaluated.add(r["srcContig"])
        if r["elementCall"] not in want:
            continue
        cap = r["captainID"]
        cur = per_cap.get(cap)
        # prefer a strong call, then the one refined on both edges, then the longest support
        rank = (r["elementCall"] == "DIFFERENT_SITE",
                r.get("refinedL") == "1" and r.get("refinedR") == "1",
                int(r.get("nColinearL", 0)) + int(r.get("nColinearR", 0)))
        if cur is None or rank > cur[0]:
            per_cap[cap] = (rank, r)
    print(f"[in] {len(rows):,} relocate rows, {len(per_cap):,} captains with a boundary call "
          f"({a.calls})")
    print(f"[in] {len(dr):,} StarBase elements\n")

    # index relocate boundaries by contig for the captain join
    by_contig = collections.defaultdict(list)
    for cap, (_, r) in per_cap.items():
        by_contig[r["srcContig"]].append(r)

    matched, no_call, not_evaluated = [], [], []
    for d in dr:
        cands = by_contig.get(d["contig"], [])
        hit = None
        for r in cands:
            # does this relocate call's captain sit where StarBase's captain sits?
            b, e = int(r["srcBegin"]), int(r["srcEnd"])
            if b - a.slop <= d["cb"] and d["ce"] <= e + a.slop:
                hit = r
                break
        if hit:
            matched.append((d, hit))
        elif d["contig"] in evaluated:
            no_call.append(d)
        else:
            not_evaluated.append(d)

    n = len(dr)
    print(f"=== RECOVERY ===")
    print(f"  StarBase elements on a contig relocate evaluated : {n - len(not_evaluated):>5} / {n}")
    print(f"    relocate placed a boundary there               : {len(matched):>5}")
    print(f"    relocate evaluated it and made no call         : {len(no_call):>5}")
    print(f"  never evaluated (captain not in the run)         : {len(not_evaluated):>5}"
          f"   <- NOT a miss")

    if not matched:
        print("\nNo captain-level matches. Before concluding anything, check that the two files "
              "use the\nsame contig naming and that the run covered these genomes at all.")
        return

    lo = [m[1] and int(m[1]["srcBegin"]) - m[0]["eb"] for m in matched]
    hi = [int(m[1]["srcEnd"]) - m[0]["ee"] for m in matched]
    tot = [abs(x) + abs(y) for x, y in zip(lo, hi)]
    # Elements larger than the --length ceiling could not be called at their true size no matter
    # how well the method works. Counting them as inaccuracy measures the parameter, not the tool.
    callable_ = [m for m in matched if (m[0]["ee"] - m[0]["eb"] + 1) <= a.maxlen]
    over = len(matched) - len(callable_)
    if over:
        print(f"\n  {over} of {len(matched)} matched elements EXCEED the --length ceiling "
              f"({a.maxlen:,} bp)\n  and are excluded from accuracy: uncallable by construction, "
              f"not a boundary error.")

    def stats(ms, label):
        if not ms:
            return
        # SCORE ONLY MEASURED EDGES. Where a walk found no co-linear chunk, relocate falls back to
        # the captain's own coordinate -- and the captain sits AT an element edge by construction
        # (measured here: capPos 0.90-0.96 or 0.01-0.04, i.e. always at one end). So an unmeasured
        # edge scores as near-perfect for a reason that has nothing to do with boundary detection.
        # Including them measures where the captain is, not what the method found.
        l = [int(m[1]["srcBegin"]) - m[0]["eb"] for m in ms if m[1].get("measuredL") == "1"]
        h = [int(m[1]["srcEnd"]) - m[0]["ee"] for m in ms if m[1].get("measuredR") == "1"]
        both = [m for m in ms if m[1].get("measuredL") == "1" and m[1].get("measuredR") == "1"]
        t = [abs(int(m[1]["srcBegin"]) - m[0]["eb"]) + abs(int(m[1]["srcEnd"]) - m[0]["ee"])
             for m in both]
        nun = len(ms) - len(both)
        if nun:
            print(f"\n  {nun} of {len(ms)} matched calls have an UNMEASURED edge (captain-floor "
                  f"fallback)\n  and are excluded from the two-edge total.")
        if not l or not h or not t:
            print(f"\n=== ACCURACY {label}: no fully-measured calls to score ===")
            return
        # GROUP BY BIOLOGY, NOT BY CONTIG ORIENTATION. The captain sits at one END of its element,
        # so "lower" and "upper" mix the captain-PROXIMAL edge of some elements with the DISTAL
        # edge of others. Those two behave completely differently -- proximal is near-exact,
        # distal is where the error lives -- and pooling them turns a systematic pattern into
        # noise. Measured on the Fusarium fixture: by contig orientation, lower -308 / upper
        # +38,523 with 0/7 within 5 kb; by proximal/distal, +392 and -1,819 with 5/9 and 4/9.
        prox, dist = [], []
        for m in ms:
            d, r = m
            span = max(d["ee"] - d["eb"], 1)
            at_low = (d["cb"] - d["eb"]) / span < 0.5
            lo_err = int(r["srcBegin"]) - d["eb"] if r.get("measuredL") == "1" else None
            hi_err = int(r["srcEnd"]) - d["ee"] if r.get("measuredR") == "1" else None
            p_err, d_err = (lo_err, hi_err) if at_low else (hi_err, lo_err)
            if p_err is not None:
                prox.append(p_err)
            if d_err is not None:
                dist.append(d_err)
        print(f"\n=== ACCURACY {label} -- BY POSITION RELATIVE TO THE CAPTAIN ===")
        for lab, xs in (("captain-PROXIMAL", prox), ("DISTAL", dist)):
            if not xs:
                continue
            print(f"  {lab:18} n={len(xs):>3}  median {st.median(xs):>+9,.0f}   "
                  f"|err|<2kb {sum(1 for v in xs if abs(v) < 2000)}/{len(xs)}   "
                  f"|err|<5kb {sum(1 for v in xs if abs(v) < 5000)}/{len(xs)}")
        print(f"\n  (contig-oriented view, kept only for comparison with older runs)")
        for lab, xs in (("lower edge", l), ("upper edge", h)):
            print(f"  {lab:12} median {st.median(xs):>+9,.0f}   mean {st.mean(xs):>+9,.0f}   "
                  f"|err|<5kb {sum(1 for v in xs if abs(v) < 5000)}/{len(xs)}")
        print(f"  {'TOTAL |err|':12} median {st.median(t):>9,.0f}   mean {st.mean(t):>9,.0f}   "
              f"<10kb {sum(1 for v in t if v < 10000)}/{len(t)}")
        if len(t) > 2 and st.mean(t) > 3 * st.median(t):
            print("  NOTE mean >> median: the error is concentrated in a few cases rather than "
                  "spread.\n       Report the median WITH the failure class named -- a caller that "
                  "is accurate on most\n       elements and fails on one size class is a different "
                  "object from a uniformly poor one.")

    stats(callable_, "(within the length ceiling)")

    # break down by element size, so a failure CLASS can be named rather than averaged away
    bands = [(0, 30000, "<30kb"), (30000, 100000, "30-100kb"),
             (100000, 300000, "100-300kb"), (300000, 10**9, ">300kb")]
    print(f"\n=== ACCURACY BY ELEMENT SIZE ===\n  {'band':12}{'n':>4}{'median |err|':>14}"
          f"{'<10kb':>8}")
    for b0, b1, lab in bands:
        ms = [m for m in matched if b0 <= (m[0]["ee"] - m[0]["eb"] + 1) < b1]
        if not ms:
            continue
        t = [abs(int(m[1]["srcBegin"]) - m[0]["eb"]) + abs(int(m[1]["srcEnd"]) - m[0]["ee"])
             for m in ms]
        print(f"  {lab:12}{len(ms):>4}{st.median(t):>14,.0f}"
              f"{sum(1 for v in t if v < 10000):>5}/{len(t)}")
    rs = [int(m[1]["srcEnd"]) - int(m[1]["srcBegin"]) + 1 for m in matched]
    ds = [m[0]["ee"] - m[0]["eb"] + 1 for m in matched]
    print(f"\n  median span  relocate {st.median(rs):>9,.0f} bp   StarBase {st.median(ds):>9,.0f} bp")

    strong = [m for m in matched if m[1]["elementCall"] == "DIFFERENT_SITE"]
    if strong and len(strong) < len(matched):
        stot = [abs(int(m[1]["srcBegin"]) - m[0]["eb"]) + abs(int(m[1]["srcEnd"]) - m[0]["ee"])
                for m in strong]
        print(f"\n  restricted to STRONG calls only (n={len(strong)}): "
              f"median |err| {st.median(stot):,.0f} bp")
        print("  If strong calls are more accurate than weak ones, the DIFFERENT_SITE / "
              "DIFFERENT_SITE_WEAK\n  split is doing real work and should be kept in the output.")


if __name__ == "__main__":
    main()
