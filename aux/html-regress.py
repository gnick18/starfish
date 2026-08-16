#!/usr/bin/env python3
"""Render the standing fixture and assert the invariants the panels are supposed to hold.

  html-regress.py --stats vsinsert_out/*.relocate.stats [--gff master_starfish.tsv] [--hapdb ...]

WHY THIS EXISTS. `PARTIAL_COPY` shipped for days drawn in UNMEASURED grey -- which under
relocate-html's own "fill means measured" rule renders a MADE CALL as an absence. Nothing caught
it because every test ran against the gold bundle, whose call census lacks that category. A
renderer exercised only on data missing a category cannot discover it mishandles that category.

So the fixture is chosen for CATEGORY COVERAGE, not size: vsinsert_out carries six call types
(SAME_SITE, UNSCORABLE, DIFFERENT_SITE, ONE_SIDED, PARTIAL_COPY, DIFFERENT_SITE_WEAK), 307
captains, and captains with up to 7 target loci. The gold bundle has fewer of all three.

WHAT IT ASSERTS, and each is a bug that has actually occurred here:

  1. EVERY CALL TYPE IN THE INPUT HAS A COLOUR. The PARTIAL_COPY bug. A call rendered achromatic
     is indistinguishable from an unmeasured comparison, which inverts the page's core contract.
  2. NO LEFTOVER FORMAT SPECIFIER in the emitted HTML. Three `%%` have shipped to pages here,
     always in strings written beside formatted ones -- and always invisible in the source.
  3. NOTHING DRAWN OUTSIDE ITS viewBox. Clipped labels are invisible at render and permanent in
     the output.
  4. EVERY FILTER STATES ITS DENOMINATOR. A filter that hides rows without saying how many turns a
     tool that reports its coverage into one that appears to succeed at everything.
  5. ABSENT OPTIONAL INPUTS ARE NAMED. A missing --gff must read as a missing input, never as a
     locus with no genes.

It asserts NOTHING about the biology. Every check here is about whether the page misrepresents its
own input, which is the only thing a renderer can be wrong about on its own.
"""
import argparse
import glob
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))


def call_types(paths):
    seen = set()
    for p in paths:
        with open(p) as fh:
            hdr = fh.readline().lstrip("#").rstrip("\n").split("\t")
            if "elementCall" not in hdr:
                continue
            i = hdr.index("elementCall")
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) > i and f[i]:
                    seen.add(f[i])
    return seen


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stats", nargs="+", required=True)
    ap.add_argument("--gff", default=None)
    ap.add_argument("--hapdb", default=None)
    ap.add_argument("--insert", default=None)
    a = ap.parse_args()

    paths = [p for pat in a.stats for p in sorted(glob.glob(pat))] or a.stats
    paths = [p for p in paths if os.path.exists(p)]
    if not paths:
        sys.exit("FATAL: no stats files matched. An empty fixture passes every check, which is "
                 "the failure this script exists to prevent.")

    # merge, keeping one header
    merged = tempfile.NamedTemporaryFile("w", suffix=".relocate.stats", delete=False)
    hdr_written = False
    nrows = 0
    for p in paths:
        with open(p) as fh:
            for line in fh:
                if line.startswith("#"):
                    if not hdr_written:
                        merged.write(line)
                        hdr_written = True
                    continue
                merged.write(line)
                nrows += 1
    merged.close()

    types = call_types(paths)
    out = tempfile.mktemp(suffix=".html")
    cmd = [sys.executable, os.path.join(HERE, "relocate-html.py"), merged.name, "-o", out]
    for flag, val in (("--gff", a.gff), ("--hapdb", a.hapdb), ("--insert", a.insert)):
        if val:
            cmd += [flag, val]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0 or not os.path.exists(out):
        sys.exit("FATAL: render failed\n" + r.stderr[-800:])
    h = open(out).read()

    print("fixture: %s file(s), %s rows, %d call type(s): %s"
          % (len(paths), format(nrows, ","), len(types), ", ".join(sorted(types))))
    print("page:    %.2f MB" % (len(h) / 1e6))
    fails = []

    # 1. every call type carries a colour of its own
    sys.path.insert(0, HERE)
    import importlib.util
    spec = importlib.util.spec_from_file_location("rh", os.path.join(HERE, "relocate-html.py"))
    rh = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rh)
    uncoloured = sorted(t for t in types
                        if t not in rh.CALL_COLOUR and t not in ("UNSCORABLE", "", "."))
    if uncoloured:
        fails.append("call type(s) with NO colour, so they render as UNMEASURED and read as "
                     "'nothing was measured here': " + ", ".join(uncoloured))

    # 2. leftover format specifiers
    bad = re.findall(r"%[sdfr]\b|%\.\d+f|[^%]%%[^%]", h)
    if bad:
        fails.append("leftover format specifier(s) in the emitted page: %s"
                     % ", ".join(sorted(set(bad))[:5]))

    # 3. geometry
    try:
        import figstyle  # noqa
        if not figstyle.check_svg_bounds(out):
            fails.append("element(s) drawn outside their viewBox")
    except ImportError:
        print("  note: figstyle not importable here; viewBox check SKIPPED (not passed)")

    # 4. filters state their denominator
    if "data-call" in h and "fCount" not in h:
        fails.append("filterable rows present but no denominator readout element")

    # 5. absent optional inputs are named rather than silent
    if not a.gff and "No gene models supplied" not in h:
        fails.append("--gff absent but the page does not say so; an empty gene track reads as a "
                     "locus with no genes")
    if not a.hapdb and "No reference database supplied" not in h:
        fails.append("--hapdb absent but the page does not say so; silence reads as 'novel'")

    print()
    if fails:
        for f in fails:
            print("  FAIL  %s" % f)
        sys.exit(1)
    print("  all checks passed (%d call types exercised)" % len(types))


if __name__ == "__main__":
    main()
