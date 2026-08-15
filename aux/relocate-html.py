#!/usr/bin/env python3
"""Render a relocate run as ONE self-contained HTML page.

  relocate-html.py <prefix>.relocate.stats [-o out.html] [--truth truth.tsv]

WHY THIS EXISTS. relocate emits 45 tab-separated columns per (captain, target contig) comparison.
That is queryable and unreadable: the question a user actually has -- "where else is this element,
and how much should I believe each call?" -- requires joining rows per captain and weighing six
evidence fields at once. Nothing in starfish renders it; locus-viz, pair-viz and genome-viz all
shell out to R/gggenomes or circos and emit static PNG/SVG of ONE locus.

THE ONE RULE THIS PAGE ENFORCES: **FILL MEANS MEASURED.**

A lane is filled only when measuredL AND measuredR. UNSCORABLE draws achromatic and unfilled. An
open edge -- CO_LINEAR, ONE_SIDED, or a side whose flank window was truncated -- gets a fading
chevron and NO terminal tick, so an unmeasured edge is structurally incapable of looking like a
boundary. This matters because 60.1% of the production corpus is UNSCORABLE and ONE_SIDED's open
coordinate is not a boundary claim: a page that drew them like calls would misrepresent the
majority of the data.

Colour is never the sole carrier. The palette is lifted unchanged from aux/relocate-gne-plot.py,
whose header records that it was checked with the dataviz skill's validate_palette.js (lightness
band PASS, chroma floor PASS, CVD separation worst adjacent dE 9.1 protan) and that two slots WARN
on contrast against a light surface -- which obligates visible labels. Every lane therefore carries
its call as text, and the legend is always present.

READS BY COLUMN NAME, NEVER BY POSITION. The stats layout has had six widths (20/26/27/29/32/41/45)
and a mid-record insert once put elementCall onto sideCallR -- same vocabulary, so a positional read
produced wrong values with no exception. This script resolves every column from the file's own
header and fails loudly if one it needs is missing.
"""
import argparse
import html
import json
import math
import os
import sys
from collections import Counter, defaultdict

# Slots 1-4 of the validated relocate palette, identical to aux/relocate-gne-plot.py.
CALL_COLOUR = {
    "DIFFERENT_SITE":      "#2a78d6",
    "DIFFERENT_SITE_WEAK": "#eb6834",
    "ONE_SIDED":           "#1baf7a",
    "SAME_SITE":           "#eda100",
    "CO_LINEAR":           "#eda100",
}
UNMEASURED = "#b8b6b0"          # achromatic: nothing was measured here
INK, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#e6e5e0", "#fcfcfb"
CAPTAIN = "#ff0000"             # locus-viz uses red for the captain, twice; match it

TIER_ORDER = ["GOLD", "PROVISIONAL", "REPORT_ONLY", "NEGATIVE", "NOT_A_CALL"]
REQUIRED = ["captainID", "srcGenome", "srcContig", "srcBegin", "srcEnd",
            "tgtGenome", "tgtContig", "tgtBegin", "tgtEnd", "siteCall", "elementCall",
            "measuredL", "measuredR", "sharedSpan", "warnings"]


def read_stats(path):
    """Header-derived. Fails closed naming the missing column."""
    rows, hdr = [], None
    op = open(path)
    for line in op:
        f = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            hdr = [x.lstrip("#") for x in f]
            continue
        if hdr is None:
            sys.exit("FATAL: %s has no '#' header line; refusing to guess a layout that has had "
                     "six different widths." % path)
        rows.append(dict(zip(hdr, f)))
    if hdr is None:
        sys.exit("FATAL: %s contained no header at all" % path)
    missing = [c for c in REQUIRED if c not in hdr]
    if missing:
        sys.exit("FATAL: %s is missing required column(s): %s\nHeader has %d columns: %s"
                 % (path, ", ".join(missing), len(hdr), ", ".join(hdr)))
    return rows, hdr


def num(v, default=0):
    try:
        return int(float(v))
    except (TypeError, ValueError):
        return default


def lane_svg(r, x0, span_lo, span_hi, width=560, height=26):
    """One comparison, drawn honestly.

    measured -> filled bar with terminal ticks.  unmeasured -> hollow, achromatic, chevron ends.
    """
    call = r.get("elementCall") or r.get("siteCall") or "UNSCORABLE"
    mL, mR = num(r.get("measuredL")), num(r.get("measuredR"))
    measured = bool(mL and mR)
    colour = CALL_COLOUR.get(call, UNMEASURED) if measured else UNMEASURED
    b, e = num(r.get("tgtBegin")), num(r.get("tgtEnd"))
    if e < b:
        b, e = e, b
    rng = max(span_hi - span_lo, 1)
    x = x0 + (b - span_lo) / rng * width
    w = max((e - b) / rng * width, 3)
    parts = []
    if measured:
        parts.append('<rect x="%.1f" y="7" width="%.1f" height="12" rx="3" fill="%s" '
                     'fill-opacity="0.85" stroke="%s" stroke-width="1"/>' % (x, w, colour, colour))
        # terminal ticks ONLY on measured edges -- this is the boundary claim
        for tx in (x, x + w):
            parts.append('<rect x="%.1f" y="3" width="1.6" height="20" fill="%s"/>' % (tx, colour))
    else:
        parts.append('<rect x="%.1f" y="7" width="%.1f" height="12" rx="3" fill="none" '
                     'stroke="%s" stroke-width="1" stroke-dasharray="3 3"/>' % (x, w, UNMEASURED))
    # a side that was NOT measured gets a fading chevron and no tick
    if not mL:
        parts.append('<path d="M%.1f 13 l7 -6 M%.1f 13 l7 6" stroke="%s" stroke-width="1.4" '
                     'fill="none" opacity="0.55"/>' % (x - 9, x - 9, UNMEASURED))
    if not mR:
        parts.append('<path d="M%.1f 13 l-7 -6 M%.1f 13 l-7 6" stroke="%s" stroke-width="1.4" '
                     'fill="none" opacity="0.55"/>' % (x + w + 9, x + w + 9, UNMEASURED))
    return "".join(parts)


def evidence_bits(r):
    """The strength of a call, as short text. Divergence between ewBlock and elsewhere is the
    signature of scatter: many chunks hitting many PLACES is a repeat, not a relocated block."""
    out = []
    for side in ("L", "R"):
        ew, el = r.get("ewBlock" + side), r.get("elsewhere" + side)
        if ew not in (None, "") and el not in (None, ""):
            out.append("%s block %s/%s" % (side, ew, el))
    for side in ("L", "R"):
        fa = num(r.get("flankAln" + side), -1)
        if fa >= 0:
            out.append("%s flank %s bp" % (side, fa))
    hc = num(r.get("hopContinuesBpL")) + num(r.get("hopContinuesBpR"))
    if hc:
        cg = max(num(r.get("hopContigsL")), num(r.get("hopContigsR")))
        out.append("continues %s bp on %s contig%s" % (hc, cg or 1, "" if (cg or 1) == 1 else "s"))
    ic = r.get("intCov")
    if ic not in (None, "", "."):
        out.append("intCov %s" % ic)
    return out


def fnum(v, default=None):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def panel_locations(rows, by_cap):
    """PANEL 2 -- "where else is this element, across the target database?"

    Aggregated per SOURCE GENOME rather than per captain, because that is the question a user with
    a new assembly actually asks. The per-captain lanes below answer "what happened in each
    comparison"; this answers "what did my genome's elements turn out to be".

    ONLY BOUNDARY-CLAIMING CALLS ARE COUNTED AS LOCATIONS. A SAME_SITE call is not another
    location, and an UNSCORABLE is not a location that was searched and not found -- it is a
    question that was never answered. All three are shown separately, because collapsing them
    yields a "found in N places" number that silently includes places nothing was established.
    """
    P = []
    A = P.append
    src = defaultdict(list)
    for r in rows:
        src[r.get("srcGenome", "?")].append(r)
    A('<div class="panel"><h2>Where else is this element? &mdash; per query genome</h2>')
    A('<table class="loc"><tr><th>query genome</th><th>captains</th>'
      '<th>distinct target loci claimed</th><th>same site</th><th>not established</th></tr>')
    for g, rs in sorted(src.items(), key=lambda kv: -len(kv[1])):
        caps = {r["captainID"] for r in rs}
        elsewhere, same, unres = set(), 0, 0
        for r in rs:
            call = r.get("elementCall") or r.get("siteCall") or ""
            if call in ("DIFFERENT_SITE", "DIFFERENT_SITE_WEAK"):
                elsewhere.add((r["tgtGenome"], r["tgtContig"], r.get("tgtBegin")))
            elif call in ("SAME_SITE", "CO_LINEAR"):
                same += 1
            else:
                unres += 1
        A('<tr><td class="mono">%s</td><td>%d</td><td><b>%d</b></td><td>%d</td>'
          '<td class="dim">%d</td></tr>'
          % (html.escape(g), len(caps), len(elsewhere), same, unres))
    A('</table>')
    A('<p class="note"><b>&ldquo;Distinct target loci claimed&rdquo; counts only DIFFERENT_SITE '
      'and DIFFERENT_SITE_WEAK</b> &mdash; calls that actually claim a boundary somewhere else. '
      'SAME_SITE is not another location. <b>&ldquo;Not established&rdquo; is not a negative '
      'result</b>: it is comparisons where no boundary was resolved, and it is kept in its own '
      'column so a location count can never absorb it.</p></div>')
    return "".join(P)


def panel_flanks(rows):
    """PANEL 3 -- where do the flanks diverge, and is the divergence trustworthy?

    Grant's spec asked for "all the regions where the flanks diverge". The measurement is
    flankPid, and IT CANNOT BE READ ALONE: 100% identity over a 429 bp alignment and 100% over
    12 kb are different evidence entirely. So this plots identity AGAINST alignment length, and
    shades the region where the alignment is too short for the identity to mean anything.

    That pairing is not decorative. A real bug was found by exactly this shape -- FLANK_ABSENT
    declared on sides whose flank aligned at 100.000% over 429 bp, i.e. asserting a negative about
    a position the assembly had hidden. Sides in that corner are flagged here by construction.
    """
    pts = []
    for r in rows:
        call = r.get("elementCall") or r.get("siteCall") or "?"
        for side in ("L", "R"):
            pid = fnum(r.get("flankPid" + side))
            aln = fnum(r.get("flankAln" + side))
            if pid is None or aln is None or aln <= 0:
                continue
            pts.append(dict(pid=pid, aln=aln, call=call,
                            side_call=r.get("sideCall" + side, ""),
                            tgt=r.get("tgtGenome", ""), ctg=r.get("tgtContig", ""),
                            cap=r.get("captainID", "")))
    P = []
    A = P.append
    A('<div class="panel"><h2>Flank divergence &mdash; identity against how much aligned</h2>')
    if not pts:
        A('<p class="note"><b>No flank identity in this run.</b> <code>flankPid</code> is absent '
          'or zero on every side, so divergence was not measured &mdash; that is a missing '
          'measurement, not a finding of no divergence. Nothing is drawn.</p></div>')
        return "".join(P)

    W, H, L, B = 620, 250, 52, 34
    amin, amax = min(p["aln"] for p in pts), max(p["aln"] for p in pts)
    lo10 = math.floor(math.log10(max(amin, 1)))
    hi10 = math.ceil(math.log10(max(amax, 10)))
    xs = lambda a: L + (math.log10(max(a, 10 ** lo10)) - lo10) / max(hi10 - lo10, 1) * (W - L - 12)
    pmin = min(90.0, min(p["pid"] for p in pts))
    ys = lambda v: (H - B) - (v - pmin) / max(100.0 - pmin, 1) * (H - B - 12)

    o = ['<rect x="%.1f" y="8" width="%.1f" height="%.1f" fill="%s" fill-opacity="0.30"/>'
         % (L, xs(1000) - L, H - B - 8, UNMEASURED)]
    o.append('<text class="axl" x="%.1f" y="22" fill="%s">alignment too short for identity to '
             'mean much</text>' % (L + 4, MUTED))
    ticks = list(range(int(lo10), int(hi10) + 1))
    for i, e in enumerate(ticks):
        # extreme ticks anchor INWARD: a centred label on the last decade runs past the viewBox,
        # which the figure lane's bounds check catches every time and which reads as a lost axis.
        anc = "start" if i == 0 else "end" if i == len(ticks) - 1 else "middle"
        o.append('<line x1="%.1f" y1="8" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1" '
                 'stroke-dasharray="2 4"/>' % (xs(10 ** e), xs(10 ** e), H - B, GRID))
        o.append('<text class="axl" x="%.1f" y="%.1f" text-anchor="%s" fill="%s">%s</text>'
                 % (xs(10 ** e), H - B + 14, anc, MUTED, format(10 ** e, ",")))
    for v in range(int(pmin), 101, max(1, int((100 - pmin) / 4) or 1)):
        o.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1" '
                 'stroke-dasharray="2 4"/>' % (L, ys(v), W - 12, ys(v), GRID))
        o.append('<text class="axl" x="%.1f" y="%.1f" text-anchor="end" fill="%s">%d%%</text>'
                 % (L - 6, ys(v) + 3.5, MUTED, v))
    suspect = 0
    for p in pts:
        col = CALL_COLOUR.get(p["call"], UNMEASURED)
        bad = p["side_call"].startswith("FLANK_ABSENT") and p["pid"] >= 99.0
        if bad:
            suspect += 1
        o.append('<circle cx="%.1f" cy="%.1f" r="%s" fill="%s" fill-opacity="0.8" stroke="%s" '
                 'stroke-width="%s"><title>%s vs %s %s\nidentity %.3f%% over %s bp\n%s / %s'
                 '</title></circle>'
                 % (xs(p["aln"]), ys(p["pid"]), "5" if bad else "3.4", col,
                    CAPTAIN if bad else col, "2" if bad else "1",
                    html.escape(p["cap"]), html.escape(p["tgt"]), html.escape(p["ctg"]),
                    p["pid"], format(int(p["aln"]), ","), html.escape(p["call"]),
                    html.escape(p["side_call"])))
    o.append('<text class="axl" x="%.1f" y="%.1f" text-anchor="middle" fill="%s">flank alignment '
             'length (bp, log)</text>' % ((L + W) / 2, H - 4, MUTED))
    A('<svg viewBox="0 0 %d %d" width="%d" height="%d" role="img" aria-label="flank identity '
      'against alignment length">%s</svg>' % (W, H, W, H, "".join(o)))
    A('<p class="note"><b>Identity alone is not evidence.</b> A flank at 100%% over a few hundred '
      'bp and one at 100%% over 12 kb are different claims, so the axis is alignment length and '
      'the shaded band is where identity says little. Divergent flanks &mdash; the signal that a '
      'copy sits at a different site &mdash; are the points <i>low</i> on the y axis and <i>far '
      'right</i> on the x axis.</p>')
    if suspect:
        A('<p class="note" style="color:%s"><b>%d side(s) ringed in red: a flank called ABSENT '
          'that nevertheless aligned at &ge;99%%.</b> Absence asserted where the sequence in fact '
          'matches almost perfectly is a contradiction, and it is how a control fixture caught a '
          'real defect &mdash; FLANK_ABSENT being declared after a walk was cut off by an assembly '
          'gap, asserting a negative about a position the assembly had hidden.</p>' % (CAPTAIN, suspect))
    A('</div>')
    return "".join(P)


def build(rows, title, truth_n=None):
    by_cap = defaultdict(list)
    for r in rows:
        by_cap[r["captainID"]].append(r)
    tier_census = Counter(r.get("tier", "?") for r in rows)
    call_census = Counter(r.get("elementCall", "?") for r in rows)
    # the assembly-limit panel: is the tool failing, or is the data?
    edge = sum(1 for r in rows if "contig_edge" in (r.get("warnings") or ""))
    trunc = sum(1 for r in rows if "flank_window_truncated" in (r.get("warnings") or ""))
    join = sum(1 for r in rows if "assembly_join" in (r.get("warnings") or ""))
    n = len(rows) or 1

    P = []
    A = P.append
    A('<h1>%s</h1>' % html.escape(title))
    A('<p class="sub">%d comparisons · %d captains · %d target genomes</p>'
      % (len(rows), len(by_cap), len({r["tgtGenome"] for r in rows})))

    # ---- assembly-limit panel, first, because it answers "should I trust any of this?"
    A('<div class="panel"><h2>Is the tool the limit, or the assembly?</h2><div class="bars">')
    for lab, v, why in (
        ("ran off a contig edge", edge, "no data beyond the break -- not evidence of anything"),
        ("flank window truncated", trunc, "the contig ended inside --flankwin, so a null flank result is untested, not negative"),
        ("element continues past a join", join, "the element is present but split by the assembler"),
    ):
        A('<div class="bar"><div class="lab">%s</div>'
          '<div class="track"><div class="fill" style="width:%.1f%%"></div></div>'
          '<div class="val">%d <span class="pct">%.0f%%</span></div>'
          '<div class="why">%s</div></div>' % (lab, 100.0 * v / n, v, 100.0 * v / n, why))
    A('</div></div>')

    # ---- tier census
    A('<div class="panel"><h2>Confidence tiers</h2><table class="census"><tr>')
    for t in TIER_ORDER:
        c = tier_census.get(t, 0)
        A('<td><div class="tnum">%d</div><div class="tlab">%s</div>'
          '<div class="tpct">%.0f%%</div></td>' % (c, t, 100.0 * c / n))
    A('</tr></table>')
    A('<p class="note">GOLD is the only tier whose two edges both rest on positive evidence. '
      'NOT_A_CALL is the absence of a measurement, never a negative result.</p></div>')

    # ---- legend, always present; colour is never the sole carrier
    A('<div class="panel"><h2>How to read a lane</h2><div class="legend">')
    for k, v in CALL_COLOUR.items():
        A('<span class="key"><i style="background:%s"></i>%s</span>' % (v, k))
    A('<span class="key"><i class="hollow"></i>not measured</span>')
    A('</div><p class="note"><b>Fill means measured.</b> A solid bar with end ticks is a boundary '
      'claim on both sides. A dashed hollow bar was never measured. A chevron marks a side with no '
      'measurement &mdash; it deliberately has no terminal tick, so an open edge cannot be mistaken '
      'for a called one.</p></div>')

    A(panel_locations(rows, by_cap))
    A(panel_flanks(rows))

    # ---- per captain
    A('<div class="panel"><h2>Per captain &mdash; every distinct locus, never a merged summary</h2>')
    order = sorted(by_cap.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    for cap, rs in order:
        genomes = {r["tgtGenome"] for r in rs}
        best = "NOT_A_CALL"
        for t in TIER_ORDER:
            if any(r.get("tier") == t for r in rs):
                best = t
                break
        A('<div class="cap"><div class="caphead"><span class="capid">%s</span>'
          '<span class="pill %s">%s</span>'
          '<span class="meta">%d comparison%s across %d target genome%s</span></div>'
          % (html.escape(cap), best.lower(), best, len(rs), "" if len(rs) == 1 else "s",
             len(genomes), "" if len(genomes) == 1 else "s"))
        lo = min(num(r["tgtBegin"]) for r in rs)
        hi = max(num(r["tgtEnd"]) for r in rs)
        for r in rs:
            call = r.get("elementCall") or r.get("siteCall")
            bits = evidence_bits(r)
            ur = r.get("unresolvedReason", ".")
            A('<div class="lane"><div class="who">%s<span class="ctg">%s</span></div>'
              '<svg viewBox="0 0 600 26" width="600" height="26" role="img" '
              'aria-label="%s on %s, %s">%s</svg>'
              '<div class="call">%s</div></div>'
              % (html.escape(r["tgtGenome"]), html.escape(r["tgtContig"]),
                 html.escape(call or ""), html.escape(r["tgtGenome"]),
                 "measured both sides" if num(r.get("measuredL")) and num(r.get("measuredR"))
                 else "not fully measured",
                 lane_svg(r, 12, lo, hi), html.escape(call or "")))
            if bits or (ur and ur != "."):
                extra = " · ".join(bits)
                if ur and ur != ".":
                    extra += (" · " if extra else "") + "open: %s" % ur
                A('<div class="ev">%s</div>' % html.escape(extra))
        A('</div>')
    A('</div>')
    if truth_n:
        A('<p class="note">%d curated boundaries were supplied for scoring; this page renders '
          'calls only and does not itself grade them.</p>' % truth_n)
    return "\n".join(P)


CSS = """
:root{color-scheme:light dark}
*{box-sizing:border-box}
body{margin:0;padding:28px;background:%(surface)s;color:%(ink)s;
 font:14px/1.5 ui-sans-serif,-apple-system,"Segoe UI",Roboto,sans-serif}
h1{font-size:20px;margin:0 0 4px}
h2{font-size:13px;text-transform:uppercase;letter-spacing:.06em;color:%(muted)s;margin:0 0 12px}
.sub{color:%(muted)s;margin:0 0 20px}
.panel{border:1px solid %(grid)s;border-radius:8px;padding:16px;margin:0 0 18px;overflow-x:auto}
.note{color:%(muted)s;font-size:12.5px;margin:10px 0 0}
.bars{display:flex;flex-direction:column;gap:10px}
.bar{display:grid;grid-template-columns:190px 1fr 92px;gap:10px;align-items:center}
.bar .lab{font-size:12.5px}
.bar .track{background:%(grid)s;height:9px;border-radius:5px;overflow:hidden}
.bar .fill{background:%(muted)s;height:100%%}
.bar .val{font-variant-numeric:tabular-nums;font-size:12.5px}
.bar .pct{color:%(muted)s}
.bar .why{grid-column:1/-1;color:%(muted)s;font-size:11.5px;margin:-4px 0 0}
.census{width:100%%;border-collapse:collapse}
.census td{text-align:center;padding:6px;border-right:1px solid %(grid)s}
.census td:last-child{border-right:0}
.tnum{font-size:22px;font-variant-numeric:tabular-nums}
.tlab{font-size:10.5px;letter-spacing:.05em;color:%(muted)s}
.tpct{font-size:11px;color:%(muted)s}
.legend{display:flex;flex-wrap:wrap;gap:14px}
.key{display:inline-flex;align-items:center;gap:6px;font-size:12px}
.key i{width:13px;height:9px;border-radius:2px;display:inline-block}
.key i.hollow{border:1px dashed %(unmeasured)s;background:none}
.cap{border-top:1px solid %(grid)s;padding:12px 0}
.caphead{display:flex;align-items:center;gap:10px;flex-wrap:wrap;margin-bottom:6px}
.capid{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:12.5px}
.meta{color:%(muted)s;font-size:12px}
.pill{font-size:10.5px;letter-spacing:.05em;padding:2px 7px;border-radius:99px;border:1px solid %(grid)s}
.pill.gold{background:#2a78d6;color:#fff;border-color:#2a78d6}
.pill.provisional{background:#eb6834;color:#fff;border-color:#eb6834}
.pill.report_only{background:#1baf7a;color:#fff;border-color:#1baf7a}
.pill.negative{background:#eda100;color:#241c00;border-color:#eda100}
.pill.not_a_call{background:none;color:%(muted)s}
.lane{display:grid;grid-template-columns:190px 600px 1fr;gap:10px;align-items:center}
.lane .who{font-size:12px;font-family:ui-monospace,Menlo,monospace;overflow:hidden;text-overflow:ellipsis}
.lane .ctg{display:block;color:%(muted)s;font-size:10.5px}
.lane .call{font-size:11.5px;color:%(muted)s}
.ev{grid-column:2/-1;color:%(muted)s;font-size:11px;margin:-2px 0 6px 200px}
.loc{width:100%%;border-collapse:collapse;font-size:12.5px}
.loc th,.loc td{text-align:left;padding:5px 14px 5px 0;border-bottom:1px solid %(grid)s}
.loc th{font-size:10.5px;text-transform:uppercase;letter-spacing:.04em;color:%(muted)s}
.mono{font-family:ui-monospace,SFMono-Regular,Menlo,monospace}
.dim{color:%(muted)s}
.axl{font:10px ui-monospace,SFMono-Regular,Menlo,monospace}
@media (prefers-color-scheme:dark){
 body{background:#141413;color:#f0efec}
 .panel,.cap{border-color:#302f2c}
 .bar .track{background:#302f2c}
 h2,.sub,.note,.meta,.tlab,.tpct,.lane .call,.lane .ctg,.ev,.bar .pct,.bar .why{color:#a3a29d}
}
""" % dict(surface=SURFACE, ink=INK, muted=MUTED, grid=GRID, unmeasured=UNMEASURED)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stats")
    ap.add_argument("-o", "--out", default=None)
    ap.add_argument("--truth", default=None, help="curated boundaries, counted in the footer only")
    a = ap.parse_args()
    rows, hdr = read_stats(a.stats)
    if not rows:
        sys.exit("FATAL: %s has a header but zero data rows. An empty page is not a result -- the "
                 "run produced no comparisons, which is itself the finding." % a.stats)
    truth_n = None
    if a.truth and os.path.exists(a.truth):
        truth_n = sum(1 for l in open(a.truth) if l.strip() and not l.startswith("#"))
    title = os.path.basename(a.stats).replace(".relocate.stats", "")
    body = build(rows, "relocate — %s" % title, truth_n)
    out = a.out or (a.stats.replace(".relocate.stats", "") + ".relocate.html")
    with open(out, "w") as fh:
        fh.write("<!doctype html><html lang=en><head><meta charset=utf-8>"
                 "<meta name=viewport content='width=device-width,initial-scale=1'>"
                 "<title>relocate — %s</title><style>%s</style></head><body>%s</body></html>"
                 % (html.escape(title), CSS, body))
    print("wrote %s  (%d rows, %d columns read by name)" % (out, len(rows), len(hdr)))


if __name__ == "__main__":
    main()
