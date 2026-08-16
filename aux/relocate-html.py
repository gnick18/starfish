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
import re
import sys
from collections import Counter, defaultdict

# Slots 1-4 of the validated relocate palette, identical to aux/relocate-gne-plot.py.
CALL_COLOUR = {
    "DIFFERENT_SITE":      "#2a78d6",
    "DIFFERENT_SITE_WEAK": "#eb6834",
    "ONE_SIDED":           "#1baf7a",
    "SAME_SITE":           "#eda100",
    "CO_LINEAR":           "#eda100",
    # PARTIAL_COPY was MISSING and fell through to UNMEASURED grey -- which under this file's own
    # "fill means measured" rule renders a MADE CALL as "nothing was measured here". Found only by
    # rendering vsinsert_out (885 rows, 6 call types) instead of the gold bundle, which has fewer.
    #
    # Slot 7 violet, borrowed from relocate-gne-plot's span colour. Stated plainly: the validated
    # categorical set is FOUR slots (CVD separation checked at worst adjacent dE 9.1 protan) and
    # this is a fifth, so its separation is NOT covered by that check. It is safe here only because
    # colour is never the sole channel in this file -- every lane carries its call as text and the
    # legend is always present. Do not copy this hue into a figure where colour stands alone.
    "PARTIAL_COPY":        "#4a3aa7",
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
    A('<p class="note"><b>Identity alone is not evidence.</b> A flank at 100% over a few hundred '
      'bp and one at 100% over 12 kb are different claims, so the axis is alignment length and '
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


def read_gff(path):
    """Gene models per contig, from GFF3 or BED. RELOCATE DOES NOT EMIT GENES.

    It is a boundary tool: its outputs are .relocate.stats / .bed / .viz.bed / .viz.list /
    .absent / .captains.{tsv,json}, and not one of them carries a gene. Gene models come from the
    user's own annotation -- the same GFF starfish already requires upstream -- so this is an
    OPTIONAL input and its absence is stated on the page rather than silently drawing empty loci.

    Accepts GFF3 (uses mRNA/gene/CDS rows) or a 4+ column BED.
    """
    g = defaultdict(list)
    if not path or not os.path.exists(path):
        return g

    # master_starfish.tsv is a THIRD shape and the project's only surviving gene-level annotation:
    # ome, contig, start, end, strand, idtag, overlap_gene, target_id, score. Detected by header,
    # not by extension, because it is a .tsv like everything else here. `idtag` is the machinery
    # ROLE (tyr = captain, and the other five idtags), which is strictly better than a bare arrow:
    # the gene's function is what a reader is looking for.
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
    if head[:6] == ["ome", "contig", "start", "end", "strand", "idtag"]:
        with open(path) as fh:
            fh.readline()
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 7:
                    continue
                try:
                    b, e = int(f[2]), int(f[3])
                except ValueError:
                    continue
                # name carries the idtag so the renderer can colour by role without a second table
                g[f[1]].append((b, e, f[4], "%s|%s" % (f[6] or f[1], f[5])))
        for k in g:
            g[k].sort()
        g["__source__"] = "machinery"
        return g

    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 9 and f[2] in ("mRNA", "gene", "CDS"):
                try:
                    b, e = int(f[3]) - 1, int(f[4])
                except ValueError:
                    continue
                m = re.search(r"ID=([^;]+)", f[8])
                g[f[0]].append((b, e, f[6], m.group(1) if m else ""))
            elif len(f) >= 3 and not line.startswith("track"):
                try:
                    b, e = int(f[1]), int(f[2])
                except ValueError:
                    continue
                g[f[0]].append((b, e, f[5] if len(f) > 5 else ".", f[3] if len(f) > 3 else ""))
    for k in g:
        g[k].sort()
    return g


def genes_in(gff, ctg, beg, end):
    if ctg == "__source__":
        return []
    return [x for x in gff.get(ctg, []) if x[1] > beg and x[0] < end]


def arrows(gs, beg, end, x0, w, y, h=9, busco=None):
    """Gene arrows on a locus track -- the antiSMASH shape.

    Arrow POINTS give strand; that is the whole reason to draw arrows rather than boxes, and a
    gene too narrow to show a point is drawn as a box instead of a misleading fake arrowhead.
    """
    o = []
    span = max(end - beg, 1)
    for gb, ge, st, gid in gs:
        a = x0 + w * (max(gb, beg) - beg) / span
        b = x0 + w * (min(ge, end) - beg) / span
        gw = max(b - a, 1.0)
        role = gid.rsplit("|", 1)[1] if "|" in gid else None
        if role == "tyr":
            col = CAPTAIN                      # the captain, in the same red locus-viz uses
        elif role:
            col = CALL_COLOUR["DIFFERENT_SITE"]   # other tracked machinery
        elif busco and gid in busco:
            col = CALL_COLOUR["ONE_SIDED"]
        else:
            col = "#7b8a86"
        tip = min(4.0, gw)
        if gw <= 2.5:
            o.append('<rect x="%.2f" y="%.1f" width="%.2f" height="%d" fill="%s" '
                     'fill-opacity="0.9"><title>%s %s-%s</title></rect>'
                     % (a, y, gw, h, col, html.escape(gid), format(gb, ","), format(ge, ",")))
        elif st == "-":
            o.append('<path d="M%.2f %.1f L%.2f %.1f L%.2f %.1f L%.2f %.1f L%.2f %.1f Z" '
                     'fill="%s" fill-opacity="0.9"><title>%s %s-%s (-)</title></path>'
                     % (a, y + h / 2.0, a + tip, y, b, y, b, y + h, a + tip, y + h, col,
                        html.escape(gid), format(gb, ","), format(ge, ",")))
        else:
            o.append('<path d="M%.2f %.1f L%.2f %.1f L%.2f %.1f L%.2f %.1f L%.2f %.1f Z" '
                     'fill="%s" fill-opacity="0.9"><title>%s %s-%s (+)</title></path>'
                     % (a, y, b - tip, y, b, y + h / 2.0, b - tip, y + h, a, y + h, col,
                        html.escape(gid), format(gb, ","), format(ge, ",")))
    return o


def busco_strip(gs, busco, beg, end, x0, w, y, nbin=48):
    """BUSCO density across the locus, as a bin strip.

    Single-copy orthologues are the conserved-core proxy this project uses; a Starship sitting in
    a BUSCO desert is the signal. Drawn as DENSITY PER BIN with the bin width stated, because a
    density whose window is unstated is not comparable to any other density -- the window a feature
    fills is part mechanical.
    """
    if not busco:
        return []
    span = max(end - beg, 1)
    hits = [0] * nbin
    for gb, ge, st, gid in gs:
        if gid not in busco:
            continue
        i = min(nbin - 1, max(0, int(nbin * ((gb + ge) / 2.0 - beg) / span)))
        hits[i] += 1
    mx = max(hits) or 1
    o = []
    bw = w / float(nbin)
    for i, v in enumerate(hits):
        o.append('<rect x="%.2f" y="%.1f" width="%.2f" height="6" fill="%s" fill-opacity="%.2f">'
                 '<title>%d BUSCO gene(s) in this bin</title></rect>'
                 % (x0 + i * bw, y, bw + 0.4, INK, 0.10 + 0.85 * v / mx, v))
    return o


def read_groups(path):
    """gene id -> group id. Two accepted shapes, because two exist in this project:

      * a 2-column tsv (geneID, groupID) -- e.g. orthogroups, or eggNOG OGs pulled from
        examples/ann/*.emapper.annotations;
      * master_starfish.tsv, where `overlap_gene` is the gene and `target_id` is the HMM reference
        it hit -- genes hitting the same reference are homologous by that criterion.

    THE CRITERION IS RECORDED, NOT ASSUMED. "Same orthogroup" and "same HMM target" are different
    claims of different strength, and a ribbon drawn from either looks identical. The page names
    which one produced it.
    """
    g, kind = {}, None
    if not path or not os.path.exists(path):
        return g, kind
    with open(path) as fh:
        first = fh.readline().rstrip("\n").split("\t")
        cols = {c: i for i, c in enumerate(first)}
        if "overlap_gene" in cols and "target_id" in cols:
            kind = "same HMM reference (master_starfish target_id)"
            gi, ti = cols["overlap_gene"], cols["target_id"]
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) > max(gi, ti) and f[gi] not in ("", "."):
                    g[f[gi]] = f[ti]
        else:
            kind = "same group (2-column table)"
            if len(first) >= 2 and first[0].lower() not in ("gene", "geneid", "#gene"):
                g[first[0]] = first[1]
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 2 and f[0]:
                    g[f[0]] = f[1]
    return g, kind


def ribbons(gsA, begA, endA, yA, gsB, begB, endB, yB, x0, w, groups, minrun=3):
    """Link genes shared between two stacked loci, and shade co-linear RUNS.

    This is the half of the ClusterBlast shape the anatomy panel was missing: the tracks showed
    what the loci ARE, nothing showed what they SHARE. A ribbon is one shared group; a shaded band
    is >= minrun consecutive shared genes in the SAME ORDER on both loci, which is synteny rather
    than mere co-occurrence.

    ORDER IS CHECKED, NOT ASSUMED. Two loci can share every gene and share no synteny -- that is
    precisely the rearrangement case this project cares about, so a run is only shaded when the
    rank order agrees. Shading co-occurrence would erase the distinction it exists to show.
    """
    if not groups:
        return [], 0, 0
    ia = [(i, groups.get(g[3])) for i, g in enumerate(gsA)]
    ib = {groups.get(g[3]): j for j, g in enumerate(gsB) if groups.get(g[3])}
    spanA, spanB = max(endA - begA, 1), max(endB - begB, 1)
    xa = lambda g: x0 + w * ((g[0] + g[1]) / 2.0 - begA) / spanA
    xb = lambda g: x0 + w * ((g[0] + g[1]) / 2.0 - begB) / spanB
    pairs = [(i, ib[gid]) for i, gid in ia if gid and gid in ib]
    o, runs = [], []
    cur = []
    for k, (i, j) in enumerate(pairs):
        if cur and i == cur[-1][0] + 1 and j == cur[-1][1] + 1:
            cur.append((i, j))
        else:
            if len(cur) >= minrun:
                runs.append(cur)
            cur = [(i, j)]
    if len(cur) >= minrun:
        runs.append(cur)
    for run in runs:
        a0, a1 = xa(gsA[run[0][0]]), xa(gsA[run[-1][0]])
        b0, b1 = xb(gsB[run[0][1]]), xb(gsB[run[-1][1]])
        o.append('<path d="M%.1f %.1f L%.1f %.1f L%.1f %.1f L%.1f %.1f Z" fill="%s" '
                 'fill-opacity="0.16"><title>syntenic run: %d consecutive shared genes, same order'
                 '</title></path>' % (a0, yA, a1, yA, b1, yB, b0, yB, CALL_COLOUR["DIFFERENT_SITE"],
                                      len(run)))
    for i, j in pairs:
        o.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="0.9" '
                 'opacity="0.45"><title>%s &harr; %s</title></line>'
                 % (xa(gsA[i]), yA, xb(gsB[j]), yB, MUTED,
                    html.escape(gsA[i][3]), html.escape(gsB[j][3])))
    return o, len(pairs), sum(len(r) for r in runs)


def read_insert(path):
    """starfish insert's .insert.stats -- the empty-site call, keyed by elementCaptainID.

    CAPTAIN-KEYED, so it joins to relocate across a re-boundarying by id. Note what insert does NOT
    emit: a failure channel. It writes .bed and .stats, both success-only, so its denominator is
    unobservable -- 10,237 rows against 41,271 captains corpus-wide, with "no element", "couldn't
    test" and "assembly too fragmented" collapsed into the same silence. Any panel that draws
    insert beside relocate must therefore never present insert's absence as a negative result.
    """
    rows, hdr = {}, None
    if not path or not os.path.exists(path):
        return rows
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            hdr = [x.lstrip("#") for x in f]
            continue
        if hdr is None:
            continue
        d = dict(zip(hdr, f))
        cap = d.get("elementCaptainID")
        if cap:
            rows.setdefault(cap, []).append(d)
    return rows


def panel_signature(rows, ins):
    """THE SIGNATURE PLOT: the two evidence shapes, drawn as the opposites they are.

    insert and relocate are not two measurements of one thing. They are disjoint by construction --
    presence/ABSENCE against presence/PRESENCE -- and their signatures are mirror images:

        insert    flanks SYNTENIC, middle PRESENT vs ABSENT      -> an empty site (+ its TSD)
        relocate  middle SYNTENIC (same element), flanks DIVERGE -> a different site

    Drawing them on one axis would imply a comparison that cannot exist; drawing them in the same
    vocabulary would let insert's silence read as a relocate miss. So each gets its own row, its
    own label, and its own legend, and the contrast is the point rather than a merge.

    This is a SIGNATURE, not the gene-level view: no orthogroups, no arrows. It answers "what shape
    of evidence is this" at a glance, which the orthogroup panel deliberately does not.
    """
    P = []
    A = P.append
    by_cap = defaultdict(list)
    for r in rows:
        by_cap[r["captainID"]].append(r)
    caps = sorted(set(by_cap) | set(ins))
    A('<div class="panel"><h2>Evidence signature &mdash; empty site vs different site</h2>')
    A('<p class="note"><b>insert and relocate are disjoint by construction</b>: presence/ABSENCE '
      'against presence/PRESENCE. An empty site leaves relocate nothing to compare, so these are '
      'mirror shapes, not two attempts at one measurement &mdash; and they are drawn on separate '
      'rows for that reason. <b>insert emits no failure channel</b> (.bed and .stats, both '
      'success-only), so wherever it is silent that silence is unobservable, never a negative '
      'result.</p>')
    A('<div class="legend"><span class="key"><i class="sw" style="background:%s"></i>element '
      '(syntenic middle)</span><span class="key"><i class="sw" style="background:%s"></i>flank, '
      'aligned</span><span class="key"><i class="sw" style="background:%s"></i>empty site + target-'
      'site duplication</span><span class="key"><i class="sw" style="background:%s"></i>flank '
      'diverged</span></div>' % (INK, CALL_COLOUR["SAME_SITE"], CALL_COLOUR["ONE_SIDED"],
                                 CALL_COLOUR["DIFFERENT_SITE_WEAK"]))
    # 860 not 660: the per-row detail line (element/empty/TSD/flank) is long and trailed past a
    # 660 box (AT RISK on the bounds check). Sized for the text, not for the bars.
    W, RH = 860, 30
    drawn = 0
    for cap in caps:
        segs = []
        for d in ins.get(cap, []):
            el = num(d.get("elementLength"))
            fl = num(d.get("totalFlankAlignment"))
            em = num(d.get("emptyLength"))
            segs.append(("insert", d.get("quality", "?"), el, fl, em,
                         d.get("emptySiteSeq", ""), d.get("emptyContigID", "")))
        for r in by_cap.get(cap, []):
            call = r.get("elementCall") or r.get("siteCall") or "?"
            el = max(num(r.get("tgtEnd")) - num(r.get("tgtBegin")), 0)
            aL, aR = fnum(r.get("flankAlnL"), 0) or 0, fnum(r.get("flankAlnR"), 0) or 0
            pL, pR = fnum(r.get("flankPidL")), fnum(r.get("flankPidR"))
            segs.append(("relocate", call, el, aL + aR, 0, "", r.get("tgtGenome", ""), pL, pR))
        if not segs:
            continue
        drawn += 1
        H = 16 + len(segs) * RH
        o, y = [], 8
        mx = max([x[2] + x[3] for x in segs] + [1])
        sc = lambda v: (W - 420) * (v / float(mx))
        for sg in segs:
            kind, lab, el, fl, em = sg[0], sg[1], sg[2], sg[3], sg[4]
            x = 150
            o.append('<text class="who2" x="0" y="%d">%s</text>' % (y + 11, kind))
            o.append('<text class="ctg2" x="0" y="%d">%s</text>' % (y + 21, html.escape(str(lab))))
            fw = max(sc(fl) / 2.0, 2)
            o.append('<rect x="%.1f" y="%d" width="%.1f" height="11" fill="%s" fill-opacity="0.75"/>'
                     % (x, y + 2, fw, CALL_COLOUR["SAME_SITE"]))
            x += fw
            if kind == "insert":
                ew = max(sc(el), 3)
                o.append('<rect x="%.1f" y="%d" width="%.1f" height="11" fill="%s" '
                         'fill-opacity="0.9"><title>element %s bp</title></rect>'
                         % (x, y + 2, ew, INK, format(int(el), ",")))
                o.append('<rect x="%.1f" y="%d" width="6" height="11" fill="%s"><title>empty site '
                         '%s bp, TSD %s</title></rect>'
                         % (x + ew + 5, y + 2, CALL_COLOUR["ONE_SIDED"], format(int(em), ","),
                            html.escape(sg[5] or "-")))
                o.append('<text class="bp" x="%.1f" y="%d">element %s bp &middot; empty %s bp '
                         '&middot; TSD %s &middot; flanks %s bp aligned</text>'
                         % (150, y + 26, format(int(el), ","), format(int(em), ","),
                            html.escape(sg[5] or "-"), format(int(fl), ",")))
                x += ew + 11
            else:
                ew = max(sc(el), 3)
                o.append('<rect x="%.1f" y="%d" width="%.1f" height="11" fill="%s" '
                         'fill-opacity="0.9"><title>element %s bp</title></rect>'
                         % (x, y + 2, ew, INK, format(int(el), ",")))
                x += ew
                pL, pR = sg[7], sg[8]
                div = [p for p in (pL, pR) if p is not None and p < 99.0]
                col = CALL_COLOUR["DIFFERENT_SITE_WEAK"] if div else CALL_COLOUR["SAME_SITE"]
                o.append('<rect x="%.1f" y="%d" width="%.1f" height="11" fill="%s" '
                         'fill-opacity="0.75"/>' % (x, y + 2, fw, col))
                o.append('<text class="bp" x="%.1f" y="%d">element %s bp &middot; flanks %s bp '
                         'aligned &middot; identity L %s / R %s</text>'
                         % (150, y + 26, format(int(el), ","), format(int(fl), ","),
                            "n/a" if pL is None else "%.2f%%" % pL,
                            "n/a" if pR is None else "%.2f%%" % pR))
            o.append('<rect x="%.1f" y="%d" width="%.1f" height="11" fill="%s" '
                     'fill-opacity="0.75"/>' % (x + 4, y + 2, fw, CALL_COLOUR["SAME_SITE"]))
            y += RH
        A('<div class="anat"><div class="anathead"><span class="capid">%s</span>'
          '<span class="meta">%s</span></div>'
          '<svg viewBox="0 0 %d %d" width="%d" height="%d" role="img" aria-label="evidence '
          'signature for %s">%s</svg></div>'
          % (html.escape(cap),
             " + ".join(sorted({x[0] for x in segs})), W, H, W, H,
             html.escape(cap), "".join(o)))
    if not drawn:
        A('<p class="note"><b>No signature drawn.</b> Neither relocate rows nor an insert table '
          'were available for any captain here &mdash; a missing input, not an absence of '
          'evidence.</p>')
    both = len(set(by_cap) & set(ins))
    if ins:
        A('<p class="note"><b>%s</b> of these captains carry BOTH an insert and a relocate call. '
          'Where only one is present that is not a disagreement: the two ask different questions '
          'and an empty site is insert\'s case by construction, which relocate structurally cannot '
          'call.</p>' % FS_frac(both, len(caps)))
    A('</div>')
    return "".join(P)


def FS_frac(n, d, p=1):
    if not d:
        return "%d of 0 (not estimable)" % n
    return "%s of %s (%.*f%%)" % (format(n, ","), format(d, ","), p, 100.0 * n / d)


def hap_lookup(dbpath, assignment, captains):
    """Resolve a run's captains against the shipped haplotype reference.

    THE LINK IS A COORDINATE OVERLAP ACROSS TWO ELEMENT SETS, not an identity, and every row
    carries the overlap and its fraction of the captain locus so the page can say which. Median
    overlap in the shipped table is 73% of the locus and p10 is 7% -- a 7% link is a lead, not an
    identification, and the tool must not draw that line silently for the reader.

    A captain with NO row means no LINK was found, which is not the same as no haplotype existing:
    it was either outside the reference corpus or its locus overlapped no clustered element. Those
    are different facts and the panel keeps them apart.
    """
    out = {}
    if not dbpath or not os.path.exists(dbpath) or not captains:
        return out
    import sqlite3
    con = sqlite3.connect(dbpath)
    q = ("SELECT ch.captain_id, ch.haplotype_id, ch.overlap_bp, ch.frac_of_captain_locus, "
         "h.n_elements, h.n_omes, h.n_species, h.n_genera, h.coherence, h.median_jaccard, "
         "h.frac_pairs_zero, a.k, a.similarity_measure, s.boundary_resolved "
         "FROM captain_haplotype ch "
         "JOIN haplotype h ON h.assignment_id=ch.assignment_id AND h.haplotype_id=ch.haplotype_id "
         "JOIN assignment a ON a.assignment_id=ch.assignment_id "
         "JOIN element_set s ON s.element_set_id=a.element_set_id "
         "WHERE ch.assignment_id=? AND ch.captain_id IN (%s)"
         % ",".join("?" * len(captains)))
    try:
        for r in con.execute(q, [assignment] + list(captains)):
            out[r[0]] = r
    except sqlite3.Error as exc:
        sys.stderr.write("WARN: haplotype lookup failed (%s); panel omitted\n" % exc)
    con.close()
    return out


def panel_haplotypes(rows, hits, dbpath, assignment, n_link_total=None):
    """Has this captain's element been seen before, and does that answer mean anything?"""
    caps = sorted({r["captainID"] for r in rows})
    P = []
    A = P.append
    A('<div class="panel"><h2>Known haplotypes &mdash; has this element been seen before?</h2>')
    if not dbpath:
        A('<p class="note">No reference database supplied (<code>--hapdb</code>), so no captain '
          'was looked up. That is a missing input, not a finding that these elements are '
          'novel.</p></div>')
        return "".join(P)
    A('<p class="note">Looked up against <code>%s</code>, assignment <code>%s</code>. '
      '<b>%s</b> of this run\'s captains resolve to a known haplotype.</p>'
      % (html.escape(os.path.basename(dbpath)), html.escape(assignment),
         FS_frac(len(hits), len(caps))))
    if not hits:
        A('<p class="note"><b>No captain in this run links to a haplotype.</b> That is the absence '
          'of a LINK, not the absence of a haplotype &mdash; an unlinked captain was either outside '
          'the reference corpus or its locus overlapped no clustered element. Those are different '
          'facts, and neither is evidence that these elements are new.</p></div>')
        return "".join(P)
    A('<table class="loc"><tr><th>captain</th><th>haplotype</th><th>link strength</th>'
      '<th>seen in</th><th>is that bin one object?</th></tr>')
    weak = incoh = 0
    for cap in caps:
        h = hits.get(cap)
        if not h:
            A('<tr><td class="mono">%s</td><td class="dim">no link</td><td class="dim">&mdash;</td>'
              '<td class="dim">&mdash;</td><td class="dim">not looked up further</td></tr>'
              % html.escape(cap))
            continue
        (_, hid, ov, fr, ne, no, nsp, ng, coh, med, fz, k, meas, bres) = h
        wk = fr is not None and fr < 0.25
        weak += wk
        incoh += (coh == "incoherent")
        ident = ""
        if meas == "jaccard" and k and med:
            ident = " &middot; median %s %.3f &asymp; %.2f%% identity" % (
                meas, med, 100.0 * math.exp(math.log(med) / k))
        A('<tr><td class="mono">%s</td><td class="mono">%s</td>'
          '<td>%s bp = %.0f%%%s</td><td>%d isolates / %d species / %d genera</td>'
          '<td>%s%s</td></tr>'
          % (html.escape(cap), html.escape(hid), format(int(ov or 0), ","), 100 * (fr or 0),
             ' <b style="color:%s">WEAK</b>' % CALL_COLOUR["DIFFERENT_SITE_WEAK"] if wk else "",
             ne, nsp, ng,
             ('<b style="color:%s">NOT ONE OBJECT</b> &mdash; %.1f%% of its pairs share nothing'
              % (CAPTAIN, 100 * (fz or 0))) if coh == "incoherent"
             else ('coherence unmeasured' if coh == "unmeasured" else html.escape(coh)), ident))
    A('</table>')
    if incoh:
        A('<p class="note"><b>%d of these haplotypes are not one object.</b> Their species counts '
          'are counting more than one thing, so the "seen in N species" column must not be quoted '
          'as this element\'s range for those rows.</p>' % incoh)
    if weak:
        A('<p class="note"><b>%d link(s) cover under a quarter of the captain locus.</b> The link '
          'is a coordinate overlap across two element sets, not an identity &mdash; treat those as '
          'a lead rather than an identification.</p>' % weak)
    if not bres:
        A('<p class="note">&#9888; The reference assignment was clustered on an element set with '
          '<b>no resolved boundaries</b> (spans are an annotation-depth proxy), so every haplotype '
          'above is provisional in the same way the reference is.</p>')
    A('</div>')
    return "".join(P)


def provenance(paths):
    """WHICH RUN produced this page. A page that cannot name its inputs cannot be trusted after
    the inputs move, and relocate's geometry (srcBegin/srcEnd) is NOT recomputable from a later
    run -- gates and tiers are re-scorable offline, spans are pinned to the run that emitted them.
    So a span drawn without provenance is a number with no way back to its source.

    sha256[:12] of each input, not just its path: a path is a claim about where a file was, a hash
    is a claim about what it contained.
    """
    import hashlib, time
    out = []
    for label, path in paths:
        if not path or not os.path.exists(path):
            out.append((label, path or "(not supplied)", None, None))
            continue
        h = hashlib.sha256()
        n = 0
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
                n += len(chunk)
        out.append((label, path, h.hexdigest()[:12], n))
    return out, time.strftime("%Y-%m-%d %H:%M", time.localtime())


def panel_provenance(prov, when, nrows, ncols):
    P = ['<div class="panel"><h2>Provenance &mdash; which run produced this page</h2>',
         '<table class="loc"><tr><th>input</th><th>path</th><th>sha256[:12]</th>'
         '<th>bytes</th></tr>']
    for label, path, sha, n in prov:
        P.append('<tr><td>%s</td><td class="mono">%s</td><td class="mono">%s</td>'
                 '<td>%s</td></tr>'
                 % (html.escape(label), html.escape(str(path)),
                    sha or "&mdash;", format(n, ",") if n else "&mdash;"))
    P.append('</table>')
    P.append('<p class="note">Rendered %s from %s rows / %d columns. Hashes rather than paths '
             'alone: a path says where a file was, a hash says what it contained. '
             '<b>relocate\'s geometry is not recomputable from a later run</b> &mdash; gates and '
             'tiers can be re-scored offline from the raw columns, but srcBegin/srcEnd move with '
             'the walk, so any span on this page is pinned to the inputs above.</p></div>'
             % (html.escape(when), format(nrows, ","), ncols))
    return "".join(P)


def read_absent(path):
    """relocate's `.relocate.absent` -- the failure channel `insert` does not have.

    THE FILE STATES ITS OWN CONTRACT IN ITS HEADER and this panel enforces it verbatim: these
    captains "were NOT tested ... nothing was measured. Never pool them with SAME_SITE or
    CO_LINEAR, which are measurements, nor count them in a denominator of tested elements."

    Nothing has rendered it until now, which means every page this lane has shipped showed the
    tested population as if it were the population. On the gold bundle the untested set is roughly
    FOUR TIMES the tested one.
    """
    rows, hdr, notes = [], None, []
    if not path or not os.path.exists(path):
        return rows, notes
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith("#"):
            notes.append(line.lstrip("# "))
            continue
        f = line.split("\t")
        if hdr is None:
            hdr = f
            continue
        if len(f) >= len(hdr):
            rows.append(dict(zip(hdr, f)))
    return rows, notes


def panel_absent(absent, notes, n_tested):
    """The denominator panel: what was never asked, beside what was answered."""
    P = []
    A = P.append
    A('<div class="panel"><h2>Not tested &mdash; the denominator</h2>')
    if not absent:
        A('<p class="note"><b>No <code>.relocate.absent</code> supplied</b>, so the untested '
          'population is unknown for this page. That is a missing input, not a finding that every '
          'captain was tested &mdash; and the two look identical without this file.</p></div>')
        return "".join(P)
    by = defaultdict(int)
    for r in absent:
        by[r.get("why_no_power", "(unstated)")] += 1
    n_abs = len(absent)
    tot = n_abs + n_tested
    A('<div class="bars">')
    for lab, v, why in (("captains TESTED", n_tested,
                         "a comparison ran and produced a call"),
                        ("captains NOT TESTED", n_abs,
                         "no comparison ran; nothing was measured")):
        A('<div class="bar"><div class="lab">%s</div>'
          '<div class="track"><div class="fill" style="width:%.1f%%"></div></div>'
          '<div class="val">%s <span class="pct">%.0f%%</span></div>'
          '<div class="why">%s</div></div>'
          % (lab, 100.0 * v / max(tot, 1), format(v, ","), 100.0 * v / max(tot, 1), why))
    A('</div>')
    # SPLIT BY REMEDY, not just by reason. n_comparisons separates the two cleanly and they are
    # different problems with different fixes -- and neither is "relocate failed" or "your genome
    # is poor", which is how a bare 81% reads to a user who did not choose these targets.
    nocmp = [r for r in absent if num(r.get("n_comparisons")) == 0]
    ran = [r for r in absent if num(r.get("n_comparisons")) > 0]
    A('<table class="loc"><tr><th>what happened</th><th>captains</th><th>what would change it</th>'
      '</tr>')
    A('<tr><td><b>No comparison was possible</b> &mdash; no target genome carried a comparable '
      'copy</td><td><b>%s</b></td><td><b>A different target set.</b> This is a property of the '
      'genomes you searched against, not of your genome or of relocate: a captain with no '
      'comparable copy anywhere in the targets has nothing to be compared with. Add more targets, '
      'or closer relatives.</td></tr>' % format(len(nocmp), ","))
    A('<tr><td><b>A comparison ran and could not finish</b></td><td><b>%s</b></td>'
      '<td><b>Assembly contiguity.</b> The walk reached a contig end or ran out of source sequence '
      'before it could measure a flank. More targets will not help these; a less fragmented '
      'assembly will.</td></tr>' % format(len(ran), ","))
    A('</table>')
    A('<table class="loc"><tr><th>reason as reported</th><th>captains</th></tr>')
    for why, n in sorted(by.items(), key=lambda kv: -kv[1]):
        A('<tr><td>%s</td><td>%s</td></tr>' % (html.escape(why), format(n, ",")))
    A('</table>')
    A('<p class="note">&#9888; <b>This percentage is mostly a statement about your SEARCH, not '
      'about your genome.</b> %s of the untested captains had <b>zero</b> comparisons available, '
      'so the figure moves with how many and how closely related your target genomes are &mdash; '
      'searching three distant genomes will leave most captains untested no matter how good the '
      'assembly is. It is not a quality score and should not be read as one.</p>'
      % FS_frac(len(nocmp), len(absent)))
    A('<p class="note"><b>These are not captains whose element failed to relocate.</b> Nothing was '
      'measured for them. <b>They must never be pooled with SAME_SITE or CO_LINEAR</b>, which are '
      'measurements, nor counted in a denominator of tested elements &mdash; that is '
      '<code>.relocate.absent</code>&rsquo;s own rule, quoted from its header, and this panel '
      'exists to keep it visible rather than in a file nobody opens.</p>')
    # ACTIONABLE: the natural next step from "this captain was not tested" is to ask again, just
    # that one, against a better target set. Verified by the engine lane that a one-row BED gives
    # byte-identical output to the full run for that captain -- the prefilter scout retires
    # captains on their own chunks and Rollup_captains is per-captain by construction.
    #
    # The BED line is pulled with grep from the user's OWN --bed rather than reconstructed here:
    # .relocate.absent carries captainID / n_comparisons / why_no_power and NO COORDINATES, so any
    # coordinates on this page would be from a different file than the one relocate was given.
    if nocmp:
        A('<div class="panel" style="border:0;padding:0"><h2>Asking again about one captain</h2>')
        A('<p class="note">A captain with <b>no comparable copy in these targets</b> is the case '
          'worth re-asking with more, or closer, relatives. Re-running <b>one</b> captain is cheap '
          '&mdash; a slow genus is slow because of thousands of comparisons, not one:</p>')
        A('<pre class="cmd">grep -w %s YOUR_CAPTAINS.bed &gt; one.bed\n'
          'starfish relocate -b one.bed -a YOUR_ASSEMBLIES.tsv -d YOUR_BLASTDB \\\n'
          '    -i %s -x %s_recheck -o recheck/</pre>'
          # -i is a PLACEHOLDER, never inferred. It is whatever idtag the original run used, and
          # deriving it from the captain ID gives "BCR" for aspche1_BCR86530.1 -- a wrong value
          # that looks right, which is worse than an obvious blank. Same reason the BED line is
          # grepped rather than reconstructed.
          % (html.escape(nocmp[0].get("captainID", "CAPTAIN_ID")),
             "YOUR_IDTAG",
             html.escape(nocmp[0].get("captainID", "captain"))))
        A('<p class="note">The BED line is pulled from <b>your own <code>--bed</code></b> rather '
          'than printed here, because <code>.relocate.absent</code> carries no coordinates &mdash; '
          'any it showed would come from a different file than the one relocate was given.</p>')
        A('<p class="note">&#9888; <b>A re-run of one captain has a denominator of one.</b> Its '
          '&ldquo;0 of 1 untested&rdquo; is correct and is <b>not</b> comparable with the '
          '&ldquo;%s&rdquo; above &mdash; do not read the two coverage figures side by side.</p>'
          % FS_frac(len(absent), n_tested + len(absent)))
        A('</div>')

    A('<p class="note">A captain <i>absent from that file</i> is also not automatically '
      'boundary-evidenced: a copy at the SAME site confirms the element exists but yields no edge, '
      'because presence/presence locates a boundary only where two copies stop sharing '
      'sequence.</p>')
    A('</div>')
    return "".join(P)


# Fields the panels draw. A SUBSET IS CORRECT HERE and that is not the mistake it would have been
# in an archive: `.relocate.stats` keeps all 64 columns and `.relocate.run.json` keeps the
# parameters, so this payload is a RENDERING CACHE with the authority elsewhere. The distinction
# matters -- a subset that IS the archive encodes today's questions permanently; a subset that
# merely draws today's panels can be regenerated from the table beside it.
DRAW_FIELDS = ["captainID", "srcGenome", "srcContig", "srcBegin", "srcEnd", "tgtGenome",
               "tgtContig", "tgtBegin", "tgtEnd", "elementCall", "siteCall", "tier",
               "measuredL", "measuredR", "flankAlnL", "flankAlnR", "flankPidL", "flankPidR",
               "sideCallL", "sideCallR", "unresolvedReason", "warnings"]


def write_json_slices(rows, outdir, absent, hdr, src_path):
    """Per QUERY GENOME, not per captain.

    Measured: the corpus is 3,495 query genomes against 40,689 captains, so the per-genome grain is
    a directory (~8 KB each) where the per-captain grain is 40,689 files. Nothing the panels do
    needs the finer grain -- that file-count problem was self-inflicted.

    Emits an index carrying the COUNTS THAT ARE NOT DERIVABLE FROM THE SLICES: a page that loaded
    one genome's slice would otherwise have no way to state a run-level denominator, and would
    report its own slice as the population. That is the same failure as omitting `.absent`.
    """
    import hashlib
    os.makedirs(outdir, exist_ok=True)
    cols = [c for c in DRAW_FIELDS if c in hdr]
    by_src = defaultdict(list)
    for r in rows:
        by_src[r.get("srcGenome", "?")].append(r)
    abs_by = defaultdict(int)
    for a in absent or []:
        abs_by[a.get("captainID", "?")] += 1

    manifest = {"cols": cols, "genomes": [], "run": {}}
    for g, rs in sorted(by_src.items()):
        payload = {"genome": g, "cols": cols,
                   "rows": [[r.get(c, "") for c in cols] for r in rs]}
        fn = "%s.json" % _safe(g)
        with open(os.path.join(outdir, fn), "w") as fh:
            json.dump(payload, fh, separators=(",", ":"))
        manifest["genomes"].append({"genome": g, "file": fn, "rows": len(rs),
                                    "captains": len({r["captainID"] for r in rs})})

    sha = None
    if src_path and os.path.exists(src_path):
        h = hashlib.sha256()
        with open(src_path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        sha = h.hexdigest()[:12]
    manifest["run"] = {
        "source": os.path.basename(src_path) if src_path else None,
        "source_sha256_12": sha,
        "rows_total": len(rows),
        "captains_tested": len({r["captainID"] for r in rows}),
        # NOT derivable from any slice, and the reason the index exists: a page holding one
        # genome's rows cannot otherwise know how many captains were never tested at all.
        "captains_untested": len(abs_by),
        "genomes": len(by_src),
    }
    with open(os.path.join(outdir, "index.json"), "w") as fh:
        json.dump(manifest, fh, separators=(",", ":"))
    return len(by_src), manifest["run"]


def read_viz(path):
    """relocate's own .relocate.viz.bed: contig, start, end, name, type, strand, group.

    It carries the CAPTAIN's position within each locus, which the stats table does not -- and the
    captain is the one landmark that makes two loci comparable by eye. Optional: without it the
    anatomy still draws, minus the landmark, and says so rather than drawing a bar with no captain
    and letting a reader assume there isn't one.
    """
    out = defaultdict(list)
    if not path or not os.path.exists(path):
        return out
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) < 7:
            continue
        ctg, beg, end, name, kind, strand, grp = f[0], f[1], f[2], f[3], f[4], f[5], f[6]
        try:
            beg, end = int(beg), int(end)
        except ValueError:
            continue
        out[grp.split("|")[0]].append(dict(ctg=ctg, beg=beg, end=end, kind=kind, grp=grp,
                                           strand=strand, name=name))
    return out


def panel_anatomy(rows, viz, gff=None, busco=None, groups=None, gkind=None):
    """The comparative locus view: source element and every target locus, drawn to one scale.

    This is what relocate MEASURES, drawn as what it is. The lane summary above answers "what was
    the call"; this answers "what does the evidence look like" -- how much of each flank aligned,
    how well, and where the two loci stop agreeing.

    ONE SCALE ACROSS ALL LOCI OF A CAPTAIN, never per-locus autoscaling. Two loci drawn to their
    own widths look equally long whatever their spans, which is precisely the comparison a reader
    is making by eye. A 40 kb element and a 344 kb over-walk must not be the same bar.

    FLANKS ARE DRAWN FROM WHAT ALIGNED, NOT FROM THE WINDOW THAT WAS SEARCHED. A flank window is
    what relocate looked at; flankAln is what it found. Drawing the window would make an
    unmeasured side look identical to a measured one -- the same "fill means measured" rule the
    lanes use, applied to the flanks.
    """
    gff = gff or {}
    busco = busco or set()
    groups = groups or {}
    by_cap = defaultdict(list)
    for r in rows:
        by_cap[r["captainID"]].append(r)
    P = []
    A = P.append
    A('<div class="panel"><h2>Locus anatomy &mdash; source and every target, on one scale</h2>')
    if groups:
        A('<p class="note"><b>Grey lines link genes the two loci share</b>; a shaded band is '
          '&ge;3 consecutive shared genes <b>in the same order on both</b> &mdash; synteny, not '
          'mere co-occurrence. Two loci can share every gene and share no synteny, which is exactly '
          'the rearrangement case worth seeing, so order is checked rather than assumed. '
          'Homology criterion here: <b>%s</b>.</p>' % html.escape(gkind or "unspecified"))
    if gff.get("__source__") == "machinery":
        A('<p class="note warn">&#9888; <b>These tracks show TRACKED MACHINERY GENES ONLY.</b> '
          '<code>master_starfish.tsv</code> carries the six machinery idtags and nothing else, so '
          'cargo and host genes are absent by construction. <b>A locus drawn with two arrows has '
          'two MACHINERY genes, not two genes</b> &mdash; a sparse track here is a statement about '
          'this annotation, not about the locus. Supply a full GFF3 to <code>--gff</code> instead '
          'if you want every gene.</p>')
    if not gff:
        A('<p class="note"><b>No gene models supplied</b> (<code>--gff</code>), so loci are drawn '
          'as spans without their genes. relocate emits boundaries, never genes &mdash; gene '
          'models come from your own annotation. This is a missing input, not an empty locus.</p>')
    A('<p class="note">Flank bars are drawn from <b>what aligned</b> (<code>flankAln</code>), not '
      'from the window that was searched: a window is what relocate looked at, an alignment is '
      'what it found. Colour is the flank\'s identity where measured. All loci of a captain share '
      'one scale, so a long locus looks long.</p>')

    # Detail text sits UNDER its bar, left-aligned, never to the right of it: a label trailing a
    # variable-width bar has no bound and clipped 31 elements on the first render. Anchoring
    # everything at a fixed x makes the overflow unrepresentable rather than merely detected.
    W, ROW, GAP, L = 700, 34, 10, 150
    shown = 0
    for cap, rs in sorted(by_cap.items(), key=lambda kv: (-len(kv[1]), kv[0]))[:40]:
        spans = []
        for r in rs:
            for b, e in ((num(r.get("srcBegin")), num(r.get("srcEnd"))),
                         (num(r.get("tgtBegin")), num(r.get("tgtEnd")))):
                if e > b:
                    spans.append(e - b)
        if not spans:
            continue
        shown += 1
        smax = max(spans)
        # 124 px reserved for the bp label that follows the widest bar; at 90 the
        # longest label reached 704 in a 700 box (AT RISK on the bounds check).
        sc = lambda bp: (W - L - 124) * (bp / float(smax))
        n_tracks = 1 + len(rs)
        H = 20 + n_tracks * (ROW + GAP)
        o = []
        caps = viz.get(cap, [])

        def track(y, label, sub, beg, end, colour, measured, capmark=None, tag="", ctg=None):
            w = max(sc(end - beg), 3)
            o.append('<text class="who2" x="0" y="%.1f">%s</text>' % (y + 11, html.escape(label)))
            o.append('<text class="ctg2" x="0" y="%.1f">%s</text>' % (y + 22, html.escape(sub)))
            if measured:
                o.append('<rect x="%.1f" y="%.1f" width="%.1f" height="13" rx="3" fill="%s" '
                         'fill-opacity="0.85" stroke="%s"/>' % (L, y + 4, w, colour, colour))
            else:
                o.append('<rect x="%.1f" y="%.1f" width="%.1f" height="13" rx="3" fill="none" '
                         'stroke="%s" stroke-dasharray="3 3"/>' % (L, y + 4, w, UNMEASURED))
            if ctg is not None and gff:
                gs = genes_in(gff, ctg, beg, end)
                o.extend(arrows(gs, beg, end, L, w, y + 5))
                o.extend(busco_strip(gs, busco, beg, end, L, w, y + 17))
                laid.append((gs, beg, end, y + 5, w))
            if capmark is not None and end > beg:
                cx = L + sc(max(min(capmark - beg, end - beg), 0))
                o.append('<rect x="%.1f" y="%.1f" width="4" height="19" fill="%s"><title>captain'
                         '</title></rect>' % (cx - 2, y + 1, CAPTAIN))
            o.append('<text class="bp" x="%.1f" y="%.1f">%s bp</text>'
                     % (L + w + 6, y + 14, format(int(end - beg), ",")))
            if tag:
                o.append('<text class="bp" x="%.1f" y="%.1f">%s</text>'
                         % (L, y + 28, html.escape(tag.strip())))

        laid = []
        y = 6
        r0 = rs[0]
        srcb, srce = num(r0.get("srcBegin")), num(r0.get("srcEnd"))
        cappos = next((c["beg"] for c in caps if c["kind"] == "cap"
                       and c["grp"].endswith("|src")), None)
        track(y, r0.get("srcGenome", "source"), r0.get("srcContig", ""), srcb, srce,
              INK, True, cappos, "source element", r0.get("srcContig"))
        y += ROW + GAP
        for r in rs:
            call = r.get("elementCall") or r.get("siteCall") or "?"
            mL, mR = num(r.get("measuredL")), num(r.get("measuredR"))
            tb, te = num(r.get("tgtBegin")), num(r.get("tgtEnd"))
            pidL, pidR = fnum(r.get("flankPidL")), fnum(r.get("flankPidR"))
            alnL, alnR = fnum(r.get("flankAlnL"), 0) or 0, fnum(r.get("flankAlnR"), 0) or 0
            gcap = next((c["beg"] for c in caps
                         if c["kind"] == "cap" and r["tgtGenome"] in c["grp"]), None)
            bits = []
            for lab, aln, pid in (("L", alnL, pidL), ("R", alnR, pidR)):
                bits.append("%s %s bp%s" % (lab, format(int(aln), ","),
                                            "" if pid is None else " @ %.2f%%" % pid))
            track(y, r["tgtGenome"], r["tgtContig"], tb, te,
                  CALL_COLOUR.get(call, UNMEASURED), bool(mL and mR), gcap,
                  call + "  \u00b7  flanks " + " / ".join(bits), r.get("tgtContig"))
            y += ROW + GAP
        nlink = nsyn = 0
        if groups and len(laid) > 1:
            src = laid[0]
            for tgt in laid[1:]:
                rb, npair, nrun = ribbons(src[0], src[1], src[2], src[3] + 11,
                                          tgt[0], tgt[1], tgt[2], tgt[3],
                                          L, min(src[4], tgt[4]), groups)
                o = rb + o
                nlink += npair
                nsyn += nrun
        A('<div class="anat"><div class="anathead"><span class="capid">%s</span>'
          '<span class="meta">%d comparison%s%s</span></div>'
          '<svg viewBox="0 0 %d %d" width="%d" height="%d" role="img" aria-label="locus anatomy '
          'for %s">%s</svg></div>'
          % (html.escape(cap), len(rs), "" if len(rs) == 1 else "s",
             (" &middot; %d gene link%s, %d in syntenic runs" % (nlink, "" if nlink == 1 else "s",
              nsyn)) if groups else "", W, H, W, H,
             html.escape(cap), "".join(o)))
    if not shown:
        A('<p class="note"><b>No locus coordinates in this run.</b> Nothing is drawn rather than '
          'an empty axis.</p>')
    elif len(by_cap) > 40:
        A('<p class="note">Showing the %d captains with most comparisons, of %d. The remainder are '
          'in the per-captain lanes below &mdash; <b>not omitted silently</b>.</p>'
          % (shown, len(by_cap)))
    A('</div>')
    return "".join(P)


def build(rows, title, truth_n=None, viz=None, gff=None, busco=None, groups=None,
          gkind=None, ins=None, haps=None, hapdb=None, hapasg=None, prov=None, nhdr=None,
          absent=None, absnotes=None):
    viz = viz or {}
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

    if prov:
        A(panel_provenance(prov[0], prov[1], len(rows), nhdr or 0))
    A(panel_absent(absent or [], absnotes or [], len({r['captainID'] for r in rows})))
    A(panel_haplotypes(rows, haps or {}, hapdb, hapasg))
    A(panel_signature(rows, ins or {}))
    A(panel_locations(rows, by_cap))
    A(panel_anatomy(rows, viz, gff, busco, groups, gkind))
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
.cmd{background:#f3f3f1;border:1px solid %(grid)s;border-radius:6px;padding:10px 12px;
 font:11.5px ui-monospace,SFMono-Regular,Menlo,monospace;overflow-x:auto;margin:8px 0 0;
 white-space:pre}
.anat{border-top:1px solid %(grid)s;padding:10px 0 4px}
.anathead{display:flex;gap:10px;align-items:baseline;margin:0 0 2px}
.who2{font:11.5px ui-monospace,SFMono-Regular,Menlo,monospace;fill:%(ink)s}
.ctg2{font:9.5px ui-monospace,SFMono-Regular,Menlo,monospace;fill:%(muted)s}
.bp{font:10px ui-monospace,SFMono-Regular,Menlo,monospace;fill:%(muted)s}
@media (prefers-color-scheme:dark){
 body{background:#141413;color:#f0efec}
 .panel,.cap{border-color:#302f2c}
 .bar .track{background:#302f2c}
 h2,.sub,.note,.meta,.tlab,.tpct,.lane .call,.lane .ctg,.ev,.bar .pct,.bar .why{color:#a3a29d}
}
""" % dict(surface=SURFACE, ink=INK, muted=MUTED, grid=GRID, unmeasured=UNMEASURED)


# --------------------------------------------------------------------------- multi-page site
#
# THE ONE RULE THE INTERACTIVITY MUST NOT BREAK: A FILTER MUST STATE ITS OWN DENOMINATOR.
#
# relocate's honest output is mostly non-calls -- 60.1% of the production corpus is UNSCORABLE, and
# a comparison that resolved nothing is a question never answered, not a negative result. A default
# filter that hid those would turn a tool which reports its denominator into one that appears to
# succeed on everything it shows. So: nothing is hidden by default, every filter prints
# "showing N of M", and the hidden count is rendered in the same line rather than implied by an
# absence. This is the same failure shape as a success-only output channel.

SITE_JS = """
function rlFilter(){
  var call=document.getElementById('fCall').value, tier=document.getElementById('fTier').value;
  var rows=document.querySelectorAll('tr[data-call]'), shown=0, total=rows.length;
  rows.forEach(function(r){
    var ok=(call==='*'||r.dataset.call===call)&&(tier==='*'||r.dataset.tier===tier);
    r.style.display=ok?'':'none'; if(ok)shown++;
  });
  var hid=total-shown;
  document.getElementById('fCount').innerHTML='showing <b>'+shown+'</b> of '+total+
    (hid?' \\u00b7 <b>'+hid+' hidden by this filter</b>':' \\u00b7 nothing hidden');
}
function rlSort(th){
  var t=th.closest('table'), i=[].indexOf.call(th.parentNode.children,th);
  var dir=th.dataset.dir==='a'?-1:1; th.dataset.dir=dir===1?'a':'d';
  var body=t.tBodies[0], rs=[].slice.call(body.rows);
  rs.sort(function(x,y){
    var a=x.cells[i].dataset.v!==undefined?+x.cells[i].dataset.v:x.cells[i].innerText;
    var b=y.cells[i].dataset.v!==undefined?+y.cells[i].dataset.v:y.cells[i].innerText;
    return (a<b?-1:a>b?1:0)*dir;
  });
  rs.forEach(function(r){body.appendChild(r);});
}
function rlToggle(id){
  var e=document.getElementById(id); e.style.display = e.style.display==='table-row'?'none':'table-row';
}
"""

SITE_CSS = """
.nav{font-size:12px;margin:0 0 14px}
.nav a{color:#2a78d6;text-decoration:none}
.ctrl{display:flex;gap:14px;align-items:center;flex-wrap:wrap;margin:0 0 10px;font-size:12.5px}
.ctrl select{font:12.5px inherit;padding:3px 6px}
#fCount{color:#52514e}
th.s{cursor:pointer;user-select:none}
th.s:after{content:' \\2195';opacity:.4}
tr.det td{background:#f7f7f5;font-size:11.5px}
tr.det dl{display:grid;grid-template-columns:repeat(auto-fill,minmax(230px,1fr));gap:2px 14px;margin:0}
tr.det dt{color:#52514e;font-family:ui-monospace,Menlo,monospace;font-size:10.5px}
tr.det dd{margin:0 0 4px;font-family:ui-monospace,Menlo,monospace}
"""


def _page(title, body, css_extra=""):
    return ('<!doctype html><html lang=en><head><meta charset=utf-8>'
            '<meta name=viewport content="width=device-width,initial-scale=1">'
            '<title>%s</title><style>%s%s%s</style><script>%s</script></head><body>%s</body></html>'
            % (html.escape(title), CSS, SITE_CSS, css_extra, SITE_JS, body))


def _safe(x):
    return re.sub(r"[^A-Za-z0-9._-]", "_", str(x))


def write_site(rows, outdir, viz, title, hdr, gff=None, busco=None, groups=None,
               gkind=None, ins=None, haps=None, hapdb=None, hapasg=None):
    """Multi-page: an index that ranks, a page per source genome, a page per captain.

    One page does not survive a corpus run -- 157,253 rows in a single document is unusable, and
    the drill-down is how antiSMASH keeps a genome-scale result navigable. The hierarchy here is
    run -> query genome -> captain -> locus, which is the order the questions are actually asked in.
    """
    os.makedirs(outdir, exist_ok=True)
    by_src = defaultdict(list)
    by_cap = defaultdict(list)
    for r in rows:
        by_src[r.get("srcGenome", "?")].append(r)
        by_cap[r["captainID"]].append(r)

    calls = sorted({(r.get("elementCall") or r.get("siteCall") or "?") for r in rows})
    tiers = sorted({r.get("tier", "?") for r in rows})

    def ctrl():
        o = ['<div class="ctrl"><label>call <select id="fCall" onchange="rlFilter()">'
             '<option value="*">all</option>']
        o += ['<option>%s</option>' % html.escape(c) for c in calls]
        o.append('</select></label><label>tier <select id="fTier" onchange="rlFilter()">'
                 '<option value="*">all</option>')
        o += ['<option>%s</option>' % html.escape(t) for t in tiers]
        o.append('</select></label><span id="fCount"></span></div>')
        return "".join(o)

    # ---------- per captain
    for cap, rs in by_cap.items():
        P = ['<div class="nav"><a href="index.html">&larr; run overview</a> &middot; '
             '<a href="genome_%s.html">%s</a></div>'
             % (_safe(rs[0].get("srcGenome", "")), html.escape(rs[0].get("srcGenome", "")))]
        P.append('<h1>%s</h1><p class="sub">%d comparison%s across %d target genome%s</p>'
                 % (html.escape(cap), len(rs), "" if len(rs) == 1 else "s",
                    len({r["tgtGenome"] for r in rs}),
                    "" if len({r["tgtGenome"] for r in rs}) == 1 else "s"))
        P.append(panel_anatomy(rs, viz, gff, busco, groups, gkind))
        P.append(panel_flanks(rs))
        P.append('<div class="panel"><h2>Every field, per comparison &mdash; click a row</h2>')
        P.append(ctrl())
        P.append('<table><thead><tr><th class="s" onclick="rlSort(this)">target genome</th>'
                 '<th class="s" onclick="rlSort(this)">contig</th>'
                 '<th class="s" onclick="rlSort(this)">call</th>'
                 '<th class="s" onclick="rlSort(this)">tier</th>'
                 '<th class="s" onclick="rlSort(this)">span (bp)</th></tr></thead><tbody>')
        for i, r in enumerate(rs):
            call = r.get("elementCall") or r.get("siteCall") or "?"
            span = max(num(r.get("tgtEnd")) - num(r.get("tgtBegin")), 0)
            rid = "d%s_%d" % (_safe(cap), i)
            P.append('<tr data-call="%s" data-tier="%s" onclick="rlToggle(\'%s\')" '
                     'style="cursor:pointer"><td class="mono">%s</td><td class="mono">%s</td>'
                     '<td>%s</td><td>%s</td><td data-v="%d">%s</td></tr>'
                     % (html.escape(call), html.escape(r.get("tier", "?")), rid,
                        html.escape(r["tgtGenome"]), html.escape(r["tgtContig"]),
                        html.escape(call), html.escape(r.get("tier", "?")),
                        span, format(span, ",")))
            dl = "".join('<dt>%s</dt><dd>%s</dd>' % (html.escape(k), html.escape(r.get(k, "")))
                         for k in hdr if r.get(k, "") not in ("", "."))
            P.append('<tr class="det" id="%s" style="display:none"><td colspan="5"><dl>%s</dl>'
                     '<p class="note">Fields empty or <code>.</code> in this row are omitted: '
                     'they were not measured, which is not the same as zero.</p></td></tr>' % (rid, dl))
        P.append('</tbody></table></div><script>rlFilter()</script>')
        open(os.path.join(outdir, "cap_%s.html" % _safe(cap)), "w").write(
            _page("%s — %s" % (cap, title), "".join(P)))

    # ---------- per source genome
    for g, rs in by_src.items():
        caps = defaultdict(list)
        for r in rs:
            caps[r["captainID"]].append(r)
        P = ['<div class="nav"><a href="index.html">&larr; run overview</a></div>']
        P.append('<h1>%s</h1><p class="sub">%d captains &middot; %d comparisons &middot; %d target '
                 'genomes</p>' % (html.escape(g), len(caps), len(rs),
                                  len({r["tgtGenome"] for r in rs})))
        P.append(panel_locations(rs, caps))
        P.append('<div class="panel"><h2>Captains</h2><table><thead><tr>'
                 '<th class="s" onclick="rlSort(this)">captain</th>'
                 '<th class="s" onclick="rlSort(this)">comparisons</th>'
                 '<th class="s" onclick="rlSort(this)">loci claimed elsewhere</th>'
                 '<th class="s" onclick="rlSort(this)">best tier</th></tr></thead><tbody>')
        for cap, cr in sorted(caps.items(), key=lambda kv: -len(kv[1])):
            best = next((t for t in TIER_ORDER if any(x.get("tier") == t for x in cr)),
                        "NOT_A_CALL")
            elsew = len({(x["tgtGenome"], x["tgtContig"], x.get("tgtBegin")) for x in cr
                         if (x.get("elementCall") or "") in ("DIFFERENT_SITE",
                                                             "DIFFERENT_SITE_WEAK")})
            P.append('<tr><td class="mono"><a href="cap_%s.html">%s</a></td>'
                     '<td data-v="%d">%d</td><td data-v="%d">%d</td><td>%s</td></tr>'
                     % (_safe(cap), html.escape(cap), len(cr), len(cr), elsew, elsew,
                        html.escape(best)))
        P.append('</tbody></table></div>')
        open(os.path.join(outdir, "genome_%s.html" % _safe(g)), "w").write(
            _page("%s — %s" % (g, title), "".join(P)))

    # ---------- index
    P = ['<h1>%s</h1>' % html.escape(title)]
    P.append('<p class="sub">%d comparisons &middot; %d captains &middot; %d query genomes '
             '&middot; %d target genomes</p>'
             % (len(rows), len(by_cap), len(by_src), len({r["tgtGenome"] for r in rows})))
    P.append(build(rows, title, None, viz, gff, busco, groups, gkind, ins, haps, hapdb, hapasg))
    P.append('<div class="panel"><h2>Query genomes</h2><table><thead><tr>'
             '<th class="s" onclick="rlSort(this)">genome</th>'
             '<th class="s" onclick="rlSort(this)">captains</th>'
             '<th class="s" onclick="rlSort(this)">comparisons</th></tr></thead><tbody>')
    for g, rs in sorted(by_src.items(), key=lambda kv: -len(kv[1])):
        nc = len({r["captainID"] for r in rs})
        P.append('<tr><td class="mono"><a href="genome_%s.html">%s</a></td>'
                 '<td data-v="%d">%d</td><td data-v="%d">%d</td></tr>'
                 % (_safe(g), html.escape(g), nc, nc, len(rs), len(rs)))
    P.append('</tbody></table></div>')
    open(os.path.join(outdir, "index.html"), "w").write(_page(title, "".join(P)))
    return 1 + len(by_src) + len(by_cap)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stats")
    ap.add_argument("-o", "--out", default=None)
    ap.add_argument("--outdir", default=None,
                    help="write a multi-page site (index + per genome + per captain) "
                         "instead of one page. One document does not survive a corpus run.")
    ap.add_argument("--truth", default=None, help="curated boundaries, counted in the footer only")
    ap.add_argument("--viz", default=None, help=".relocate.viz.bed; adds the captain landmark. Defaults to the sibling of <prefix>.relocate.stats")
    ap.add_argument("--gff", default=None,
                    help="gene models (GFF3 or BED) for the loci. relocate emits BOUNDARIES, never "
                         "genes -- this is your own annotation, the same one starfish needs "
                         "upstream. Optional; absence is stated on the page.")
    ap.add_argument("--hapdb", default=None,
                    help="shipped haplotype reference (db/haplotypes.sqlite). Resolves this run's\n                         captains against known haplotypes.")
    ap.add_argument("--assignment", default="k510_j005_i15",
                    help="which assignment in --hapdb to resolve against. Required because a\n                         haplotype is meaningless without the clustering that produced it.")
    ap.add_argument("--json-out", default=None, dest="json_out",
                    help="write per-QUERY-GENOME JSON slices + index.json here. The rendering\n                         payload; .stats stays the archive.")
    ap.add_argument("--absent", default=None,
                    help=".relocate.absent -- the captains that were NOT TESTED. Without it the\n                         page shows the tested population as if it were the population.")
    ap.add_argument("--insert", default=None,
                    help="starfish insert .insert.stats -- draws the empty-site "
                         "signature beside relocate's. Captain-keyed, so it joins "
                         "across a re-boundarying.")
    ap.add_argument("--groups", default=None,
                    help="gene homology for the link ribbons: a 2-column tsv (geneID, groupID) or "
                         "master_starfish.tsv (overlap_gene/target_id). The criterion is printed "
                         "on the page -- 'same orthogroup' and 'same HMM target' are different "
                         "claims and a ribbon from either looks identical.")
    ap.add_argument("--busco", default=None,
                    help="one BUSCO gene id per line (or a full_table.tsv); ids are matched "
                         "against the gff. Draws a per-locus density strip.")
    a = ap.parse_args()
    rows, hdr = read_stats(a.stats)
    if not rows:
        sys.exit("FATAL: %s has a header but zero data rows. An empty page is not a result -- the "
                 "run produced no comparisons, which is itself the finding." % a.stats)
    truth_n = None
    if a.truth and os.path.exists(a.truth):
        truth_n = sum(1 for l in open(a.truth) if l.strip() and not l.startswith("#"))
    title = os.path.basename(a.stats).replace(".relocate.stats", "")
    viz = read_viz(a.viz or a.stats.replace(".relocate.stats", ".relocate.viz.bed"))
    gff = read_gff(a.gff)
    groups, gkind = read_groups(a.groups)
    ins = read_insert(a.insert)
    # str.replace is a NO-OP when the suffix is absent, so a stats file not named
    # <prefix>.relocate.stats made this read the STATS FILE AS THE ABSENT FILE -- silently, and it
    # reported a captain count from the wrong table. Derive the sibling only when the suffix is
    # actually there; otherwise there is no default and the panel says the input is missing.
    _sib = None
    if a.stats.endswith('.relocate.stats'):
        _sib = a.stats[:-len('.relocate.stats')] + '.relocate.absent'
    absent, absnotes = read_absent(a.absent or _sib)
    haps = hap_lookup(a.hapdb, a.assignment, sorted({r["captainID"] for r in rows}))
    busco = set()
    if a.busco and os.path.exists(a.busco):
        for line in open(a.busco):
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            # full_table.tsv has the gene id in col 3 for Complete/Duplicated; a bare list has it
            # in col 0. Both are accepted; a row naming no gene contributes nothing rather than a
            # blank id that would match every unnamed gene.
            gid = f[2] if len(f) > 2 and f[1] in ("Complete", "Duplicated") else f[0]
            if gid and gid not in ("Missing", "Fragmented"):
                busco.add(gid)
    if a.json_out:
        n, run = write_json_slices(rows, a.json_out, absent, hdr, a.stats)
        sys.stderr.write('[json] %d genome slice(s) + index.json in %s/  '
                         '(%s rows, %s captains tested, %s never tested)\n'
                         % (n, a.json_out, format(run['rows_total'], ','),
                            format(run['captains_tested'], ','),
                            format(run['captains_untested'], ',')))
    if a.outdir:
        nf = write_site(rows, a.outdir, viz, "relocate — %s" % title, hdr, gff, busco,
                        groups, gkind, ins, haps, a.hapdb, a.assignment)
        print("wrote %d pages to %s/  (%d rows, %d columns read by name)"
              % (nf, a.outdir, len(rows), len(hdr)))
        return
    prov = provenance([("relocate stats", a.stats), ("gene models", a.gff),
                       ("BUSCO", a.busco), ("homology groups", a.groups),
                       ("insert stats", a.insert), ("haplotype db", a.hapdb)])
    body = build(rows, "relocate — %s" % title, truth_n, viz, gff, busco, groups,
                 gkind, ins, haps, a.hapdb, a.assignment, prov, len(hdr),
                 absent, absnotes)
    out = a.out or (a.stats.replace(".relocate.stats", "") + ".relocate.html")
    with open(out, "w") as fh:
        fh.write("<!doctype html><html lang=en><head><meta charset=utf-8>"
                 "<meta name=viewport content='width=device-width,initial-scale=1'>"
                 "<title>relocate — %s</title><style>%s</style></head><body>%s</body></html>"
                 % (html.escape(title), CSS, body))
    print("wrote %s  (%d rows, %d columns read by name)" % (out, len(rows), len(hdr)))


if __name__ == "__main__":
    main()
