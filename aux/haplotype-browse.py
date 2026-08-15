#!/usr/bin/env python3
"""Browse the haplotype database as self-contained HTML: one index, one page per haplotype.

  haplotype-browse.py --db hap.sqlite --assignment k510_j005_i15 --outdir hapdb_html
                      [--min-n 2] [--limit 400] [--dendro-dir dendro_out]

This is the click-through: for a haplotype, every isolate, species and genus it has been seen in.

WHAT THE PAGE REFUSES TO DO, and why each refusal is load-bearing rather than decorative.

1. IT WILL NOT SHOW A SPAN WITHOUT ITS COHERENCE. "Seen in 7 species" is the most quotable thing
   this database produces and the easiest to get wrong: on the incumbent assignment, FIVE of the ten
   widest taxonomic spans sit in bins containing element pairs that share no detectable similarity.
   Those bins are not one object, so their species count is counting more than one thing. The count
   and the coherence are rendered in the same cell, never in separate columns a reader can
   accidentally separate.

2. IT WILL NOT PRESENT A PROVISIONAL SUBSTRATE AS A FINISHED ONE. If the element set has
   boundary_resolved = 0, its spans are min/max over DETECTED MACHINERY GENES -- an annotation-depth
   proxy, not a measurement -- and every within-haplotype similarity computed on it is confounded by
   that. The banner is on the index AND on every haplotype page, because pages get shared
   individually and a caveat that lives only on the index is a caveat that will be missed.

3. IT WILL NOT RANK BY A NUMBER IT CANNOT DEFEND. Sorting the index by n_species would put the
   chained bins at the top and read as "the best movers". The default order is coherence first,
   then span -- so the bins you can actually believe lead.

4. AN ABSENT MEASUREMENT IS LABELLED, NEVER BLANK. 'unmeasured' is not 'coherent';
   'singleton_no_pairs' is not 'unmeasured'. A blank cell is indistinguishable from a zero.

Self-contained: no network, no CDN, no fonts. Light only -- these get printed and pasted.
"""
import argparse
import html
import math
import os
import sqlite3
import sys

COH_STYLE = {
    "resolvable":            ("#0072b2", "internally consistent"),
    "incoherent":            ("#d55e00", "NOT ONE OBJECT"),
    "no_internal_structure": ("#5a6560", "all members identical"),
    "singleton_no_pairs":    ("#8f9995", "one element, no pairs"),
    "unmeasured":            ("#cc79a7", "coherence UNMEASURED"),
}

CSS = """
*{box-sizing:border-box}
body{margin:0;background:#fff;color:#16211f;font:14px/1.55 ui-sans-serif,-apple-system,
 "Segoe UI",Roboto,sans-serif;font-variant-numeric:tabular-nums}
.wrap{max-width:1180px;margin:0 auto;padding:34px 26px 60px}
h1{font-size:24px;margin:0 0 6px;letter-spacing:-.01em}
h2{font-size:13px;text-transform:uppercase;letter-spacing:.05em;color:#5a6560;margin:26px 0 10px}
.sub{color:#5a6560;margin:0 0 20px;max-width:80ch}
a{color:#0072b2}
.card{border:1px solid #d9dcda;border-radius:9px;padding:16px 18px;margin:0 0 18px;overflow-x:auto}
.prov{border-left:3px solid #d55e00}
.note{color:#5a6560;font-size:12.5px;margin:8px 0 0;max-width:84ch}
.note b{color:#16211f}
table{border-collapse:collapse;width:100%;font-size:13px}
th,td{text-align:left;padding:6px 12px 6px 0;border-bottom:1px solid #e6e5e0;vertical-align:top}
th{font-size:11px;text-transform:uppercase;letter-spacing:.04em;color:#5a6560;font-weight:640}
code,.mono{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:12px}
.pill{display:inline-block;font-size:10.5px;letter-spacing:.03em;padding:1px 7px;border-radius:99px;
 border:1px solid currentColor;white-space:nowrap}
.span{font-weight:640}
tr.bad td{background:#fff6f1}
.big{font-size:26px;font-weight:660;letter-spacing:-.02em}
.kv{display:flex;flex-wrap:wrap;gap:26px;margin:2px 0 0}
.kv div{min-width:104px}
.kv .lab{font-size:11px;text-transform:uppercase;letter-spacing:.04em;color:#5a6560}
"""


def esc(x):
    return html.escape(str(x)) if x is not None else ""


def pill(coh):
    col, lab = COH_STYLE.get(coh, ("#5a6560", coh or "unknown"))
    return '<span class="pill" style="color:%s">%s</span>' % (col, esc(lab))


def ident(j, k, measure):
    """A Jaccard printed WITH the identity it implies. At k=510 J ~ p**k is near-vertical, so a raw
    Jaccard reads as 'barely similar' when it is 99.7% identity. Both lanes on this project misread
    the same number that way; the conversion belongs in code, not in whoever writes the caption."""
    if j is None or measure != "jaccard" or not k or j <= 0:
        return ""
    return " &asymp; %.2f%% identity" % (100.0 * math.exp(math.log(j) / k))


def head(title, extra=""):
    return ('<!doctype html><html lang=en><head><meta charset=utf-8>'
            '<meta name=viewport content="width=device-width,initial-scale=1">'
            '<title>%s</title><style>%s</style></head><body><div class="wrap">%s'
            % (esc(title), CSS, extra))


def provisional_banner(es):
    """es = (element_set_id, boundary_method, boundary_resolved, snapshot_date, n_elements)"""
    if es[2]:
        return ('<div class="card"><h2>Element set</h2><p class="note">'
                '<code>%s</code> &middot; boundaries <b>resolved</b> via <code>%s</code>%s. Spans '
                'are measurements.</p></div>'
                % (esc(es[0]), esc(es[1]),
                   " &middot; " + esc(es[3]) if es[3] else ""))
    return ('<div class="card prov"><h2>&#9888; Provisional &mdash; this element set has no '
            'resolved boundaries</h2><p class="note">'
            'Element set <code>%s</code> (<code>%s</code>%s). Each span is <b>min/max over detected '
            'machinery genes</b>, not a measured boundary &mdash; so two true copies annotated to '
            'different depth differ in span with <i>no difference in sequence</i>. '
            '<b>Every within-haplotype similarity on this page is confounded by that</b>, and the '
            'incoherence figures are an <b>upper bound</b> rather than a measurement. Treat every '
            'number here as provisional until the corpus is re-run on resolved boundaries.</p>'
            '</div>' % (esc(es[0]), esc(es[1]), " &middot; " + esc(es[3]) if es[3] else ""))


def build_index(con, aid, haps, es, meta, outdir, wrote):
    k, measure = meta
    tot = len(haps)
    counts = {}
    for h in haps:
        counts[h[9]] = counts.get(h[9], 0) + 1
    P = [head("Haplotypes — %s" % aid)]
    P.append('<h1>Haplotype browser</h1>')
    P.append('<p class="sub">Assignment <code>%s</code> &middot; k=%s &middot; measure '
             '<code>%s</code>. One page per haplotype: every isolate, species and genus it has been '
             'seen in.</p>' % (esc(aid), esc(k), esc(measure)))
    P.append(provisional_banner(es))

    P.append('<div class="card"><h2>Coherence &mdash; is each bin one object?</h2><div class="kv">')
    for st in ("resolvable", "incoherent", "no_internal_structure", "singleton_no_pairs",
               "unmeasured"):
        n = counts.get(st, 0)
        col = COH_STYLE[st][0]
        P.append('<div><div class="big" style="color:%s">%s</div><div class="lab">%s</div>'
                 '<div class="lab">%.1f%% of %s</div></div>'
                 % (col, format(n, ","), COH_STYLE[st][1], 100.0 * n / tot if tot else 0,
                    format(tot, ",")))
    P.append('</div><p class="note"><b>&ldquo;Unmeasured&rdquo; is not &ldquo;coherent&rdquo;</b> '
             '&mdash; no coherence input means nothing passed. <b>&ldquo;One element, no '
             'pairs&rdquo; is not &ldquo;unmeasured&rdquo;</b> &mdash; a singleton structurally '
             'cannot have a pairwise coherence, so it is reported apart rather than folded into a '
             'measurement gap.</p></div>')

    P.append('<div class="card"><h2>Haplotypes</h2>')
    P.append('<p class="note">Ordered by <b>coherence first, then taxonomic span</b> &mdash; '
             'deliberately NOT by span alone. Sorting by species count puts the chained bins at the '
             'top, where they read as the best movers.</p>')
    P.append('<table><tr><th>haplotype</th><th>elements</th><th>isolates</th>'
             '<th>taxonomic span &amp; whether it means anything</th>'
             '<th>within-haplotype similarity</th><th>pairs sharing nothing</th></tr>')
    for hid, ne, no, nsp, ng, npair, mn, md, mx, coh, fz in haps:
        bad = coh in ("incoherent", "unmeasured")
        link = ('<a href="%s.html">%s</a>' % (esc(hid), esc(hid))) if hid in wrote else esc(hid)
        span = ('<span class="span">%d species / %d genera</span> %s' % (nsp, ng, pill(coh)))
        if coh == "incoherent":
            span += ('<div class="note" style="margin:3px 0 0">counts more than one object &mdash; '
                     'not one element&rsquo;s range</div>')
        sim = ("&mdash;" if md is None
               else "median %.3f%s" % (md, ident(md, k, measure)))
        P.append('<tr class="%s"><td class="mono">%s</td><td>%d</td><td>%d</td><td>%s</td>'
                 '<td>%s</td><td>%s</td></tr>'
                 % ("bad" if bad else "", link, ne, no, span, sim,
                    "&mdash;" if fz is None else "%.1f%% of %s" % (100 * fz, format(npair, ","))))
    P.append('</table></div>')
    P.append('<p class="note">Generated by <code>haplotype-browse.py</code> from the haplotype '
             'database. Nothing on this page was transmitted anywhere.</p>')
    P.append("</div></body></html>")
    open(os.path.join(outdir, "index.html"), "w").write("\n".join(P))


def build_hap(con, aid, hid, es, meta, outdir, dendro_dir):
    k, measure = meta
    row = con.execute("SELECT n_elements,n_omes,n_species,n_genera,n_pairs,min_jaccard,"
                      "median_jaccard,max_jaccard,coherence,frac_pairs_zero FROM haplotype "
                      "WHERE assignment_id=? AND haplotype_id=?", (aid, hid)).fetchone()
    ne, no, nsp, ng, npair, mn, md, mx, coh, fz = row
    P = [head("%s — within-haplotype view" % hid)]
    P.append('<p class="note"><a href="index.html">&larr; all haplotypes</a></p>')
    P.append('<h1>%s</h1>' % esc(hid))
    P.append('<p class="sub">Assignment <code>%s</code> &middot; k=%s &middot; measure '
             '<code>%s</code></p>' % (esc(aid), esc(k), esc(measure)))
    P.append(provisional_banner(es))

    P.append('<div class="card%s"><h2>Is this bin one object?</h2><div class="kv">'
             % (" prov" if coh in ("incoherent", "unmeasured") else ""))
    for lab, val in (("elements", format(ne, ",")), ("isolates", format(no, ",")),
                     ("species", format(nsp, ",")), ("genera", format(ng, ","))):
        P.append('<div><div class="big">%s</div><div class="lab">%s</div></div>' % (val, lab))
    P.append('</div><p class="note">%s' % pill(coh))
    if md is not None:
        P.append(' &middot; within-haplotype %s: min %.4f, median <b>%.4f</b>%s, max %.4f over %s '
                 'pairs &middot; <b>%.1f%%</b> of pairs share nothing.'
                 % (esc(measure), mn, md, ident(md, k, measure), mx, format(npair, ","),
                    100 * (fz or 0)))
    P.append('</p>')
    if coh == "incoherent":
        P.append('<p class="note"><b>This bin is not one object.</b> Some of its elements share no '
                 'detectable similarity at all; they were joined transitively by the clustering '
                 '(A~B, B~C, A&perp;C). <b>Its %d-species span therefore counts more than one '
                 'thing and must not be quoted as one element&rsquo;s range.</b></p>' % nsp)
    elif coh == "unmeasured":
        P.append('<p class="note"><b>Coherence was not measured for this bin</b> &mdash; which is '
                 'not the same as coherent. Nothing here has passed a check.</p>')
    elif coh == "no_internal_structure":
        P.append('<p class="note">Every measured pair is identical, so there is nothing to sort '
                 'and no internal ordering is shown. That is a result, not a gap.</p>')
    P.append('</div>')

    dend = None
    if dendro_dir:
        for cand in ("%s.html" % hid,):
            if os.path.exists(os.path.join(dendro_dir, cand)):
                dend = cand
    if dend:
        P.append('<div class="card"><h2>Internal structure</h2><p class="note">'
                 '<a href="%s">Similarity dendrogram for %s</a> &mdash; a UPGMA tree over a '
                 'pairwise distance, <b>not a cladogram</b>: no substitution model, no support '
                 'values.</p></div>' % (esc(os.path.join(dendro_dir, dend)), esc(hid)))

    P.append('<div class="card"><h2>Every isolate, species and genus this haplotype has been seen '
             'in</h2>')
    q = con.execute("SELECT o.genus,o.species,o.ome,e.element_id,e.contig,e.span_bp,"
                    "at.median_j_to_rest,at.n_zero_pairs "
                    "FROM membership m JOIN assignment a ON a.assignment_id=m.assignment_id "
                    "JOIN element e ON e.element_id=m.element_id "
                    "AND e.element_set_id=a.element_set_id "
                    "JOIN ome o ON o.ome=e.ome "
                    "LEFT JOIN element_attachment at ON at.element_id=m.element_id "
                    "AND at.assignment_id=m.assignment_id "
                    "WHERE m.assignment_id=? AND m.haplotype_id=? "
                    "ORDER BY o.genus, o.species, o.ome", (aid, hid)).fetchall()
    P.append('<table><tr><th>genus</th><th>species</th><th>isolate</th><th>element</th>'
             '<th>span (bp)</th><th>attachment</th></tr>')
    for gn, sp, ome, eid, ctg, span, att, nz in q:
        a_txt = "&mdash;" if att is None else ("%.3f" % att +
                                               ("" if nz is None else " &middot; %d zero" % nz))
        P.append('<tr><td>%s</td><td><i>%s</i></td><td class="mono">%s</td>'
                 '<td class="mono">%s</td><td>%s</td><td>%s</td></tr>'
                 % (esc(gn or "&mdash;"), esc((sp or "no mapping").replace("_", " ")), esc(ome),
                    esc(eid), "&mdash;" if span is None else format(span, ","), a_txt))
    P.append('</table>')
    if not es[2]:
        P.append('<p class="note"><b>span is not a boundary here.</b> It is min/max over detected '
                 'machinery genes, so it moves with annotation depth and must not be read as '
                 'element size.</p>')
    if all(r[6] is None for r in q):
        P.append('<p class="note">Attachment scores are not loaded for this assignment. Blank is '
                 'not zero &mdash; nothing has been measured per element here.</p>')
    P.append('</div></div></body></html>')
    open(os.path.join(outdir, "%s.html" % hid), "w").write("\n".join(P))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", required=True)
    ap.add_argument("--assignment", required=True)
    ap.add_argument("--outdir", default="hapdb_html")
    ap.add_argument("--min-n", type=int, default=2,
                    help="skip haplotypes with fewer elements (default 2: a singleton has no "
                         "internal view to show)")
    ap.add_argument("--limit", type=int, default=0, help="cap pages written (0 = no cap)")
    ap.add_argument("--dendro-dir", default=None,
                    help="directory of relocate-dendro.py output to link to, if present")
    a = ap.parse_args()

    con = sqlite3.connect(a.db)
    r = con.execute("SELECT s.element_set_id,s.boundary_method,s.boundary_resolved,"
                    "s.snapshot_date,s.n_elements,a.k,a.similarity_measure "
                    "FROM assignment a JOIN element_set s ON s.element_set_id=a.element_set_id "
                    "WHERE a.assignment_id=?", (a.assignment,)).fetchone()
    if not r:
        sys.exit("FATAL: assignment %s is not in %s" % (a.assignment, a.db))
    es, meta = r[:5], (r[5], r[6])

    haps = con.execute(
        "SELECT haplotype_id,n_elements,n_omes,n_species,n_genera,n_pairs,min_jaccard,"
        "median_jaccard,max_jaccard,coherence,frac_pairs_zero FROM haplotype "
        "WHERE assignment_id=? AND n_elements>=? "
        # coherence first, then span. Ordering by span alone puts the chained bins on top.
        "ORDER BY CASE coherence WHEN 'resolvable' THEN 0 WHEN 'no_internal_structure' THEN 1 "
        "WHEN 'incoherent' THEN 2 WHEN 'unmeasured' THEN 3 ELSE 4 END, "
        "n_species DESC, n_elements DESC", (a.assignment, a.min_n)).fetchall()
    if not haps:
        sys.exit("FATAL: no haplotype in %s has >= %d elements. An empty browser is not a result."
                 % (a.assignment, a.min_n))

    os.makedirs(a.outdir, exist_ok=True)
    todo = haps[:a.limit] if a.limit else haps
    wrote = set()
    for h in todo:
        build_hap(con, a.assignment, h[0], es, meta, a.outdir, a.dendro_dir)
        wrote.add(h[0])
    build_index(con, a.assignment, haps, es, meta, a.outdir, wrote)
    n_inc = sum(1 for h in haps if h[9] == "incoherent")
    sys.stderr.write("[browse] %s: %d haplotype pages + index in %s/  (%d of %d listed bins are "
                     "flagged NOT ONE OBJECT%s)\n"
                     % (a.assignment, len(wrote), a.outdir, n_inc, len(haps),
                        "" if es[2] else "; element set is PROVISIONAL, no resolved boundaries"))
    con.close()


if __name__ == "__main__":
    main()
