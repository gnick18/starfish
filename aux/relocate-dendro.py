#!/usr/bin/env python3
"""Within-haplotype structure: order the elements of a haplotype, by k-mer content OR by sequence
divergence, and say which one you used.

  relocate-dendro.py --nodes nodes.txt --matrix element_cmp.csv --hap hap00001
  relocate-dendro.py --nodes nodes.txt --fasta windows.fna --hap hap00001 --distance snp
  relocate-dendro.py --nodes nodes.txt --matrix m.csv --fasta w.fna --all --distance both \\
                     --outdir dendro_out                       # the CHTC throughput path

WHY TWO DISTANCES, AND WHY BOTH SHIP.

A haplotype is a set of elements a clustering called "the same". Sorting them needs a distance, and
the two available distances measure DIFFERENT THINGS:

  kmer  1 - sourmash Jaccard over the WHOLE element window.
        Moves for sequence divergence AND for content difference. A 20 kb cargo swap moves it as
        much as thousands of SNPs would. Free -- the matrix is already computed by the clustering
        that defined the haplotype in the first place.

  snp   gap-compressed per-base divergence over ALIGNED regions only (minimap2 `de:f`).
        Blind to content that does not align, which is exactly what makes it the sequence axis.
        Costs one pairwise alignment per pair.

NEITHER IS A SUBSTITUTE FOR THE OTHER, AND THE DIFFERENCE IS THE INTERESTING PART. minimap2 returns
both axes from ONE run -- `de:f` for divergence and the aligned fraction for content -- so
`--distance both` does not subtract two incomparable numbers, it reports two measurements that were
made separately:

    low divergence + low aligned fraction  =  same lineage, different content   <- a cargo swap
    high divergence + high aligned fraction=  same content, diverged sequence   <- drift in place
    low + high                             =  near-identical copies
    high + low                             =  these are not the same thing

THE OUTPUT IS A SIMILARITY DENDROGRAM, NOT A CLADOGRAM, and the program will not let you call it
one: the `--distance` you chose is written into the Newick comment, the TSV, and the HTML caption.
A k-mer tree is a statement about similarity. Only the snp tree is about divergence, and even that
is over aligned regions of a pairwise alignment -- not a phylogeny with a model or support values.
Newick is emitted for exactly that reason: if you want a real tree, take the matrix or the Newick
to a real phylogenetics tool. This ships the standard format so nobody is stuck with UPGMA.

UPGMA IS HAND-ROLLED HERE ON PURPOSE. scipy is not a starfish dependency and this file ships with
the tool; average linkage is ~30 unambiguous lines and adding a numerical stack to install starfish
is a worse trade. If that ever stops being true, the Newick and the distance TSV are the seam.

TWO THINGS THIS REFUSES TO DRAW, because both would manufacture a result:
  * A haplotype whose pairs are all identical has NO internal structure. It gets a star and a
    sentence saying so, never a ladder built out of floating-point noise.
  * A pair with zero similarity is reported, not smoothed. Two elements in one haplotype that share
    nothing were chained together transitively (A~B, B~C, A perp C) -- that is a fact about the
    clustering, and it is the single most useful thing this program can tell you about a bin.
"""
import argparse
import csv
import math
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict

IDENT_EPS = 1e-3          # pairs closer than this are "identical at this measure"


# ----------------------------------------------------------------------------- inputs

def read_nodes(path):
    """element id -> haplotype id. Two columns, header tolerated."""
    hap = {}
    with open(path) as fh:
        first = fh.readline()
        if first and not first.lower().startswith(("id\t", "#")):
            f = first.rstrip("\n").split("\t")
            if len(f) >= 2:
                hap[f[0]] = f[1]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2:
                hap[f[0]] = f[1]
    if not hap:
        sys.exit("FATAL: %s produced no element->haplotype rows." % path)
    return hap


def kmer_dists(matrix_path, ids):
    """1 - Jaccard for every pair in `ids`, read from a sourmash `compare --csv` matrix.

    Streams: only rows belonging to `ids` are split, so the 800 MB / 14k-square case costs one pass
    and a few hundred parsed lines rather than 14k x 14k floats in memory.
    """
    with open(matrix_path) as fh:
        labels = next(csv.reader(fh))
    idx = {lab: i for i, lab in enumerate(labels)}
    missing = [e for e in ids if e not in idx]
    if missing:
        sys.exit("FATAL: %d of %d elements are absent from %s (first: %s).\nThe matrix and the "
                 "node table must come from the SAME run -- a partial overlap silently drops "
                 "elements from the tree."
                 % (len(missing), len(ids), matrix_path, missing[0]))
    want = {idx[e]: e for e in ids}
    cols = sorted(want)
    D = {}
    with open(matrix_path) as fh:
        fh.readline()
        for i, line in enumerate(fh):
            if i not in want:
                continue
            f = line.rstrip("\n").split(",")
            for c in cols:
                if c <= i:
                    continue
                try:
                    j = float(f[c])
                except (IndexError, ValueError):
                    continue
                D[(want[i], want[c])] = 1.0 - j
    return D


def _load_fasta(path, ids):
    keep, cur, buf = {}, None, []
    want = set(ids)
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur in want:
                    keep[cur] = "".join(buf)
                cur = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if cur in want:
        keep[cur] = "".join(buf)
    return keep


def snp_dists(fasta_path, ids, preset="asm20"):
    """Pairwise sequence divergence AND aligned fraction, from minimap2.

    Returns (div, alnfrac). `div` is minimap2's `de:f` -- gap-compressed per-base divergence, so an
    indel counts once rather than once per base, which is what keeps this the SEQUENCE axis instead
    of a second content axis. `alnfrac` is aligned block length over the shorter sequence: the
    content axis, from the same run.

    asm20 not asm5: this project already measured asm5 collapsing a real signal to 11 placements
    where asm20 gave 2,435. A preset that only aligns near-identical sequence cannot measure
    divergence -- it reports absence instead.
    """
    seqs = _load_fasta(fasta_path, ids)
    have = [e for e in ids if e in seqs]
    if len(have) < 2:
        return {}, {}
    div, frac = {}, {}
    with tempfile.TemporaryDirectory() as td:
        paths = {}
        for e in have:
            p = os.path.join(td, re.sub(r"[^A-Za-z0-9_.-]", "_", e) + ".fa")
            with open(p, "w") as fh:
                fh.write(">%s\n%s\n" % (e, seqs[e]))
            paths[e] = p
        for a in range(len(have)):
            for b in range(a + 1, len(have)):
                ea, eb = have[a], have[b]
                try:
                    out = subprocess.run(["minimap2", "-c", "-x", preset, "--secondary=no",
                                          paths[ea], paths[eb]],
                                         capture_output=True, text=True, timeout=600).stdout
                except (OSError, subprocess.TimeoutExpired) as exc:
                    sys.stderr.write("WARN: minimap2 failed on %s/%s: %s\n" % (ea, eb, exc))
                    continue
                blk, wsum, shorter = 0, 0.0, min(len(seqs[ea]), len(seqs[eb])) or 1
                for line in out.splitlines():
                    f = line.split("\t")
                    if len(f) < 12:
                        continue
                    try:
                        bl = int(f[10])
                    except ValueError:
                        continue
                    d = None
                    for tag in f[12:]:
                        if tag.startswith("de:f:"):
                            d = float(tag[5:])
                            break
                    if d is None:
                        continue
                    blk += bl
                    wsum += d * bl               # length-weighted: a 30 kb block outvotes a 300 bp one
                if blk:
                    div[(ea, eb)] = wsum / blk
                    frac[(ea, eb)] = min(blk / float(shorter), 1.0)
                else:
                    # NOT ZERO. Nothing aligned, so divergence was not measured.
                    frac[(ea, eb)] = 0.0
    return div, frac


# ----------------------------------------------------------------------------- clustering

def upgma(labels, D):
    """Average linkage. Returns (root, heights) where root is a nested tuple of leaf labels.

    Missing pairs are treated as NOT MEASURED and excluded from the average, never as distance 0
    or 1. A pair minimap2 could not align has no divergence; substituting a number there is how an
    unmeasured thing becomes a branch length.
    """
    def d(x, y):
        return D.get((x, y), D.get((y, x)))

    clusters = [((lab,), [lab]) for lab in labels]
    heights = {}
    node_of = {lab: (lab,) for lab in labels}
    while len(clusters) > 1:
        best, bi, bj = None, None, None
        for i in range(len(clusters)):
            for j in range(i + 1, len(clusters)):
                vals = [v for x in clusters[i][1] for y in clusters[j][1]
                        if (v := d(x, y)) is not None]
                if not vals:
                    continue
                m = sum(vals) / len(vals)
                if best is None or m < best:
                    best, bi, bj = m, i, j
        if best is None:
            # disconnected: nothing measurable joins the remaining clusters. Join them at the top
            # and mark it, rather than inventing a distance.
            merged = (tuple(c[0] for c in clusters), [x for c in clusters for x in c[1]])
            heights[merged[0]] = None
            return merged[0], heights
        ci, cj = clusters[bi], clusters[bj]
        node = (ci[0], cj[0])
        heights[node] = best
        newc = (node, ci[1] + cj[1])
        clusters = [c for k, c in enumerate(clusters) if k not in (bi, bj)] + [newc]
    return clusters[0][0], heights


def to_newick(node, heights, parent_h=None):
    if isinstance(node, str):
        lab = re.sub(r"[^A-Za-z0-9_.|-]", "_", node)
        return "%s:%.6f" % (lab, (parent_h or 0.0) / 2.0)
    h = heights.get(node)
    kids = ",".join(to_newick(c, heights, h) for c in node)
    if parent_h is None or h is None:
        return "(%s)" % kids
    return "(%s):%.6f" % (kids, max(parent_h - h, 0.0) / 2.0)


def leaves(node):
    if isinstance(node, str):
        return [node]
    return [x for c in node for x in leaves(c)]


# ----------------------------------------------------------------------------- reporting

def coherence(ids, D):
    """What the distances say about the BIN, before anything is drawn."""
    vals = sorted(v for v in (D.get((a, b), D.get((b, a)))
                             for i, a in enumerate(ids) for b in ids[i + 1:]) if v is not None)
    npair = len(ids) * (len(ids) - 1) // 2
    if not vals:
        return dict(n=len(ids), n_pairs=npair, measured=0, status="not_estimable")
    q = lambda p: vals[int(p * (len(vals) - 1))]
    n_ident = sum(1 for v in vals if v <= IDENT_EPS)
    n_null = sum(1 for v in vals if v >= 1.0 - IDENT_EPS)
    return dict(n=len(ids), n_pairs=npair, measured=len(vals),
                min=vals[0], p25=q(.25), median=q(.5), p75=q(.75), max=vals[-1],
                frac_identical=n_ident / len(vals), frac_zero_similarity=n_null / len(vals),
                status=("no_internal_structure" if vals[-1] - vals[0] <= IDENT_EPS
                        else "incoherent" if n_null else "resolvable"))


AXIS = {
    "kmer": ("k-mer content distance (1 - sourmash Jaccard, whole element)",
             "similarity: sequence divergence AND content difference together"),
    "snp":  ("sequence divergence (minimap2 de:f, aligned regions only)",
             "divergence over what aligned -- blind to content that did not align"),
}


LEAF_PX = 11.0          # .lf font-size
MONO_EM = 0.64          # per-char width of the mono face, UPPER bound (measured 0.564-0.622)
PLOTW = 470             # the dendrogram itself; the box grows for labels, the plot does not shrink


def render_svg(root, heights, ids, dist, rowh=17):
    """Rectangular dendrogram. x is distance; leaves on the right.

    THE BOX IS DERIVED FROM THE LABELS, not fixed. Element ids here are ome_contig_coord and run to
    35+ characters; a fixed width with the plot absorbing the difference silently ran them off the
    right edge (caught by figstyle.check_svg_bounds on the first render, at 0.64 em/char against a
    6.1 px/char guess). Sizing the box from the longest label makes the overflow unrepresentable
    rather than merely detected -- the same fix the clade tree needed on its radial labels.
    """
    lv = leaves(root)
    n = len(lv)
    ypos = {lab: 14 + i * rowh for i, lab in enumerate(lv)}
    hs = [h for h in heights.values() if h is not None]
    hmax = max(hs) if hs else 1.0
    labw = max((len(l) for l in lv), default=10) * LEAF_PX * MONO_EM
    plotw = PLOTW
    # left pad holds the widest axis tick, which is centred on x=12 and would otherwise go negative
    lpad = 12 + 6 * LEAF_PX * MONO_EM / 2.0
    width = int(lpad + plotw + 8 + labw + 12)
    xof = lambda h: lpad + plotw * (1.0 - min(h / hmax, 1.0) if hmax else 0.0)
    H = 14 + n * rowh + 46
    out = []

    def draw(node):
        if isinstance(node, str):
            return ypos[node], lpad + plotw
        ys, xs = [], []
        h = heights.get(node)
        x = xof(h) if h is not None else lpad
        for c in node:
            y, cx = draw(c)
            ys.append(y)
            out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="br"/>'
                       % (x, y, cx, y))
        out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="br"/>'
                   % (x, min(ys), x, max(ys)))
        return sum(ys) / len(ys), x

    draw(root)
    for lab in lv:
        out.append('<text class="lf" x="%.1f" y="%.1f">%s</text>'
                   % (lpad + plotw + 8, ypos[lab] + 3.5, esc(lab)))
    ax = 14 + n * rowh + 8
    out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="ax"/>'
               % (lpad, ax, lpad + plotw, ax))
    for t in range(5):
        v = hmax * t / 4.0
        x = xof(v)
        # the extreme ticks anchor inward: a centred label on the first tick goes negative
        anc = "start" if t == 4 else "end" if t == 0 else "middle"
        out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" class="ax"/>' % (x, ax, x, ax + 4))
        out.append('<text class="tk" x="%.1f" y="%.1f" text-anchor="%s">%.3f</text>'
                   % (x, ax + 15, anc, v))
    out.append('<text class="tk" x="%.1f" y="%.1f">%s</text>'
               % (lpad, ax + 30, esc(AXIS[dist][0])))
    return ('<svg viewBox="0 0 %d %d" width="%d" height="%d" role="img" aria-label="%s">%s</svg>'
            % (width, H + 14, width, H + 14, esc(AXIS[dist][0]), "".join(out)))


def esc(s):
    return (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
            .replace('"', "&quot;"))


CSS = """
body{margin:0;padding:26px;background:#fff;color:#16211f;
 font:14px/1.55 ui-sans-serif,-apple-system,"Segoe UI",Roboto,sans-serif;font-variant-numeric:tabular-nums}
h1{font-size:20px;margin:0 0 4px}h2{font-size:13px;text-transform:uppercase;letter-spacing:.05em;
 color:#5a6560;margin:0 0 10px}
.sub{color:#5a6560;margin:0 0 22px;max-width:78ch}
.card{border:1px solid #d9dcda;border-radius:9px;padding:16px 18px;margin:0 0 18px;overflow-x:auto}
.note{color:#5a6560;font-size:12.5px;margin:10px 0 0;max-width:80ch}
.note b{color:#16211f}
.warn{border-left:3px solid #d55e00}
.br{stroke:#0072b2;stroke-width:1.5;fill:none}
.ax{stroke:#d9dcda;stroke-width:1}
.lf{font:11px ui-monospace,SFMono-Regular,Menlo,monospace;fill:#16211f}
.tk{font:10px ui-monospace,SFMono-Regular,Menlo,monospace;fill:#5a6560}
table{border-collapse:collapse;font-size:12.5px;width:100%}
th,td{text-align:left;padding:4px 12px 4px 0;border-bottom:1px solid #d9dcda}
th{font-size:11px;text-transform:uppercase;letter-spacing:.04em;color:#5a6560;font-weight:620}
code{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:12px}
"""


def frac(n, d, p=1):
    if not d:
        return "%d of 0 (not estimable)" % n
    return "%s of %s (%.*f%%)" % (format(n, ","), format(d, ","), p, 100.0 * n / d)


def hap_html(hapid, ids, results):
    P = ['<!doctype html><html lang=en><head><meta charset=utf-8>'
         '<meta name=viewport content="width=device-width,initial-scale=1">'
         '<title>%s &mdash; within-haplotype similarity</title><style>%s</style></head><body>'
         % (esc(hapid), CSS)]
    P.append('<h1>%s &mdash; internal structure of one haplotype</h1>' % esc(hapid))
    P.append('<p class="sub">%d elements. These are <b>similarity dendrograms, not cladograms</b>: '
             'UPGMA over a pairwise distance, no substitution model and no support values. Newick '
             'is written alongside so a real phylogenetics tool can take over.</p>' % len(ids))
    for dist in ("kmer", "snp"):
        r = results.get(dist)
        if not r:
            continue
        co = r["coherence"]
        P.append('<div class="card%s"><h2>%s</h2>'
                 % (" warn" if co["status"] in ("incoherent", "no_internal_structure") else "",
                    esc(AXIS[dist][0])))
        P.append('<p class="note">Measures <b>%s</b>.</p>' % esc(AXIS[dist][1]))
        if co["status"] == "not_estimable":
            P.append('<p class="note"><b>Not estimable.</b> No pair in this haplotype produced a '
                     'measurement on this axis. That is not a distance of zero and not a distance '
                     'of one &mdash; nothing was measured, and no tree is drawn.</p></div>')
            continue
        if co["status"] == "no_internal_structure":
            P.append('<p class="note"><b>No internal structure.</b> All %s measured pairs are '
                     'identical to within %g on this axis. There is nothing to sort, so no tree is '
                     'drawn &mdash; a ladder here would be built out of floating-point noise.</p>'
                     '</div>' % (format(co["measured"], ","), IDENT_EPS))
            continue
        P.append(r["svg"])
        P.append('<table><tr><th>pairs measured</th><th>min</th><th>median</th><th>max</th>'
                 '<th>identical</th><th>share nothing</th></tr>'
                 '<tr><td>%s</td><td>%.4f</td><td>%.4f</td><td>%.4f</td><td>%s</td>'
                 '<td>%s</td></tr></table>'
                 % (frac(co["measured"], co["n_pairs"]), co["min"], co["median"], co["max"],
                    frac(int(round(co["frac_identical"] * co["measured"])), co["measured"]),
                    frac(int(round(co["frac_zero_similarity"] * co["measured"])), co["measured"])))
        if co["status"] == "incoherent":
            P.append('<p class="note"><b>This bin is not one thing.</b> %s of its measured pairs '
                     'share no detectable similarity at all. Those elements were joined '
                     'transitively by the clustering (A~B, B~C, A&perp;C), so any per-haplotype '
                     'statement about this bin &mdash; including which species it was "found in" '
                     '&mdash; is counting more than one object.</p>'
                     % frac(int(round(co["frac_zero_similarity"] * co["measured"])),
                            co["measured"]))
        P.append('</div>')
    if "kmer" in results and "snp" in results:
        P.append(decomp_card(results))
    P.append('</body></html>')
    return "\n".join(P)


def decomp_card(results):
    """The reason both distances ship: where they DISAGREE is where the content moved."""
    kd, sd = results["kmer"]["D"], results["snp"]["D"]
    af = results["snp"].get("alnfrac", {})
    rows = []
    for key, kv in kd.items():
        sv = sd.get(key, sd.get((key[1], key[0])))
        a = af.get(key, af.get((key[1], key[0])))
        if sv is None or a is None:
            continue
        rows.append((kv, sv, a, key))
    if not rows:
        return ('<div class="card"><h2>Divergence vs content</h2><p class="note">Not estimable: no '
                'pair has both a k-mer distance and an alignment, so the two axes cannot be '
                'compared for this haplotype.</p></div>')
    swaps = [r for r in rows if r[1] <= 0.02 and r[2] <= 0.6]
    P = ['<div class="card"><h2>Divergence vs content &mdash; where the two axes disagree</h2>']
    P.append('<p class="note">minimap2 returns both from one run, so these are two measurements, '
             'not one number split in two. <b>Low divergence with a low aligned fraction is the '
             'cargo-swap shape</b>: the same sequence, carrying different content.</p>')
    P.append('<table><tr><th>pair</th><th>divergence</th><th>aligned fraction</th>'
             '<th>k-mer distance</th></tr>')
    for kv, sv, a, key in sorted(rows, key=lambda r: (r[1], -r[2]))[:12]:
        P.append('<tr><td><code>%s</code> &middot; <code>%s</code></td><td>%.4f</td>'
                 '<td>%.3f</td><td>%.4f</td></tr>' % (esc(key[0]), esc(key[1]), sv, a, kv))
    P.append('</table>')
    P.append('<p class="note"><b>%s</b> of comparable pairs sit in the cargo-swap quadrant '
             '(divergence &le; 0.02 with aligned fraction &le; 0.60): near-identical where they '
             'align, sharing less than two thirds of their length. That combination is not '
             'reachable by drift.</p>' % frac(len(swaps), len(rows)))
    return "".join(P) + "</div>"


# ----------------------------------------------------------------------------- driver

def run_one(hapid, ids, args):
    results = {}
    want = ["kmer", "snp"] if args.distance == "both" else [args.distance]
    for dist in want:
        if dist == "kmer":
            if not args.matrix:
                sys.exit("FATAL: --distance %s needs --matrix" % args.distance)
            D = kmer_dists(args.matrix, ids)
            extra = {}
        else:
            if not args.fasta:
                sys.exit("FATAL: --distance %s needs --fasta" % args.distance)
            D, af = snp_dists(args.fasta, ids, args.preset)
            extra = {"alnfrac": af}
        co = coherence(ids, D)
        r = dict(D=D, coherence=co, **extra)
        if co["status"] in ("resolvable", "incoherent"):
            root, heights = upgma(ids, D)
            r["svg"] = render_svg(root, heights, ids, dist)
            r["newick"] = to_newick(root, heights) + ";"
        results[dist] = r
    return results


METRIC_COLS = ["haplotype", "distance", "n", "n_pairs", "measured", "status", "min", "p25",
               "median", "p75", "max", "frac_identical", "frac_zero_similarity"]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nodes", required=True, help="element<TAB>haplotype")
    ap.add_argument("--matrix", help="sourmash compare --csv matrix (kmer distance)")
    ap.add_argument("--fasta", help="element window sequences (snp distance)")
    ap.add_argument("--hap", action="append", help="haplotype id; repeatable")
    ap.add_argument("--all", action="store_true", help="every haplotype with >= --min-n members")
    ap.add_argument("--min-n", type=int, default=3)
    ap.add_argument("--max-n", type=int, default=0,
                    help="skip haplotypes larger than this (0 = no cap). The snp path is O(n^2) "
                         "alignments; a 379-member bin is 71,631 of them.")
    ap.add_argument("--distance", choices=["kmer", "snp", "both"], default="kmer")
    ap.add_argument("--preset", default="asm20")
    ap.add_argument("--outdir", default="dendro_out")
    ap.add_argument("--metrics", default=None, help="TSV of per-haplotype coherence (default "
                                                    "<outdir>/haplotype_coherence.tsv)")
    a = ap.parse_args()

    hap = read_nodes(a.nodes)
    members = defaultdict(list)
    for e, h in hap.items():
        members[h].append(e)
    for h in members:
        members[h].sort()

    if a.all:
        todo = [h for h, v in sorted(members.items()) if len(v) >= a.min_n
                and (not a.max_n or len(v) <= a.max_n)]
    elif a.hap:
        todo = a.hap
        for h in todo:
            if h not in members:
                sys.exit("FATAL: haplotype %s is not in %s" % (h, a.nodes))
    else:
        sys.exit("FATAL: give --hap or --all.")
    if not todo:
        sys.exit("FATAL: no haplotype met the filters (min-n=%d, max-n=%s). An empty run is not a "
                 "result." % (a.min_n, a.max_n or "none"))

    os.makedirs(a.outdir, exist_ok=True)
    mpath = a.metrics or os.path.join(a.outdir, "haplotype_coherence.tsv")
    mf = open(mpath, "w")
    mf.write("#" + "\t".join(METRIC_COLS) + "\n")
    sys.stderr.write("[dendro] %d haplotype(s), distance=%s\n" % (len(todo), a.distance))

    for h in todo:
        ids = members[h]
        res = run_one(h, ids, a)
        for dist, r in res.items():
            co = r["coherence"]
            mf.write("\t".join(str(co.get(c, "")) if c not in ("haplotype", "distance")
                               else (h if c == "haplotype" else dist)
                               for c in METRIC_COLS) + "\n")
            if "newick" in r:
                with open(os.path.join(a.outdir, "%s.%s.nwk" % (h, dist)), "w") as fh:
                    fh.write("[distance=%s; UPGMA; NOT a phylogeny] %s\n" % (dist, r["newick"]))
        with open(os.path.join(a.outdir, "%s.html" % h), "w") as fh:
            fh.write(hap_html(h, ids, res))
        st = "/".join("%s=%s" % (d, r["coherence"]["status"]) for d, r in res.items())
        sys.stderr.write("[dendro] %-12s n=%-4d %s\n" % (h, len(ids), st))
    mf.close()
    sys.stderr.write("[dendro] wrote %s and %d page(s) to %s\n"
                     % (mpath, len(todo), a.outdir))


if __name__ == "__main__":
    main()
