#!/usr/bin/env python3
"""Plot a relocate walk-tolerance sweep produced by aux/relocate-gne.sh.

  relocate-gne-plot.py sweep.gne.tsv [-o sweep.png] [--dpi 150]

TWO PANELS SHARING ONE X AXIS -- NEVER A DUAL-AXIS CHART. Call count and sharedSpan are different
quantities in different units; overlaying them on twin y-scales invites reading the shape of one as
the scale of the other, and the reader would then conclude that bigger is always better. They are a
GAIN curve and a RISK curve and they must be read together:

    take the tolerance where CALLS have saturated but median SPAN has not yet climbed.

  * calls still rising            -> tolerance too low, real relocations are being cut short at a
                                     cargo block and reported as SAME_SITE
  * span climbing, calls flat     -> the walk is leaping GENUINE boundaries into unrelated sequence.
                                     That failure never raises an error; it only inflates span.

Inspired by cblaster's `gne`, which sweeps maximum intergenic distance and plots cluster count and
size so the threshold is chosen from data rather than assumed.
"""
import argparse
import csv
import sys

# Categorical slots 1-4 of the validated reference palette (checked with the skill's
# validate_palette.js: lightness band PASS, chroma floor PASS, CVD separation PASS at worst
# adjacent dE 9.1 protan, normal-vision floor PASS at 22.9). Two slots carry a contrast WARN
# against a light surface, which obligates visible labels -- so every series is in the legend AND
# the final point is directly labelled, never identified by colour alone.
SERIES = [
    ("DIFFERENT_SITE",      "#2a78d6"),
    ("DIFFERENT_SITE_WEAK", "#eb6834"),
    ("ONE_SIDED",           "#1baf7a"),
    ("SAME_SITE",           "#eda100"),
]
LENGTH_MAX = 800000          # relocate's --length maximum; span past it is OVERLONG
SPAN_COLOR = "#4a3aa7"          # violet, slot 7 -- a different job, so a different hue
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e6e5e0"


def load(path):
    rows = []
    with open(path) as fh:
        for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"):
            if not r.get("value") or r.get("n_rows") in (None, "", "NA"):
                continue            # NA = that sweep point produced no stats; drop, never plot as 0
            try:
                r["value"] = float(r["value"])
                r["median_sharedSpan"] = float(r["median_sharedSpan"])
                for k, _ in SERIES:
                    r[k] = float(r.get(k) or 0)
            except ValueError:
                continue
            rows.append(r)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tsv")
    ap.add_argument("-o", "--out", default=None)
    ap.add_argument("--dpi", type=int, default=150)
    a = ap.parse_args()

    rows = load(a.tsv)
    if not rows:
        sys.exit("no usable sweep rows in %s -- every point may have failed (all NA). "
                 "Check the per-run logs before plotting; an empty plot is not a null result."
                 % a.tsv)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter

    params = sorted({r["param"] for r in rows})
    fig, axes = plt.subplots(2, len(params), figsize=(5.6 * len(params), 6.4),
                             sharex="col", squeeze=False,
                             gridspec_kw={"height_ratios": [1.25, 1], "hspace": 0.16, "wspace": 0.22})
    kb = FuncFormatter(lambda v, _: ("%g" % (v / 1000.0)) + "kb")

    for ci, param in enumerate(params):
        d = sorted([r for r in rows if r["param"] == param], key=lambda r: r["value"])
        x = [r["value"] for r in d]
        top, bot = axes[0][ci], axes[1][ci]

        for name, colour in SERIES:
            y = [r[name] for r in d]
            top.plot(x, y, color=colour, lw=2, marker="o", ms=5,
                     mec="white", mew=1.0, label=name, zorder=3)

        # RISK PANEL. Two things were wrong in the first version and both misled a reader:
        #   1. the y-axis was auto-scaled, so a 132-180kb wobble rendered as a collapse to zero.
        #      A risk curve MUST start at 0 -- the question is "has span taken off", which is about
        #      absolute magnitude, not about the shape of noise.
        #   2. only the MEDIAN was drawn, and the median stays calm while the walk runs away.
        #      max_sharedSpan is where a runaway actually shows: it reached 1,592,466 bp on aspluc6
        #      against an 800kb --length ceiling, and the median never moved.
        yb = [r["median_sharedSpan"] for r in d]
        bot.plot(x, yb, color=SPAN_COLOR, lw=2, marker="o", ms=5,
                 mec="white", mew=1.0, zorder=3, label="median sharedSpan")
        ymax = [float(r.get("max_sharedSpan") or 0) for r in d]
        if any(ymax):
            bot.plot(x, ymax, color=SPAN_COLOR, lw=1.6, ls=(0, (4, 2)), marker="o", ms=4,
                     mec="white", mew=0.8, alpha=0.85, zorder=3, label="max sharedSpan")
        bot.set_ylim(0, max(max(ymax or [0]), max(yb or [0])) * 1.12 or 1)
        # the --length ceiling: span above this is OVERLONG territory, i.e. the walk has left the
        # element. Drawing it turns "is this number big" into a question with an answer.
        if LENGTH_MAX and any(v > LENGTH_MAX * 0.5 for v in ymax + yb):
            bot.axhline(LENGTH_MAX, color="#b3391c", lw=1.2, ls=(0, (2, 2)), zorder=2)
            bot.annotate("--length max (%gkb)" % (LENGTH_MAX / 1000.0),
                         (x[0], LENGTH_MAX), textcoords="offset points", xytext=(2, 4),
                         fontsize=7.2, color="#b3391c", va="bottom")

        for ax in (top, bot):
            ax.set_xscale("log")
            ax.xaxis.set_major_formatter(kb)
            # a log axis emits minor labels like "2 x 10^4" that collide with the kb majors
            ax.xaxis.set_minor_formatter(plt.NullFormatter())
            ax.grid(True, which="major", color=GRID, lw=0.8, zorder=0)
            ax.set_axisbelow(True)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
            for s in ("left", "bottom"):
                ax.spines[s].set_color(GRID)
            ax.tick_params(colors=MUTED, labelsize=8.5)
            # headroom so the series labels below sit INSIDE the axes rather than off the figure
            ax.set_xlim(min(x) / 1.35, max(x) * 2.6)

        # direct labels last, once xlim is fixed, and clipped to the axes so they can never
        # run off the canvas the way they did on the first render
        for name, colour in SERIES:
            y = [r[name] for r in d]
            if y:
                top.annotate(name, (x[-1], y[-1]), textcoords="offset points",
                             xytext=(7, 0), va="center", fontsize=7.2, color=colour,
                             annotation_clip=True)

        top.set_title("--%s" % param, color=INK, fontsize=11, pad=10, loc="left")
        if ci == 0:
            top.set_ylabel("calls  (GAIN)", color=INK, fontsize=9.5)
            bot.set_ylabel("sharedSpan bp  (RISK)", color=INK, fontsize=9.5)
        bot.set_xlabel("tolerance (log scale)", color=MUTED, fontsize=9)
        bot.yaxis.set_major_formatter(kb)

    axes[1][0].legend(frameon=False, fontsize=7.6, loc="upper left", labelcolor=MUTED,
                      handlelength=1.8)
    # legend below the panels: at the top-left it sat on the SAME_SITE curve, which starts high
    handles, labels = axes[0][0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, fontsize=8.5, ncol=4,
               loc="lower center", bbox_to_anchor=(0.5, 0.005),
               labelcolor=MUTED, handlelength=1.8, columnspacing=2.2)

    fig.suptitle("relocate walk-tolerance sweep", color=INK, fontsize=13, x=0.012, ha="left", y=0.982)
    fig.text(0.012, 0.936,
             "Take the tolerance where CALLS have saturated but median SPAN has not yet climbed.  "
             "Calls still rising = tolerance too low.\nSpan climbing while calls are flat = the walk "
             "is leaping genuine boundaries -- a failure that never raises an error.",
             color=MUTED, fontsize=8.6, ha="left", va="top", linespacing=1.45)

    fig.subplots_adjust(top=0.815, left=0.085, right=0.975, bottom=0.135)
    out = a.out or (a.tsv.rsplit(".tsv", 1)[0] + ".png")
    fig.savefig(out, dpi=a.dpi, facecolor="#fcfcfb")
    print("wrote %s  (%d sweep points over %d parameter(s))" % (out, len(rows), len(params)))


if __name__ == "__main__":
    main()
