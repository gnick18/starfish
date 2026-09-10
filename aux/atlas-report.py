#!/usr/bin/env python3
"""Join a region's genes to the Starship reference libraries and render the report.

Called by `starfish atlas`, which does the acquiring (cut the window, pull the proteins, run
hmmsearch and diamond). This script does the interpreting, and the interpretation is where the
whole thing can quietly go wrong, so the rules are stated here rather than inferred:

WHAT A HIT MEANS IS NOT THE SAME FOR EVERY LIBRARY. starfish ships six machinery profiles. Scored
against the controlled specificity test in FAMILY_DB_DESIGN.md (species sign test, 1,169 species),
only two of them discriminate:

    tyr  12.32  p=2.7e-255  anchor        nlr  1.11  p=1.00  not discriminating
    d37   6.85  p=4.4e-46   specific      plp  0.93  p=1.00  not discriminating
                                          fre  0.99  p=1.00  not discriminating
                                          myb  0.92  p=1.00  not discriminating

An `fre` hit is therefore NOT evidence that a gene belongs to a Starship -- fre occurs inside
elements at the genome background rate. A report that painted all six the same colour would send
someone to the bench after a gene chosen for no reason. So the search still runs all six (a labelled
negative control is worth having, and users expect starfish's own markers to appear), and the
category carries the verdict instead of the profile's name.

The same rule applies to the 93-family library: `starship_specific.hmm` passes the test,
`starship_enriched_notsig.hmm` does NOT and its members are candidates. Filtering happens at CLAIM
time, never at build time -- the verdict has been revised once already.

ORIENTATION. The atlas defines relpos 0 as the CAPTAIN end of an element and UP as the captain-side
flank. Neither can be known before the search, so `starfish atlas` writes UP/DOWN in genomic order
and this script re-orients them once the captain is found. When no captain is found nothing is
re-oriented and every output says so, because a relpos measured from an arbitrary end is not a
weaker version of the real thing, it is a different number that looks identical.
"""
import argparse, gzip, html, math, os, re, sys, time

STAMP = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())

# THE VERDICT TABLE, transcribed from FAMILY_DB_DESIGN.md. Values are the controlled test, not the
# uncontrolled zone-fold table that says 48/73; that one is superseded and disagrees.
MARKER = {
    "captain": dict(tag="tyr",     sp_enrich=12.32, sign_p=2.7e-255, verdict="anchor"),
    "duf3723": dict(tag="DUF3723", sp_enrich=6.85,  sign_p=4.4e-46,  verdict="specific"),
    "nlr":     dict(tag="NLR",     sp_enrich=1.11,  sign_p=1.00,     verdict="not_discriminating"),
    "plp":     dict(tag="PLP",     sp_enrich=0.93,  sign_p=1.00,     verdict="not_discriminating"),
    "fre":     dict(tag="FRE",     sp_enrich=0.99,  sign_p=1.00,     verdict="not_discriminating"),
    "myb":     dict(tag="MYB",     sp_enrich=0.92,  sign_p=1.00,     verdict="not_discriminating"),
}

# Okabe-Ito, which is safe for every common form of colour vision deficiency. The order is the
# priority order: the first category a gene qualifies for is the one it is drawn and sorted as.
CATEGORY = [
    ("captain",            "#D55E00", "captain (tyrosine recombinase)"),
    ("starship_specific",  "#009E73", "Starship-specific family (passes the species sign test)"),
    ("atlas_enriched",     "#0072B2", "atlas family, enriched inside elements vs the flank"),
    ("enriched_candidate", "#56B4E9", "enriched candidate family (not significant)"),
    ("atlas_family",       "#CC79A7", "atlas family, no directional evidence"),
    ("not_discriminating", "#E69F00", "marker that occurs at the genome background rate"),
    ("unassigned",         "#BDBDBD", "no hit in any searched library"),
]
CATORDER = {c[0]: i for i, c in enumerate(CATEGORY)}
CATCOLOR = {c[0]: c[1] for c in CATEGORY}
CATDESC = {c[0]: c[2] for c in CATEGORY}

EVIDENCE = {
    "captain": "the anchor marker; 12.3x enriched inside elements. A captain defines an element end.",
    "starship_specific": "passes the controlled species sign test, so a hit is informative about Starship membership.",
    "atlas_enriched": "this family is significantly more frequent inside elements than in matched flanks.",
    "enriched_candidate": "fold-enriched inside elements but the sign test does not reach p<0.05. A CANDIDATE, not a result.",
    "atlas_family": "the family is in the atlas but carries no directional evidence, so membership is uninformative.",
    "not_discriminating": "this marker occurs inside elements at the genome background rate; the hit says nothing about Starship membership.",
    "unassigned": "no hit; this is not evidence of absence when the protein was short, fragmented, or missing.",
}


def die(msg):
    sys.exit("[FATAL] atlas-report: " + msg)


def read_tsv(path, hashed_header=False):
    """Rows as dicts.

    WHICH LINE IS THE HEADER is passed in rather than guessed, because guessing wrong is silent.
    A stamped table opens with a `# STAMP ...` line and then a plain header; a starfish bed puts the
    column names IN a `#` line. Treating the stamp as the header yields a dict whose every key is
    wrong, every lookup returns the default, and the report renders as though the file said nothing.
    That is exactly how the atlas metadata lost its enrichment verdicts the first time.

      hashed_header=True   the FIRST line is the header, with its leading '#' stripped
      hashed_header=False  every leading '#' line is a comment; the first line after them is the header
    """
    if not path or not os.path.exists(path):
        return []
    op = gzip.open if path.endswith(".gz") else open
    rows, hdr = [], None
    with op(path, "rt") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            if hdr is None:
                if hashed_header:
                    hdr = line.lstrip("#").split("\t")
                elif line.startswith("#"):
                    continue
                else:
                    hdr = line.split("\t")
                continue
            if line.startswith("#"):
                continue
            v = line.split("\t")
            v += [""] * (len(hdr) - len(v))
            rows.append(dict(zip(hdr, v)))
    return rows


def parse_domtbl(path):
    """hmmsearch --domtblout. Returns (gene, model) -> best i-Evalue domain plus merged coverage.

    Coverage is merged across domains rather than taken from the best one: a two-domain match over
    80% of a model is a better match than a single domain over 40%, and reporting only the best
    domain's span would call the first one weaker than it is.
    """
    best, spans, qlen = {}, {}, {}
    if not os.path.exists(path):
        return best
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split()
            if len(p) < 22:
                continue
            gene, model = p[0], p[3]
            try:
                ql = int(p[5]); full_e = float(p[6]); full_s = float(p[7])
                i_e = float(p[12]); dom_s = float(p[13])
                hf, ht = int(p[15]), int(p[16])
                af, at = int(p[17]), int(p[18])
            except ValueError:
                continue
            k = (gene, model)
            qlen[k] = ql
            spans.setdefault(k, []).append((hf, ht))
            cur = best.get(k)
            if cur is None or i_e < cur["ievalue"]:
                best[k] = dict(gene=gene, model=model, evalue=full_e, score=full_s,
                               ievalue=i_e, domscore=dom_s, ali_from=af, ali_to=at)
    for k, v in best.items():
        merged, cov = [], 0
        for s, e in sorted(spans[k]):
            if merged and s <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        for s, e in merged:
            cov += e - s + 1
        v["hmm_cov"] = cov / qlen[k] if qlen[k] else 0.0
        v["n_domains"] = len(merged)
    return best


def fmt_e(x):
    if x is None or x == "":
        return ""
    try:
        x = float(x)
    except (TypeError, ValueError):
        return str(x)
    if x == 0:
        return "0"
    if 1e-3 <= abs(x) < 1e4:
        return ("%.4g" % x)
    return ("%.1e" % x)


def num(x, default=None):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


ap = argparse.ArgumentParser()
ap.add_argument("--windowbed", required=True)
ap.add_argument("--regions", required=True)
ap.add_argument("--domtbl", action="append", default=[], help="set=path, repeatable")
ap.add_argument("--atlashits", default="")
ap.add_argument("--atlasmeta", default="")
ap.add_argument("--fammeta", default="")
ap.add_argument("--captaindist", type=int, default=30000)
ap.add_argument("--prefix", required=True)
ap.add_argument("--outdir", required=True)
A = ap.parse_args()

######################################################################
# inputs
######################################################################

regions = {}
for r in read_tsv(A.regions, hashed_header=True):
    r["begin"] = int(r["begin"]); r["end"] = int(r["end"])
    r["windowBegin"] = int(r["windowBegin"]); r["windowEnd"] = int(r["windowEnd"])
    r["clippedUp"] = int(r["clippedUp"]); r["clippedDown"] = int(r["clippedDown"])
    r["contigLength"] = int(r["contigLength"])
    regions[r["region"]] = r
if not regions:
    die("no regions in " + A.regions)

genes = []
for g in read_tsv(A.windowbed, hashed_header=True):
    genes.append(dict(region=g["region"], gene=g["geneID"], contig=g["contigID"],
                      begin=int(g["begin"]), end=int(g["end"]), strand=g["strand"],
                      window_genomic=g["window"]))

# the 93-family verdicts, keyed by model name as it appears in the hmm libraries
famverdict = {}
for row in read_tsv(A.fammeta):
    famverdict[row["family"]] = row

# atlas family metadata, when an atlas database was searched. Every column is optional: the builder
# may ship a narrower table than the research master, and a missing column must degrade the report
# rather than crash it.
atlasmeta = {}
for row in read_tsv(A.atlasmeta):
    key = row.get("family") or row.get("Family")
    if key:
        atlasmeta[key] = row
if A.atlasmeta and not atlasmeta:
    die("--atlasmeta %s parsed to zero usable rows. It must carry a `family` column; without it "
        "every atlas hit would be reported with no verdict attached, which reads exactly like a "
        "family that has none." % A.atlasmeta)

######################################################################
# hits
######################################################################

hits = []          # long form, every hit that passed the search thresholds
byGene = {}        # gene -> list of hits

for spec in A.domtbl:
    if "=" not in spec:
        die("--domtbl expects set=path, got " + spec)
    setname, path = spec.split("=", 1)
    for (gene, model), h in parse_domtbl(path).items():
        if setname == "captain":
            cat, tag, verdict = "captain", "tyr", "anchor"
            enrich, signp = MARKER["captain"]["sp_enrich"], MARKER["captain"]["sign_p"]
        elif setname in MARKER:
            m = MARKER[setname]
            tag, verdict = m["tag"], m["verdict"]
            enrich, signp = m["sp_enrich"], m["sign_p"]
            cat = "starship_specific" if verdict == "specific" else "not_discriminating"
        elif setname.startswith("starship_"):
            # a model from the 93-family library. The library it came from is a hint; the metadata
            # verdict is authoritative, because both libraries were cut from that one table.
            v = famverdict.get(model, {})
            tag = model
            verdict = v.get("tier", "") or ("specific" if setname == "starship_specific" else "enriched_not_significant")
            enrich, signp = num(v.get("sp_enrich")), num(v.get("sign_p"))
            specific = v.get("starship_specific", "")
            if model == "tyr" or model.lower().startswith("tyr"):
                cat = "captain"
            elif specific == "yes" or (specific == "" and setname == "starship_specific"):
                cat = "starship_specific"
            elif specific == "not_estimable":
                # n_species too small for the test to pass on a perfect split. A missing measurement
                # is not a failed one, so it is a candidate rather than a negative.
                cat = "enriched_candidate"
            elif verdict == "enriched_not_significant":
                cat = "enriched_candidate"
            else:
                cat = "not_discriminating"
        else:
            cat, tag, verdict, enrich, signp = "atlas_family", model, "user_profile", None, None
        rec = dict(gene=gene, source=setname, target=model, tag=tag, category=cat, verdict=verdict,
                   evalue=h["evalue"], score=h["score"], ievalue=h["ievalue"], cov=h["hmm_cov"],
                   n_domains=h["n_domains"], pident="", qcov="", sp_enrich=enrich, sign_p=signp)
        hits.append(rec)
        byGene.setdefault(gene, []).append(rec)

unjoined = set()
if A.atlashits and os.path.exists(A.atlashits):
    with open(A.atlashits) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 8:
                continue
            gene, fam = p[0], p[1]
            meta = atlasmeta.get(fam, {})
            if atlasmeta and fam not in atlasmeta:
                unjoined.add(fam)
            direction = meta.get("dir_IN_UP", "")
            p_in_up = num(meta.get("p_IN_UP"))
            if direction == "IN" and p_in_up is not None and p_in_up < 0.05:
                cat = "atlas_enriched"
            else:
                cat = "atlas_family"
            rec = dict(gene=gene, source="atlas", target=fam, tag=fam, category=cat,
                       verdict=direction or "no_direction", evalue=num(p[4]), score=num(p[5]),
                       ievalue=num(p[4]), cov=num(p[7], 0) / 100.0 if p[7] else "",
                       n_domains="", pident=p[2], qcov=p[6], sp_enrich=None, sign_p=p_in_up)
            hits.append(rec)
            byGene.setdefault(gene, []).append(rec)

if unjoined:
    sys.stderr.write("[WARN] atlas-report: %d families were hit but are not in the metadata "
                     "(e.g. %s). The .dmnd and the .meta.tsv are out of step -- rebuild them "
                     "together with aux/build-atlas-db.py.\n"
                     % (len(unjoined), ", ".join(sorted(unjoined)[:3])))

######################################################################
# one call per gene
######################################################################

for g in genes:
    hs = byGene.get(g["gene"], [])
    # sort by what the hit MEANS first and how strong it is second. A 1e-90 hit to a marker that
    # does not discriminate must not outrank a 1e-8 hit to a family that does.
    hs.sort(key=lambda h: (CATORDER.get(h["category"], 99),
                           h["ievalue"] if isinstance(h["ievalue"], float) else 1.0))
    g["hits"] = hs
    g["n_hits"] = len(hs)
    if hs:
        best = hs[0]
        g["category"] = best["category"]
        g["call"] = best["tag"]
        g["call_source"] = best["source"]
        g["call_evalue"] = best["evalue"]
        g["call_score"] = best["score"]
        g["call_cov"] = best["cov"]
        g["call_pident"] = best["pident"]
        g["sp_enrich"] = best["sp_enrich"]
        g["sign_p"] = best["sign_p"]
        meta = atlasmeta.get(best["target"], {}) if best["source"] == "atlas" else {}
        g["family"] = best["target"] if best["source"] == "atlas" else ""
        g["family_identity"] = meta.get("identity_label") or meta.get("identity", "")
        g["family_pfam"] = meta.get("pfam", "")
        g["family_desc"] = meta.get("pfam_desc") or meta.get("foldseek_desc", "")
        g["family_n_elements"] = meta.get("n_elements", "")
        g["family_breadth"] = meta.get("breadth", "")
        g["family_position"] = meta.get("position_class", "")
        g["family_dir"] = meta.get("dir_IN_UP", "")
    else:
        g["category"] = "unassigned"
        for k in ("call", "call_source", "call_evalue", "call_score", "call_cov", "call_pident",
                  "sp_enrich", "sign_p", "family", "family_identity", "family_pfam", "family_desc",
                  "family_n_elements", "family_breadth", "family_position", "family_dir"):
            g[k] = ""
    g["evidence"] = EVIDENCE[g["category"]]
    g["length_bp"] = g["end"] - g["begin"] + 1
    g["mid"] = (g["begin"] + g["end"]) // 2

######################################################################
# orient each region by its captain, then measure everything from there
######################################################################

byRegion = {}
for g in genes:
    byRegion.setdefault(g["region"], []).append(g)
for gs in byRegion.values():
    gs.sort(key=lambda x: x["begin"])

for name, r in regions.items():
    gs = byRegion.get(name, [])
    span = max(1, r["end"] - r["begin"])
    caps_in = [g for g in gs if g["category"] == "captain" and g["window_genomic"] == "IN"]
    caps_out = [g for g in gs if g["category"] == "captain" and g["window_genomic"] != "IN"]

    def strength(g):
        e = g["call_evalue"]
        return e if isinstance(e, float) else 1.0

    caps_in.sort(key=strength)
    caps_out.sort(key=strength)
    best_cap = caps_in[0] if caps_in else (caps_out[0] if caps_out else None)
    r["n_captains_in"] = len(caps_in)
    r["n_captains_flank"] = len(caps_out)
    r["captain"] = best_cap["gene"] if best_cap else ""
    r["captain_evalue"] = fmt_e(best_cap["call_evalue"]) if best_cap else ""

    # WHICH END. The captain sits at one end of an element; the end it is nearest defines relpos 0
    # and names the captain-side flank UP. With no captain there is nothing to orient by, and the
    # genomic order is kept and labelled as such rather than dressed up as an element frame.
    if best_cap is not None:
        d_begin = abs(best_cap["mid"] - r["begin"])
        d_end = abs(r["end"] - best_cap["mid"])
        r["captain_end"] = "begin" if d_begin <= d_end else "end"
        r["captain_dist_bp"] = int(min(d_begin, d_end))
        r["captain_inside"] = best_cap["window_genomic"] == "IN"
        r["oriented"] = "captain"
    else:
        r["captain_end"] = ""
        r["captain_dist_bp"] = ""
        r["captain_inside"] = False
        r["oriented"] = "genomic"

    for g in gs:
        if r["captain_end"] == "end":
            # mirrored: the far end is the low-coordinate end
            g["relpos"] = round((r["end"] - g["mid"]) / span, 4)
            g["window"] = {"UP": "DOWN", "DOWN": "UP", "IN": "IN"}[g["window_genomic"]]
        else:
            g["relpos"] = round((g["mid"] - r["begin"]) / span, 4)
            g["window"] = g["window_genomic"]
        g["dist_captain_bp"] = abs(g["mid"] - best_cap["mid"]) if best_cap else ""

    # target ranking. This exists so the table can be sorted into an order someone can act on,
    # and it deliberately puts the captain first: knocking it out is the test of mobility itself.
    for g in gs:
        inside = g["window"] == "IN"
        if g["category"] == "captain":
            g["target_priority"] = 1
            g["target_note"] = "captain; knock out to test mobilization"
        elif inside and g["category"] == "starship_specific":
            g["target_priority"] = 2
            g["target_note"] = "Starship-specific family inside the element"
        elif inside and g["category"] == "atlas_enriched":
            g["target_priority"] = 3
            g["target_note"] = "atlas family enriched inside elements"
        elif inside and g["category"] == "enriched_candidate":
            g["target_priority"] = 4
            g["target_note"] = "candidate family; enrichment not significant"
        elif inside:
            g["target_priority"] = 5
            g["target_note"] = "inside the element, no Starship-specific evidence"
        else:
            g["target_priority"] = 6
            g["target_note"] = "flanking gene, outside the region as given"

    counts = {}
    for g in gs:
        counts[g["category"]] = counts.get(g["category"], 0) + 1
    r["counts"] = counts
    r["n_in"] = sum(1 for g in gs if g["window"] == "IN")
    r["n_flank"] = len(gs) - r["n_in"]
    r["n_specific_in"] = sum(1 for g in gs if g["window"] == "IN"
                             and g["category"] in ("captain", "starship_specific", "atlas_enriched"))
    r["n_hit_in"] = sum(1 for g in gs if g["window"] == "IN" and g["category"] != "unassigned")

######################################################################
# warnings
######################################################################

for name, r in regions.items():
    w = []
    cd = A.captaindist
    if not r["captain"]:
        w.append(("NO_CAPTAIN", "high",
                  "No captain (tyrosine recombinase) was found anywhere in the region or its "
                  "flanks. Without a captain there is no element end to orient from, so relative "
                  "positions in this report are genomic, not element, coordinates. The span may "
                  "not be a Starship, or its captain may be unannotated in this genome."))
    elif not r["captain_inside"]:
        w.append(("CAPTAIN_IN_FLANK", "high",
                  "The only captain found (%s) lies OUTSIDE the region you gave, %s bp from its "
                  "nearest edge. The region boundary is probably misplaced: a Starship's captain "
                  "sits inside the element at one end. Consider extending the region to include it."
                  % (r["captain"], "{:,}".format(r["captain_dist_bp"]))))
    elif r["captain_dist_bp"] > cd:
        w.append(("CAPTAIN_NOT_TERMINAL", "high",
                  "The captain (%s) is %s bp from the nearest end of the region, further than the "
                  "%s bp you asked about. A captain deep inside a span usually means one of three "
                  "things: the boundary is placed too far out, the span holds more than one "
                  "element, or this is a nested insertion. The report is still valid; its element "
                  "frame is only as good as the boundary."
                  % (r["captain"], "{:,}".format(r["captain_dist_bp"]), "{:,}".format(cd))))
    if r["n_captains_in"] > 1:
        w.append(("MULTIPLE_CAPTAINS", "medium",
                  "%d captains lie inside this region. That is the signature of tandem or nested "
                  "elements, and any single element frame drawn over them is a simplification."
                  % r["n_captains_in"]))
    # A flank that stops one base short of the request is arithmetic, not truncation: the bases
    # before coordinate 1 do not exist, so asking for 50 kb upstream of position 50,000 is always
    # 1 bp short. Warn only when enough is missing to hide something, and keep the exact numbers in
    # the regions table either way.
    requested = max(1, (r["begin"] - r["windowBegin"]) + r["clippedUp"] +
                    (r["windowEnd"] - r["end"]) + r["clippedDown"])
    if (r["clippedUp"] + r["clippedDown"]) / requested >= 0.01:
        w.append(("FLANK_CLIPPED", "medium",
                  "The requested flank ran off the end of contig %s (%s bp missing upstream, %s bp "
                  "downstream). A short flank is not an empty flank; do not read the missing side "
                  "as absence of anything."
                  % (r["contigID"], "{:,}".format(r["clippedUp"]), "{:,}".format(r["clippedDown"]))))
    if r["n_flank"] == 0:
        w.append(("NO_FLANK_GENES", "medium",
                  "No annotated genes fall in either flank, so nothing in this report distinguishes "
                  "element content from local genome content."))
    if r["n_in"] and r["n_specific_in"] == 0:
        w.append(("NO_SPECIFIC_CONTENT", "medium",
                  "Not one gene inside the region hits a library that discriminates Starship "
                  "membership. Every call here is either absent or uninformative, so this span is "
                  "not supported as an element by content alone."))
    if r["n_in"] and r["n_hit_in"] / max(1, r["n_in"]) < 0.10:
        w.append(("SPARSE_ANNOTATION", "low",
                  "Fewer than 10%% of the genes inside the region hit anything at all (%d of %d). "
                  "Check that the protein fasta matches the gff, and consider supplying --atlas for "
                  "the full family set." % (r["n_hit_in"], r["n_in"])))
    r["warnings"] = w

######################################################################
# tables
######################################################################

GENE_COLS = ["region", "geneID", "contigID", "begin", "end", "strand", "length_bp", "window",
             "window_genomic", "relpos", "dist_captain_bp", "category", "call", "call_source",
             "call_evalue", "call_score", "call_cov", "call_pident", "sp_enrich", "sign_p",
             "family", "family_identity", "family_pfam", "family_desc", "family_n_elements",
             "family_breadth", "family_position", "family_dir", "n_hits", "target_priority",
             "target_note", "evidence"]

hdr = ("# STAMP %s | starfish atlas | window UP is the CAPTAIN-SIDE flank and relpos 0 is the "
       "captain end, per region orientation; where a region has no captain both are genomic and "
       "its oriented column says so. A hit's meaning depends on its library: see the category "
       "column, not the call.\n" % STAMP)

with open(os.path.join(A.outdir, A.prefix + ".genes.tsv"), "w") as f:
    f.write(hdr)
    f.write("\t".join(GENE_COLS) + "\n")
    for name in regions:
        for g in sorted(byRegion.get(name, []), key=lambda x: (x["target_priority"], x["begin"])):
            row = dict(g)
            row["geneID"] = g["gene"]
            row["contigID"] = g["contig"]
            row["call_evalue"] = fmt_e(g["call_evalue"])
            row["call_score"] = ("%.1f" % g["call_score"]) if isinstance(g["call_score"], float) else ""
            row["call_cov"] = ("%.3f" % g["call_cov"]) if isinstance(g["call_cov"], float) else ""
            row["sp_enrich"] = ("%.2f" % g["sp_enrich"]) if isinstance(g["sp_enrich"], float) else ""
            row["sign_p"] = fmt_e(g["sign_p"]) if g["sign_p"] not in ("", None) else ""
            f.write("\t".join(str(row.get(c, "")) for c in GENE_COLS) + "\n")

with open(os.path.join(A.outdir, A.prefix + ".hits.tsv"), "w") as f:
    f.write("# STAMP %s | starfish atlas | EVERY hit that passed the search thresholds, not just "
            "the one shown in the report. rank 1 is the call.\n" % STAMP)
    f.write("region\tgeneID\trank\tsource\ttarget\tcategory\tverdict\tevalue\tscore\t"
            "cov\tpident\tqcov\tn_domains\tsp_enrich\tsign_p\n")
    for name in regions:
        for g in byRegion.get(name, []):
            for i, h in enumerate(g["hits"], start=1):
                f.write("\t".join([name, g["gene"], str(i), h["source"], h["target"], h["category"],
                                   str(h["verdict"]), fmt_e(h["evalue"]),
                                   ("%.1f" % h["score"]) if isinstance(h["score"], float) else "",
                                   ("%.3f" % h["cov"]) if isinstance(h["cov"], float) else "",
                                   str(h["pident"]), str(h["qcov"]), str(h["n_domains"]),
                                   ("%.2f" % h["sp_enrich"]) if isinstance(h["sp_enrich"], float) else "",
                                   fmt_e(h["sign_p"]) if h["sign_p"] not in ("", None) else ""]) + "\n")

# geneID -> tag, which is exactly what `starfish locus-viz --tags` consumes, so the same calls can
# colour a gggenomes schematic without anybody re-deriving them.
with open(os.path.join(A.outdir, A.prefix + ".tags.tsv"), "w") as f:
    for name in regions:
        for g in byRegion.get(name, []):
            if g["category"] != "unassigned":
                f.write("%s\t%s\n" % (g["gene"], g["call"]))

with open(os.path.join(A.outdir, A.prefix + ".summary.tsv"), "w") as f:
    f.write("# STAMP %s | starfish atlas | one row per region\n" % STAMP)
    cats = [c[0] for c in CATEGORY]
    f.write("region\tome\tcontigID\tbegin\tend\tlength_bp\twindowBegin\twindowEnd\toriented\t"
            "captain\tcaptain_evalue\tcaptain_dist_bp\tcaptain_end\tn_captains_in\t"
            "n_captains_flank\tn_genes\tn_in\tn_flank\tn_specific_in\t"
            + "\t".join("n_" + c for c in cats) + "\twarnings\n")
    for name, r in regions.items():
        gs = byRegion.get(name, [])
        f.write("\t".join([name, r["ome"], r["contigID"], str(r["begin"]), str(r["end"]),
                           str(r["end"] - r["begin"] + 1), str(r["windowBegin"]), str(r["windowEnd"]),
                           r["oriented"], r["captain"], r["captain_evalue"],
                           str(r["captain_dist_bp"]), r["captain_end"], str(r["n_captains_in"]),
                           str(r["n_captains_flank"]), str(len(gs)), str(r["n_in"]), str(r["n_flank"]),
                           str(r["n_specific_in"])]
                          + [str(r["counts"].get(c, 0)) for c in cats]
                          + [",".join(x[0] for x in r["warnings"])]) + "\n")

######################################################################
# the drawing
######################################################################

SVG_W = 1180
PAD_L, PAD_R = 56, 24
ARROW_H = 15
LANE_GAP = 7
MIN_GENE_PX = 3


def nice_step(span_bp, target_ticks=9):
    raw = span_bp / max(1, target_ticks)
    mag = 10 ** math.floor(math.log10(raw)) if raw > 0 else 1
    for m in (1, 2, 5, 10):
        if raw <= m * mag:
            return int(m * mag)
    return int(10 * mag)


def arrow_path(x0, x1, y, strand, h=ARROW_H):
    """A block arrow that stays readable when the gene is only a few pixels wide."""
    w = max(MIN_GENE_PX, x1 - x0)
    x1 = x0 + w
    head = min(9.0, w * 0.45)
    t, b, m = y - h / 2.0, y + h / 2.0, y
    if strand == "-":
        return "M%.1f,%.1f L%.1f,%.1f L%.1f,%.1f L%.1f,%.1f L%.1f,%.1f Z" % (
            x0, m, x0 + head, t, x1, t, x1, b, x0 + head, b)
    return "M%.1f,%.1f L%.1f,%.1f L%.1f,%.1f L%.1f,%.1f L%.1f,%.1f Z" % (
        x0, t, x1 - head, t, x1, m, x1 - head, b, x0, b)


def build_svg(name, r, gs, standalone=False):
    """One region: flank, element, gene arrows in strand lanes, ruler, captain marker.

    Labels get their OWN strip above the track rather than sitting on the arrows. Two genes 8 kb
    apart on a 250 kb window are 38 px apart and their labels are not, so labels drawn in place
    either overlap (unreadable for both) or have to be dropped (a call the reader never learns
    about). A strip packs them into as many rows as they need and draws a leader down to the gene.
    """
    wb, we = r["windowBegin"], r["windowEnd"]
    span = max(1, we - wb)
    plot_w = SVG_W - PAD_L - PAD_R

    def X(c):
        return PAD_L + (c - wb) / span * plot_w

    lanes = {"+": [], "-": []}
    for g in sorted(gs, key=lambda x: x["begin"]):
        x0, x1 = X(g["begin"]), max(X(g["end"]), X(g["begin"]) + MIN_GENE_PX)
        side = "-" if g["strand"] == "-" else "+"
        row = lanes[side]
        for i, last in enumerate(row):
            if x0 > last + 4:
                row[i] = x1
                g["_lane"] = i
                break
        else:
            row.append(x1)
            g["_lane"] = len(row) - 1
        g["_x0"], g["_x1"], g["_side"] = x0, x1, side

    # label packing, highest-priority category first so a crowded region labels the captain rather
    # than whichever gene happens to come first along the contig
    LABELLED = ("captain", "starship_specific", "atlas_enriched")
    labels, rows = [], []
    for g in sorted(gs, key=lambda x: (CATORDER.get(x["category"], 99), x["begin"])):
        if g["category"] not in LABELLED or not g["call"]:
            continue
        txt = g["call"][:20]
        cx = (g["_x0"] + g["_x1"]) / 2
        half = 3.1 * len(txt) + 5
        a, b = cx - half, cx + half
        for i, occupied in enumerate(rows):
            if not any(a < d and b > c for c, d in occupied):
                occupied.append((a, b))
                labels.append((g, txt, cx, i))
                break
        else:
            rows.append([(a, b)])
            labels.append((g, txt, cx, len(rows) - 1))

    LABEL_H = 13
    n_plus = max(1, len(lanes["+"]))
    n_minus = max(1, len(lanes["-"]))
    band_top = 24
    label_h = len(rows) * LABEL_H
    strip_top = band_top + 20
    lanes_top = strip_top + label_h + 6
    axis_y = lanes_top + n_plus * (ARROW_H + LANE_GAP)
    ruler_y = axis_y + n_minus * (ARROW_H + LANE_GAP) + 20
    total_h = ruler_y + (46 if not standalone else 46)

    s = []
    s.append('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="100%%" '
             'preserveAspectRatio="xMidYMid meet" class="atlas-track" role="img" '
             'aria-label="gene track for %s">' % (SVG_W, total_h, html.escape(name)))
    s.append('<style>'
             '.atlas-track text{font-family:ui-sans-serif,-apple-system,Helvetica,Arial,sans-serif;fill:#1c2321}'
             '.atlas-track .lbl{font-size:10px}'
             '.atlas-track .tick{font-size:10px;fill:#5b6663}'
             '.atlas-track .band{font-size:11px;fill:#3d4744}'
             '.atlas-track .lead{stroke:#aab5b2;stroke-width:.7}'
             '.atlas-track .gene{stroke:#2a3230;stroke-width:.6;cursor:pointer}'
             '.atlas-track .gene:hover{stroke:#000;stroke-width:1.6}'
             '</style>')

    ex0, ex1 = X(r["begin"]), X(r["end"])
    s.append('<rect x="%.1f" y="%d" width="%.1f" height="%.1f" fill="#f2f5f4"/>'
             % (PAD_L, band_top, plot_w, ruler_y - band_top))
    s.append('<rect x="%.1f" y="%d" width="%.1f" height="%.1f" fill="#e4efec" stroke="#8fb5ac" '
             'stroke-width="1"/>' % (ex0, band_top, max(1.0, ex1 - ex0), ruler_y - band_top))
    s.append('<text class="band" x="%.1f" y="%d">region as given, %s bp</text>'
             % (ex0 + 4, band_top + 14, "{:,}".format(r["end"] - r["begin"] + 1)))
    if ex0 - PAD_L > 46:
        s.append('<text class="band" x="%.1f" y="%d">flank</text>' % (PAD_L + 4, band_top + 14))
    if (SVG_W - PAD_R) - ex1 > 46:
        s.append('<text class="band" x="%.1f" y="%d" text-anchor="end">flank</text>'
                 % (SVG_W - PAD_R - 4, band_top + 14))

    if r["captain"]:
        cx = X(r["begin"] if r["captain_end"] == "begin" else r["end"])
        s.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="1.5" '
                 'stroke-dasharray="4 3"/>' % (cx, band_top, cx, ruler_y, CATCOLOR["captain"]))
        anchor = "start" if r["captain_end"] == "begin" else "end"
        dx = 4 if r["captain_end"] == "begin" else -4
        s.append('<text class="band" x="%.1f" y="%d" text-anchor="%s" fill="%s">captain end '
                 '(relpos 0)</text>' % (cx + dx, band_top - 6, anchor, CATCOLOR["captain"]))

    s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#b9c4c1" stroke-width="1"/>'
             % (PAD_L, axis_y, SVG_W - PAD_R, axis_y))

    def gene_y(g):
        if g["_side"] == "+":
            return axis_y - 12 - g.get("_lane", 0) * (ARROW_H + LANE_GAP)
        return axis_y + 12 + g.get("_lane", 0) * (ARROW_H + LANE_GAP)

    for g, txt, cx, row in labels:
        ly = strip_top + (len(rows) - row) * LABEL_H
        s.append('<line class="lead" x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f"/>'
                 % (cx, ly + 2, cx, gene_y(g) - ARROW_H / 2 - 1))
        s.append('<text class="lbl" x="%.1f" y="%.1f" text-anchor="middle" fill="%s">%s</text>'
                 % (cx, ly, CATCOLOR[g["category"]], html.escape(txt)))

    for g in gs:
        y = gene_y(g)
        s.append('<path class="gene" d="%s" fill="%s" data-gene="%s"><title>%s</title></path>'
                 % (arrow_path(g["_x0"], g["_x1"], y, g["strand"]), CATCOLOR[g["category"]],
                    html.escape(g["gene"]), html.escape(
                        "%s\n%s:%s-%s (%s)\n%s\n%s" % (
                            g["gene"], g["contig"], "{:,}".format(g["begin"]),
                            "{:,}".format(g["end"]), g["strand"],
                            (g["call"] + "  " + fmt_e(g["call_evalue"])) if g["call"] else "no hit",
                            CATDESC[g["category"]]))))

    step = nice_step(span)
    s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#8b9794" stroke-width="1"/>'
             % (PAD_L, ruler_y, SVG_W - PAD_R, ruler_y))
    c = (wb // step + 1) * step
    while c <= we:
        x = X(c)
        s.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#8b9794" stroke-width="1"/>'
                 % (x, ruler_y, x, ruler_y + 5))
        s.append('<text class="tick" x="%.1f" y="%.1f" text-anchor="middle">%s kb</text>'
                 % (x, ruler_y + 17, "{:,}".format(int(round(c / 1000.0)))))
        c += step
    s.append('<text class="tick" x="%.1f" y="%.1f" text-anchor="start">%s</text>'
             % (PAD_L, ruler_y + 33, html.escape(r["contigID"])))

    if standalone:
        y = ruler_y + 33
        x = PAD_L + 220
        for cat, col, desc in CATEGORY:
            s.append('<rect x="%.1f" y="%.1f" width="9" height="9" fill="%s"/>' % (x, y - 8, col))
            s.append('<text class="tick" x="%.1f" y="%.1f">%s</text>' % (x + 12, y, html.escape(cat)))
            x += 12 + 7.0 * len(cat) + 18
    s.append('</svg>')
    return "\n".join(s)


######################################################################
# the page
######################################################################

import json

CSS = """
:root{--bg:#ffffff;--ink:#16211f;--muted:#5b6663;--line:#dde5e3;--panel:#f7faf9;--accent:#0072B2}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);
  font:14px/1.55 ui-sans-serif,-apple-system,"Segoe UI",Helvetica,Arial,sans-serif}
.wrap{max-width:1240px;margin:0 auto;padding:28px 22px 64px}
h1{font-size:21px;margin:0 0 2px;letter-spacing:-.01em}
h2{font-size:14px;text-transform:uppercase;letter-spacing:.07em;color:var(--muted);
  margin:30px 0 10px;font-weight:600}
.sub{color:var(--muted);font-size:13px;margin:0 0 18px}
.mono{font-family:ui-monospace,SFMono-Regular,Menlo,monospace}
.stats{display:flex;flex-wrap:wrap;gap:0;border:1px solid var(--line);border-radius:8px;overflow:hidden}
.stat{flex:1 1 132px;padding:11px 14px;border-right:1px solid var(--line);background:var(--panel)}
.stat:last-child{border-right:0}
.stat b{display:block;font-size:19px;font-weight:600;letter-spacing:-.01em}
.stat span{font-size:11px;color:var(--muted);text-transform:uppercase;letter-spacing:.05em}
.warn{border:1px solid var(--line);border-left-width:4px;border-radius:6px;padding:11px 14px;
  margin:0 0 9px;background:var(--panel)}
.warn.high{border-left-color:#D55E00}
.warn.medium{border-left-color:#E69F00}
.warn.low{border-left-color:#8b9794}
.warn b{display:block;font-size:12px;letter-spacing:.05em;text-transform:uppercase;margin-bottom:3px}
.warn.high b{color:#A8480A}
.track{border:1px solid var(--line);border-radius:8px;padding:8px 6px;overflow-x:auto;background:#fff}
.legend{display:flex;flex-wrap:wrap;gap:7px;margin:12px 0 0}
.chip{display:inline-flex;align-items:center;gap:6px;border:1px solid var(--line);background:#fff;
  border-radius:999px;padding:4px 11px;font-size:12px;cursor:pointer;user-select:none}
.chip[aria-pressed="false"]{opacity:.38}
.chip i{width:9px;height:9px;border-radius:2px;display:inline-block}
.chip u{text-decoration:none;color:var(--muted);font-size:11px}
.controls{display:flex;flex-wrap:wrap;gap:8px;align-items:center;margin:0 0 10px}
input[type=search]{border:1px solid var(--line);border-radius:6px;padding:6px 10px;font:inherit;
  font-size:13px;min-width:220px}
table{border-collapse:collapse;width:100%;font-size:13px}
th,td{text-align:left;padding:7px 9px;border-bottom:1px solid var(--line);vertical-align:top}
th{font-size:11px;text-transform:uppercase;letter-spacing:.05em;color:var(--muted);cursor:pointer;
  white-space:nowrap;position:sticky;top:0;background:#fff;z-index:2}
th:hover{color:var(--ink)}
tbody tr{cursor:pointer}
tbody tr:hover{background:var(--panel)}
tr.on{background:#fff8ec}
td.num{text-align:right;font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:12px}
.tag{display:inline-flex;align-items:center;gap:5px;white-space:nowrap}
.tag i{width:8px;height:8px;border-radius:2px;display:inline-block;flex:0 0 auto}
.sub2{color:var(--muted);font-size:11px}
.hits{background:var(--panel)}
.hits td{padding:0 9px 10px 30px}
.hits table{font-size:12px;width:auto;min-width:60%}
.hits th,.hits td{border-bottom:1px solid #e8eeec;padding:4px 10px 4px 0}
.note{color:var(--muted);font-size:12px;margin:8px 0 0}
footer{margin-top:38px;padding-top:16px;border-top:1px solid var(--line);color:var(--muted);
  font-size:12px}
footer code{font-size:11px}
"""

JS = """
const D = JSON.parse(document.getElementById('atlas-data').textContent);
const off = new Set();
let sortKey = 'target_priority', sortDir = 1, q = '';
const tbody = document.getElementById('rows');

function esc(s){return String(s==null?'':s).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]))}
function visible(g){
  if (off.has(g.category)) return false;
  if (!q) return true;
  return (g.gene+' '+(g.call||'')+' '+(g.family_desc||'')+' '+(g.family_identity||'')+' '+g.category)
         .toLowerCase().includes(q);
}
function cmp(a,b){
  let x=a[sortKey], y=b[sortKey];
  if (x===''||x==null) x = sortDir>0 ? Infinity : -Infinity;
  if (y===''||y==null) y = sortDir>0 ? Infinity : -Infinity;
  if (typeof x==='string'||typeof y==='string'){ x=String(x).toLowerCase(); y=String(y).toLowerCase(); }
  return (x<y?-1:x>y?1:0)*sortDir;
}
function hitTable(g){
  if (!g.hits.length) return '<i class="sub2">no hit in any searched library</i>';
  let h = '<table><tr><th>library</th><th>model</th><th>meaning</th><th>E-value</th><th>score</th>'
        + '<th>cov</th><th>% id</th></tr>';
  for (const t of g.hits)
    h += '<tr><td>'+esc(t.source)+'</td><td class="mono">'+esc(t.target)+'</td><td>'+esc(t.category)
       + '</td><td class="num">'+esc(t.evalue)+'</td><td class="num">'+esc(t.score)
       + '</td><td class="num">'+esc(t.cov)+'</td><td class="num">'+esc(t.pident)+'</td></tr>';
  return h+'</table><p class="sub2">'+esc(g.evidence)+'</p>';
}
function draw(){
  const rows = D.genes.filter(visible).sort(cmp);
  tbody.innerHTML = rows.map(g =>
    '<tr data-gene="'+esc(g.gene)+'">'
    + '<td class="mono">'+esc(g.gene)+'</td>'
    + '<td>'+esc(g.window)+'<div class="sub2">'+(g.relpos===''?'':'relpos '+g.relpos)+'</div></td>'
    + '<td class="num">'+g.begin.toLocaleString()+'&ndash;'+g.end.toLocaleString()
      + '<div class="sub2">'+esc(g.strand)+' &middot; '+g.length_bp.toLocaleString()+' bp</div></td>'
    + '<td><span class="tag"><i style="background:'+D.colors[g.category]+'"></i>'
      + esc(g.call||'no hit')+'</span><div class="sub2">'+esc(g.category)+'</div></td>'
    + '<td class="num">'+esc(g.call_evalue)+'<div class="sub2">'
      + (g.call_cov===''?'':'cov '+g.call_cov)+'</div></td>'
    + '<td>'+esc(g.family_identity||g.family_desc||'')
      + (g.family_n_elements?'<div class="sub2">in '+esc(g.family_n_elements)+' elements</div>':'')+'</td>'
    + '<td class="num">'+g.target_priority+'<div class="sub2">'+esc(g.target_note)+'</div></td></tr>'
  ).join('');
  document.getElementById('shown').textContent = rows.length + ' of ' + D.genes.length + ' genes';
  paint();
}
function paint(){
  document.querySelectorAll('.atlas-track .gene').forEach(p=>{
    const g = D.byGene[p.dataset.gene];
    p.style.opacity = (g && off.has(g.category)) ? 0.13 : 1;
  });
}
function select(id){
  document.querySelectorAll('tr.on').forEach(t=>t.classList.remove('on'));
  document.querySelectorAll('tr.hits').forEach(t=>t.remove());
  const tr = tbody.querySelector('tr[data-gene="'+CSS.escape(id)+'"]');
  if (!tr) return;
  tr.classList.add('on');
  const x = document.createElement('tr');
  x.className = 'hits';
  x.innerHTML = '<td colspan="7">'+hitTable(D.byGene[id])+'</td>';
  tr.after(x);
  tr.scrollIntoView({block:'center', behavior:'smooth'});
}
tbody.addEventListener('click', e=>{
  const tr = e.target.closest('tr[data-gene]');
  if (tr) select(tr.dataset.gene);
});
document.querySelectorAll('.atlas-track .gene').forEach(p=>{
  p.addEventListener('click', ()=>select(p.dataset.gene));
});
document.querySelectorAll('.chip').forEach(c=>{
  c.addEventListener('click', ()=>{
    const k = c.dataset.cat;
    if (off.has(k)) { off.delete(k); c.setAttribute('aria-pressed','true'); }
    else { off.add(k); c.setAttribute('aria-pressed','false'); }
    draw();
  });
});
document.querySelectorAll('th[data-key]').forEach(th=>{
  th.addEventListener('click', ()=>{
    const k = th.dataset.key;
    sortDir = (k===sortKey) ? -sortDir : 1;
    sortKey = k;
    draw();
  });
});
document.getElementById('q').addEventListener('input', e=>{ q = e.target.value.toLowerCase(); draw(); });
draw();
"""


def page(name, r, gs, libraries):
    counts = r["counts"]
    o = []
    o.append("<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\">")
    o.append("<meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">")
    o.append("<title>%s &middot; starfish atlas</title>" % html.escape(name))
    o.append("<style>%s</style></head><body><div class=\"wrap\">" % CSS)
    o.append("<h1>%s</h1>" % html.escape(name))
    o.append("<p class=\"sub\"><span class=\"mono\">%s:%s-%s</span> in <b>%s</b>, drawn with "
             "%s bp of flank upstream and %s bp downstream. %s</p>"
             % (html.escape(r["contigID"]), "{:,}".format(r["begin"]), "{:,}".format(r["end"]),
                html.escape(r["ome"]),
                "{:,}".format(r["begin"] - r["windowBegin"]),
                "{:,}".format(r["windowEnd"] - r["end"]),
                ("Oriented by its captain, so relpos 0 is the captain end and UP is the "
                 "captain-side flank."
                 if r["oriented"] == "captain" else
                 "<b>No captain was found</b>, so UP, DOWN and relpos below are genomic, "
                 "not element, coordinates.")))

    o.append("<div class=\"stats\">")
    for label, val in (("genes in window", len(gs)),
                       ("inside region", r["n_in"]),
                       ("in flanks", r["n_flank"]),
                       ("Starship-specific inside", r["n_specific_in"]),
                       ("captains inside", r["n_captains_in"]),
                       ("region length", "{:,} bp".format(r["end"] - r["begin"] + 1))):
        o.append("<div class=\"stat\"><b>%s</b><span>%s</span></div>"
                 % (val if isinstance(val, str) else "{:,}".format(val), html.escape(label)))
    o.append("</div>")

    if r["warnings"]:
        o.append("<h2>What to check before trusting this</h2>")
        for code, sev, text in r["warnings"]:
            o.append("<div class=\"warn %s\"><b>%s</b>%s</div>"
                     % (sev, html.escape(code.replace("_", " ").lower()), html.escape(text)))

    o.append("<h2>The region and its flanks</h2>")
    o.append("<div class=\"track\">%s</div>" % build_svg(name, r, gs))
    o.append("<div class=\"legend\">")
    for cat, col, desc in CATEGORY:
        o.append("<button class=\"chip\" data-cat=\"%s\" aria-pressed=\"true\" title=\"%s\">"
                 "<i style=\"background:%s\"></i>%s <u>%d</u></button>"
                 % (cat, html.escape(desc), col, cat.replace("_", " "), counts.get(cat, 0)))
    o.append("</div>")
    o.append("<p class=\"note\">Click a gene to open its full hit list in the table. Click a "
             "category to hide it. Arrows above the line are on the plus strand, below on the minus."
             "</p>")

    o.append("<h2>Genes</h2>")
    o.append("<div class=\"controls\"><input type=\"search\" id=\"q\" placeholder=\"filter by gene, "
             "call, or description\"><span class=\"sub2\" id=\"shown\"></span></div>")
    o.append("<table><thead><tr>"
             "<th data-key=\"gene\">gene</th>"
             "<th data-key=\"relpos\">window</th>"
             "<th data-key=\"begin\">position</th>"
             "<th data-key=\"category\">call</th>"
             "<th data-key=\"call_evalue_n\">evidence</th>"
             "<th data-key=\"family_identity\">family</th>"
             "<th data-key=\"target_priority\">KO rank</th>"
             "</tr></thead><tbody id=\"rows\"></tbody></table>")

    data = {"colors": CATCOLOR, "genes": [], "byGene": {}}
    for g in sorted(gs, key=lambda x: (x["target_priority"], x["begin"])):
        row = {
            "gene": g["gene"], "begin": g["begin"], "end": g["end"], "strand": g["strand"],
            "length_bp": g["length_bp"], "window": g["window"], "relpos": g["relpos"],
            "category": g["category"], "call": g["call"],
            "call_evalue": fmt_e(g["call_evalue"]),
            "call_evalue_n": g["call_evalue"] if isinstance(g["call_evalue"], float) else "",
            "call_cov": ("%.2f" % g["call_cov"]) if isinstance(g["call_cov"], float) else "",
            "family_identity": g["family_identity"], "family_desc": g["family_desc"],
            "family_n_elements": g["family_n_elements"],
            "target_priority": g["target_priority"], "target_note": g["target_note"],
            "evidence": g["evidence"],
            "hits": [{"source": h["source"], "target": h["target"], "category": h["category"],
                      "evalue": fmt_e(h["evalue"]),
                      "score": ("%.1f" % h["score"]) if isinstance(h["score"], float) else "",
                      "cov": ("%.2f" % h["cov"]) if isinstance(h["cov"], float) else "",
                      "pident": h["pident"]} for h in g["hits"]],
        }
        data["genes"].append(row)
        data["byGene"][g["gene"]] = row
    blob = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    o.append("<script type=\"application/json\" id=\"atlas-data\">%s</script>" % blob)

    o.append("<footer><p>Built by <code>starfish atlas</code> on %s. Libraries searched: %s.</p>"
             "<p>A hit's meaning depends on which library produced it. <b>captain</b> and "
             "<b>Starship-specific</b> calls pass a controlled species sign test over 1,169 species; "
             "<b>enriched candidate</b> calls are fold-enriched but not significant; "
             "<b>not discriminating</b> covers <code>fre</code>, <code>nlr</code>, <code>plp</code> "
             "and <code>myb</code>, which occur inside elements at the genome background rate, so "
             "such a hit is not evidence of Starship membership. Every hit, including the ones not "
             "shown as the call, is in the accompanying <code>hits.tsv</code>.</p></footer>")
    o.append("<script>%s</script></div></body></html>" % JS)
    return "\n".join(o)


libs = sorted({h["source"] for h in hits}) or ["none"]
for name, r in regions.items():
    gs = byRegion.get(name, [])
    with open(os.path.join(A.outdir, "%s.%s.html" % (A.prefix, name)), "w") as f:
        f.write(page(name, r, gs, libs))
    with open(os.path.join(A.outdir, "%s.%s.svg" % (A.prefix, name)), "w") as f:
        f.write(build_svg(name, r, gs, standalone=True))

######################################################################
# what the terminal says
######################################################################

lines = []
for name, r in regions.items():
    gs = byRegion.get(name, [])
    lines.append("=" * 78)
    lines.append("%s   %s:%s-%s   %s" % (name, r["contigID"], "{:,}".format(r["begin"]),
                                         "{:,}".format(r["end"]), r["ome"]))
    lines.append("=" * 78)
    lines.append("  %-28s %s bp" % ("region length", "{:,}".format(r["end"] - r["begin"] + 1)))
    lines.append("  %-28s %d in window, %d inside, %d in flanks" % ("genes", len(gs), r["n_in"], r["n_flank"]))
    if r["captain"]:
        where = "inside" if r["captain_inside"] else "in the flank"
        lines.append("  %-28s %s (%s), %s bp from the %s end, %s"
                     % ("captain", r["captain"], r["captain_evalue"],
                        "{:,}".format(r["captain_dist_bp"]), r["captain_end"], where))
    else:
        lines.append("  %-28s none found" % "captain")
    lines.append("  %-28s %d" % ("Starship-specific inside", r["n_specific_in"]))
    for cat, col, desc in CATEGORY:
        n = r["counts"].get(cat, 0)
        if n:
            lines.append("  %-28s %d" % ("  " + cat, n))
    if r["warnings"]:
        lines.append("")
        for code, sev, text in r["warnings"]:
            lines.append("  [%s] %s" % (sev.upper(), code))
            for chunk in re.findall(r".{1,70}(?:\s|$)", text):
                lines.append("      " + chunk.strip())
    lines.append("")

summary = "\n".join(lines)
with open(os.path.join(A.outdir, A.prefix + ".summary.txt"), "w") as f:
    f.write("# starfish atlas | STAMP %s\n\n" % STAMP)
    f.write(summary + "\n")
print(summary)
print("wrote %s.genes.tsv, %s.hits.tsv, %s.summary.tsv, %s.tags.tsv and one html + svg per region "
      "to %s" % (A.prefix, A.prefix, A.prefix, A.prefix, A.outdir))
