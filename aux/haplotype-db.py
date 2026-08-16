#!/usr/bin/env python3
"""The haplotype database: every assignment is a ROW, never a schema assumption.

  haplotype-db.py build  --db hap.sqlite --nodes nodes.txt --elements machinery_elements.tsv \
                         --ome2species ome2species.tsv --assignment k510_j005_i15 \
                         --k 510 --threshold 0.05 --inflation 1.5 --measure jaccard \
                         [--coherence coh_k510.tsv] [--attachment att_k510.tsv] [--source shipped]
  haplotype-db.py report --db hap.sqlite [--assignment ID]
  haplotype-db.py hap    --db hap.sqlite --assignment ID --haplotype hap00094

WHY THE SCHEMA LOOKS LIKE THIS, and it is the whole point of the file.

"Haplotype" is not a fact about an element; it is the output of a clustering with parameters, and
in this project those parameters are UNSETTLED and actively moving:

  * the incumbent assignment is k=510 / edge 0.05 / MCL 1.5, and nothing on disk recorded that for
    months -- a whole evening's analysis was labelled k=31 while running on the k=510 file;
  * the chaining that makes some bins incoherent lives in the EDGE GRAPH, not in MCL (single-linkage
    components 5,610 vs MCL 5,776, a 2.9% difference), so the live levers are the threshold, the
    inflation, and whether similarity is Jaccard or CONTAINMENT -- not k alone;
  * Jaccard divides by the union, so it is confounded by size, and the "size" in question is
    min/max over DETECTED MACHINERY GENES -- an annotation artifact that reads as sequence
    dissimilarity.

So a database with one `haplotype` column would bake in a choice that is going to change, and every
downstream count would silently mean something different after the change with no way to tell.
Instead: `assignment` is a first-class table, `membership` is keyed by (assignment_id, element_id),
and NO QUERY CAN NAME A HAPLOTYPE WITHOUT NAMING THE ASSIGNMENT THAT PRODUCED IT. Several
assignments coexist in one file and can be compared. `similarity_measure` is recorded because a
containment run is not a stricter Jaccard run -- it is a different measure, and mixing them in one
column would be undetectable afterwards.

THE ONE GUARD THIS FILE ENFORCES AT QUERY TIME: **a haplotype's taxonomic span is meaningless if
the haplotype is not one object.** "Seen in 7 species" is the most quotable thing this database can
produce and also the easiest to get wrong -- at k=510 the widest span is exactly 7 species, and at
least one wide bin (hap00094) contains element pairs sharing NO detectable similarity. Every span
this file reports therefore carries the coherence of the bin it came from, and `report` refuses to
print a mover table without it. That is not a caption convention; it is in the query path.

WHAT IS DELIBERATELY NOT HERE: any inclusion rule for a "known movers" dictionary. That rule depends
on the definition being settled, and it is not. The schema supports it (evidence is per ELEMENT, so
it survives a re-clustering) and the rule can be added as a view once there is a defensible k /
threshold / measure. Building it now would bake today's parameters into a shipped artifact.

CONTRIBUTION MODEL: `source` and `private` exist so a user's own genomes can live in the same file
as the shipped set and be excluded from anything leaving the machine. **This file never transmits
anything.** Sharing is an explicit, separate, user-initiated action; a database that could upload
on its own would make every local run a disclosure decision the user did not knowingly take.
"""
import argparse
import hashlib
import json
import os
import sqlite3
import sys
from collections import defaultdict

SCHEMA = """
-- THE ELEMENT SET IS VERSIONED TOO, and this is not symmetry for its own sake.
--
-- The first version of this schema versioned the ASSIGNMENT and treated elements as stable. They
-- are not. The incumbent set (Jul 23, 14,079 elements) has NO BOUNDARY EVIDENCE: each span is
-- min/max over *detected machinery genes*, so it moves with annotation depth. The relocate re-run
-- produces real boundaries, which means THE SAME LOCUS WILL HAVE A DIFFERENT SPAN in the new set.
--
-- With one `element` table the re-run either overwrites spans -- destroying any comparison against
-- work done on the old set -- or collides on the primary key. Both are worse than a column. So an
-- element is identified by (element_set_id, element_id), and an assignment names the set it
-- clustered. "Is this haplotype an artifact of unresolved boundaries?" then becomes a query rather
-- than an argument.
--
-- `boundary_resolved` is the load-bearing flag: it is what separates a measured extent from an
-- annotation-depth proxy, and the size confounder that made within-haplotype Jaccard unreadable is
-- exactly the difference between the two.
CREATE TABLE IF NOT EXISTS element_set (
  element_set_id    TEXT PRIMARY KEY,
  boundary_method   TEXT NOT NULL,          -- 'machinery_extent' | 'relocate_boundary' | 'insert_emptysite'
  boundary_resolved INTEGER NOT NULL,       -- 0 = span is an annotation-depth proxy, NOT a boundary
  source_file       TEXT,
  source_sha256_12  TEXT,
  n_elements        INTEGER,
  snapshot_date     TEXT,
  notes             TEXT
);
CREATE TABLE IF NOT EXISTS assignment (
  assignment_id     TEXT PRIMARY KEY,
  element_set_id    TEXT NOT NULL REFERENCES element_set(element_set_id),
  method            TEXT NOT NULL,          -- e.g. 'sourmash+mcl'
  k                 INTEGER,
  edge_threshold    REAL,
  inflation         REAL,
  -- 'jaccard' | 'containment_max' | 'containment_min'. THREE measures, not two, and the two
  -- containments answer DIFFERENT QUESTIONS -- so they must never share a name:
  --   containment_max = shared / smaller sketch. "Is this the SAME ELEMENT?" An over-walked
  --     element that CONTAINS a correct one scores ~1.0, so the over-walk stops mattering from
  --     the smaller element's side. THIS is the one for haplotype membership.
  --   containment_min = shared / larger sketch. "Is this the SAME BOUNDARY?" The same pair scores
  --     ~0.12. THIS is the one for boundary-quality QC.
  -- Recording only "containment" would make a membership run and a QC run indistinguishable after
  -- the fact, which is the same class of error as pooling jaccard with either.
  similarity_measure TEXT NOT NULL,
  source_file       TEXT,
  source_sha256_12  TEXT,
  n_elements        INTEGER,
  n_haplotypes      INTEGER,
  source            TEXT DEFAULT 'shipped', -- 'shipped' | 'local'
  notes             TEXT
);
CREATE TABLE IF NOT EXISTS ome (
  ome     TEXT PRIMARY KEY,
  species TEXT,
  genus   TEXT,
  private INTEGER DEFAULT 0                 -- 1 = never include in anything leaving this machine
);
CREATE TABLE IF NOT EXISTS element (
  element_set_id  TEXT NOT NULL REFERENCES element_set(element_set_id),
  element_id      TEXT NOT NULL,
  ome             TEXT NOT NULL REFERENCES ome(ome),
  contig          TEXT,
  start           INTEGER,
  end             INTEGER,
  -- The span, whose MEANING depends on the set: a measured boundary where boundary_resolved=1,
  -- and min/max over detected machinery genes where it is 0. In the latter case two true copies
  -- annotated to different depth differ here with no difference in sequence, so it must never be
  -- read as element size. Deliberately NOT called machinery_extent_bp any more -- that name was
  -- right for one element set and would be a lie for the next.
  span_bp         INTEGER,
  -- Per-element trust in the span, WITHIN a resolved set. boundary_resolved is a property of the
  -- SET; this is the property of the row. 841 of 5,438 boundary-evidenced elements are
  -- host_extended_likely/risk -- the walk may have run past the element into host sequence -- and
  -- presenting those beside 'measured' as one class would launder 15.5% of the set.
  span_confidence TEXT,
  PRIMARY KEY (element_set_id, element_id)
);
CREATE TABLE IF NOT EXISTS membership (
  assignment_id TEXT NOT NULL REFERENCES assignment(assignment_id),
  element_id    TEXT NOT NULL REFERENCES element(element_id),
  haplotype_id  TEXT NOT NULL,
  PRIMARY KEY (assignment_id, element_id)
);
CREATE TABLE IF NOT EXISTS haplotype (
  assignment_id   TEXT NOT NULL REFERENCES assignment(assignment_id),
  haplotype_id    TEXT NOT NULL,
  n_elements      INTEGER, n_omes INTEGER, n_species INTEGER, n_genera INTEGER,
  n_pairs         INTEGER,
  min_jaccard     REAL, median_jaccard REAL, max_jaccard REAL,
  frac_pairs_zero REAL,
  -- 'resolvable' | 'incoherent' | 'no_internal_structure' | 'singleton_no_pairs' | 'unmeasured'
  -- 'unmeasured' is NOT 'coherent': a bin with no coherence input has not passed anything.
  -- 'singleton_no_pairs' is NOT 'unmeasured': one element has no pairs, so coherence is
  -- inapplicable rather than missing. Merging the two hides a real gap behind "mostly singletons".
  coherence       TEXT DEFAULT 'unmeasured',
  PRIMARY KEY (assignment_id, haplotype_id)
);
CREATE TABLE IF NOT EXISTS element_attachment (
  assignment_id     TEXT NOT NULL REFERENCES assignment(assignment_id),
  element_id        TEXT NOT NULL REFERENCES element(element_id),
  median_j_to_rest  REAL,
  n_zero_pairs      INTEGER,
  n_pairs           INTEGER,
  PRIMARY KEY (assignment_id, element_id)
);
-- Evidence is never per haplotype: it is an observation about a LOCUS and must survive a
-- re-clustering. Hanging it off a haplotype would destroy it every time the definition moves.
--
-- WHICH KEY IT IS JOINED ON DETERMINES WHAT IT SURVIVES, so the key type is a COLUMN rather than a
-- convention. Three regimes, and they are not interchangeable:
--
--   key_type='captain'  captainID is an hmmsearch GENE CALL. Re-boundarying does not re-call genes,
--                       so captain-keyed evidence carries across element sets BY ID.
--   key_type='element'  element_id encodes ome_contig_START, which new boundaries move. Carrying it
--                       across element sets is a COORDINATE-OVERLAP JOIN, never an id join -- an id
--                       join looks like it worked while silently dropping every element whose
--                       boundary was corrected, i.e. exactly the population the re-run exists to
--                       fix. A silent zero shaped like a successful migration.
--   NEITHER survives a RE-ANNOTATION. captainID is coordinate-derived too (it encodes the captain
--                       gene's own start), so if a future run re-calls genes, BOTH keys move and
--                       everything becomes an overlap join. "Captains are safe" is true only
--                       against boundary changes; it is not a general property.
CREATE TABLE IF NOT EXISTS evidence (
  element_set_id TEXT NOT NULL REFERENCES element_set(element_set_id),
  key_type       TEXT NOT NULL,   -- 'captain' | 'element'  -- decides portability, see above
  key_value      TEXT NOT NULL,   -- captainID or element_id
  element_id     TEXT,            -- resolved member of THIS element set, may be NULL
  kind           TEXT NOT NULL,   -- 'insert' | 'relocate'
  -- DERIVED VERDICTS. Pure functions of the raw set below, and therefore RE-SCORABLE -- but only
  -- because `raw_json` is here. An earlier version stored these two and discarded everything else,
  -- which is the failure the engine lane named: a rule change (a gate threshold, a tier boundary)
  -- could not be applied to shipped rows, and the database would have needed a re-ingest rather
  -- than a re-score. Storing a verdict without its inputs makes the verdict permanent.
  call           TEXT,
  tier           TEXT,
  detail         TEXT,
  -- EVERY source column, verbatim, as JSON. Not a curated subset: the point is that the next rule
  -- may read a column nobody currently thinks is interesting, and a subset chosen today encodes
  -- today's rules. Costs ~200 B/row against a database already shipping at 8.7 MB.
  raw_json       TEXT
);
CREATE INDEX IF NOT EXISTS ix_mem_hap ON membership(assignment_id, haplotype_id);
CREATE INDEX IF NOT EXISTS ix_ev_elem ON evidence(element_set_id, element_id);
CREATE INDEX IF NOT EXISTS ix_ev_key  ON evidence(key_type, key_value);
CREATE INDEX IF NOT EXISTS ix_elem_loc ON element(ome, contig, start);
-- THE SHIPPED LOOKUP: a user's captain -> a known haplotype.
--
-- The two facts live in different element sets: captains are keyed to the boundary-evidenced set,
-- haplotypes to the machinery set. There is NO id joining them -- element_id encodes
-- ome_contig_START and the two sets place the same locus differently, which is the entire reason
-- element_set exists. So the link is materialised by COORDINATE OVERLAP and the method is recorded
-- ON EACH ROW, because a lookup that cannot say how it was made will be trusted as if it were an
-- identity.
--
-- overlap_bp / frac_of_captain_locus let a consumer set its own bar. A 200 bp overlap between a
-- 40 kb element and a 344 kb over-walk is not the same evidence as a 39 kb one, and collapsing
-- them into "matched" is how a weak link becomes a claim.
CREATE TABLE IF NOT EXISTS captain_haplotype (
  captain_id        TEXT NOT NULL,
  captain_set_id    TEXT NOT NULL REFERENCES element_set(element_set_id),
  captain_element   TEXT NOT NULL,
  assignment_id     TEXT NOT NULL REFERENCES assignment(assignment_id),
  haplotype_id      TEXT NOT NULL,
  hap_element       TEXT NOT NULL,
  join_method       TEXT NOT NULL,   -- 'coordinate_overlap' -- never 'id'
  overlap_bp        INTEGER,
  frac_of_captain_locus REAL,
  PRIMARY KEY (captain_id, assignment_id, haplotype_id)
);
CREATE INDEX IF NOT EXISTS ix_caphap ON captain_haplotype(captain_id);
"""


def sha12(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:12]


def read_tsv(path, ncol=None):
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if ncol and len(f) < ncol:
                continue
            out.append(f)
    return out


def cmd_build(a):
    con = sqlite3.connect(a.db)
    con.executescript(SCHEMA)

    # --- omes and taxonomy. Genus from the species binomial, NOT from the ome prefix: ome stems
    # are 6-char abbreviations and collide across genera.
    o2s = {}
    for f in read_tsv(a.ome2species, 2):
        sp = f[1].strip()
        o2s[f[0]] = (sp, sp.split("_")[0] if sp else None)

    # --- elements
    elems = {}
    for f in read_tsv(a.elements, 5):
        ome, contig, start, end, eid = f[0], f[1], f[2], f[3], f[4]
        try:
            span = int(end) - int(start)
        except ValueError:
            span = None
        elems[eid] = (ome, contig, start, end, span)

    # --- membership
    memb = {}
    for f in read_tsv(a.nodes, 2):
        if f[0] == "id":
            continue
        memb[f[0]] = f[1]

    unknown = [e for e in memb if e not in elems]
    if unknown:
        sys.exit("FATAL: %d element(s) in %s are absent from %s (first: %s).\nA membership row "
                 "with no element would become a haplotype member with no coordinates, ome or "
                 "species -- and would silently shrink every span this database reports."
                 % (len(unknown), a.nodes, a.elements, unknown[0]))

    omes_used = {elems[e][0] for e in memb}
    missing_tax = sorted(omes_used - set(o2s))
    con.executemany("INSERT OR IGNORE INTO ome(ome,species,genus) VALUES (?,?,?)",
                    [(o, o2s.get(o, (None, None))[0], o2s.get(o, (None, None))[1])
                     for o in sorted(omes_used)])
    con.execute("INSERT OR REPLACE INTO element_set VALUES (?,?,?,?,?,?,?,?)",
                (a.element_set, a.boundary_method, 1 if a.boundary_resolved else 0,
                 os.path.basename(a.elements), sha12(a.elements), len(elems),
                 a.snapshot_date, a.set_notes))
    con.executemany("INSERT OR REPLACE INTO element VALUES (?,?,?,?,?,?,?,?)",
                    [(a.element_set, e) + elems[e] + (None,) for e in sorted(memb)])

    con.execute("INSERT OR REPLACE INTO assignment VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (a.assignment, a.element_set, a.method, a.k, a.threshold, a.inflation, a.measure,
                 os.path.basename(a.nodes), sha12(a.nodes), len(memb),
                 len(set(memb.values())), a.source, a.notes))
    con.execute("DELETE FROM membership WHERE assignment_id=?", (a.assignment,))
    con.executemany("INSERT INTO membership VALUES (?,?,?)",
                    [(a.assignment, e, h) for e, h in sorted(memb.items())])

    # --- per-haplotype rollup
    members = defaultdict(list)
    for e, h in memb.items():
        members[h].append(e)
    coh = {}
    if a.coherence:
        for f in read_tsv(a.coherence, 7):
            if f[0] in ("haplotype", "#haplotype"):
                continue
            coh[f[0]] = f
    rows = []
    for h, es in members.items():
        omes = {elems[e][0] for e in es}
        sps = {o2s.get(o, (None, None))[0] for o in omes} - {None}
        gns = {o2s.get(o, (None, None))[1] for o in omes} - {None}
        c = coh.get(h)
        if c:
            npair, mn, md, mx, fz = int(c[2]), float(c[3]), float(c[4]), float(c[5]), float(c[6])
            status = ("no_internal_structure" if mx - mn <= 1e-3 else
                      "incoherent" if fz > 0 else "resolvable")
        else:
            npair = mn = md = mx = fz = None
            # A SINGLETON HAS NO PAIRS, so it is not-applicable rather than not-yet-measured.
            # Folding the two together made 49.8% of this corpus read as a measurement gap when
            # half of it is a structural impossibility -- and it would equally hide a real gap
            # behind "well, most of those are singletons".
            status = "singleton_no_pairs" if len(es) < 2 else "unmeasured"
        rows.append((a.assignment, h, len(es), len(omes), len(sps), len(gns),
                     npair, mn, md, mx, fz, status))
    con.execute("DELETE FROM haplotype WHERE assignment_id=?", (a.assignment,))
    con.executemany("INSERT INTO haplotype VALUES (?,?,?,?,?,?,?,?,?,?,?,?)", rows)

    if a.attachment:
        att = []
        for f in read_tsv(a.attachment, 4):
            if f[0] in ("element_id", "#element_id"):
                continue
            att.append((a.assignment, f[0], float(f[1]), int(f[2]),
                        int(f[3]) if len(f) > 3 else None))
        con.execute("DELETE FROM element_attachment WHERE assignment_id=?", (a.assignment,))
        con.executemany("INSERT INTO element_attachment VALUES (?,?,?,?,?)", att)

    con.commit()
    n_unmeas = sum(1 for r in rows if r[11] == "unmeasured")
    n_single = sum(1 for r in rows if r[11] == "singleton_no_pairs")
    sys.stderr.write(
        "[hapdb] assignment %s: %s elements, %s haplotypes, %s omes, measure=%s\n"
        % (a.assignment, format(len(memb), ","), format(len(members), ","),
           format(len(omes_used), ","), a.measure))
    if missing_tax:
        sys.stderr.write("[hapdb] WARNING: %d ome(s) have NO species mapping and will report "
                         "n_species below their true value (first: %s)\n"
                         % (len(missing_tax), missing_tax[0]))
    if n_unmeas:
        sys.stderr.write("[hapdb] %d of %d haplotypes have coherence='unmeasured' -- pass "
                         "--coherence to fill them. UNMEASURED IS NOT COHERENT.\n"
                         % (n_unmeas, len(rows)))
    if n_single:
        sys.stderr.write("[hapdb] %d of %d are singletons (no pairs, so coherence is inapplicable "
                         "-- reported separately, never as a pass)\n" % (n_single, len(rows)))
    con.close()


def cmd_load_boundary(a):
    """Load a boundary_elements.tsv as a boundary-RESOLVED element set plus its evidence.

    This is the input the element_set design exists for: same loci, different spans, because these
    extents come from relocate/insert walks rather than from min/max over detected machinery genes.
    Loading it beside the machinery set is what makes "was that haplotype an artifact of unresolved
    boundaries?" a query.

    Evidence is written CAPTAIN-KEYED. The captain is an hmmsearch gene call, so these rows carry
    across a re-boundarying by id -- unlike element-keyed rows, which need a coordinate-overlap
    join. Neither survives a re-annotation.
    """
    con = sqlite3.connect(a.db)
    con.executescript(SCHEMA)
    rows, hdr = [], None
    with open(a.boundary_elements) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if hdr is None:
                hdr = f
                continue
            rows.append(dict(zip(hdr, f)))
    need = ["captain", "contig", "begin", "end", "evidence", "quality", "extent_confidence"]
    missing = [c for c in need if c not in hdr]
    if missing:
        sys.exit("FATAL: %s lacks column(s): %s" % (a.boundary_elements, ", ".join(missing)))

    o2s = {}
    for f in read_tsv(a.ome2species, 2):
        sp = f[1].strip()
        o2s[f[0]] = (sp, sp.split("_")[0] if sp else None)

    elems, ev, omes = {}, [], set()
    for r in rows:
        ctg, bg, en = r["contig"], r["begin"], r["end"]
        ome = ctg.split("_")[0]
        eid = "%s_%s" % (ctg, bg)
        try:
            span = int(en) - int(bg)
        except ValueError:
            span = None
        elems[eid] = (ome, ctg, bg, en, span, r["extent_confidence"])
        omes.add(ome)
        ev.append((a.element_set, "captain", r["captain"], eid, r["evidence"],
                   r["quality"], r["extent_confidence"],
                   "n_captains_at_locus=%s;evidence_class=%s"
                   % (r.get("n_captains_at_locus", ""), r.get("evidence_class", "")),
                   json.dumps(r, separators=(",", ":"))))

    con.executemany("INSERT OR IGNORE INTO ome(ome,species,genus) VALUES (?,?,?)",
                    [(o, o2s.get(o, (None, None))[0], o2s.get(o, (None, None))[1])
                     for o in sorted(omes)])
    con.execute("INSERT OR REPLACE INTO element_set VALUES (?,?,?,?,?,?,?,?)",
                (a.element_set, "relocate_boundary", 1, os.path.basename(a.boundary_elements),
                 sha12(a.boundary_elements), len(elems), a.snapshot_date, a.set_notes))
    con.executemany("INSERT OR REPLACE INTO element VALUES (?,?,?,?,?,?,?,?)",
                    [(a.element_set, e) + elems[e] for e in sorted(elems)])
    con.execute("DELETE FROM evidence WHERE element_set_id=?", (a.element_set,))
    con.executemany("INSERT INTO evidence VALUES (?,?,?,?,?,?,?,?,?)", ev)
    con.commit()

    from collections import Counter
    kinds = Counter(r["evidence"] for r in rows)
    conf = Counter(r["extent_confidence"] for r in rows)
    sys.stderr.write("[hapdb] element set %s: %s elements, %s omes, boundaries RESOLVED\n"
                     % (a.element_set, format(len(elems), ","), format(len(omes), ",")))
    sys.stderr.write("[hapdb]   evidence: %s\n"
                     % ", ".join("%s=%s" % (k, format(v, ",")) for k, v in kinds.most_common()))
    risky = sum(v for k, v in conf.items() if k != "measured")
    sys.stderr.write("[hapdb]   extent confidence: %s\n"
                     % ", ".join("%s=%s" % (k, format(v, ",")) for k, v in conf.most_common()))
    if risky:
        sys.stderr.write("[hapdb]   NOTE %s of %s spans (%.1f%%) are NOT 'measured' -- the walk may "
                         "have run into host sequence. Resolved is a SET property; these rows are "
                         "individually less trustworthy and are kept distinct.\n"
                         % (format(risky, ","), format(len(rows), ","),
                            100.0 * risky / max(len(rows), 1)))
    con.close()


def cmd_compare_sets(a):
    """Overlap-join two element sets on coordinates and report how far their spans disagree.

    THIS IS THE QUERY THE element_set DESIGN EXISTS FOR. "Was that haplotype an artifact of
    unresolved boundaries?" is unanswerable if the re-run overwrote the old set; with both present
    it is arithmetic.

    COORDINATE OVERLAP, NEVER AN ID JOIN. element_id encodes ome_contig_START and the whole point
    of a new boundary set is that starts move -- so an id join would drop precisely the elements
    whose boundaries changed, which is the population being measured. It would look like it worked.

    Multiplicity is REPORTED, not silently collapsed: one element can overlap several in the other
    set, and a 1:many pair is a different observation from a 1:1 pair.
    """
    from collections import defaultdict
    con = sqlite3.connect(a.db)
    meta = {}
    for es in (a.set_a, a.set_b):
        r = con.execute("SELECT boundary_method,boundary_resolved,n_elements FROM element_set "
                        "WHERE element_set_id=?", (es,)).fetchone()
        if not r:
            sys.exit("FATAL: element set %s is not in %s" % (es, a.db))
        meta[es] = r

    def load(es):
        d = defaultdict(list)
        for eid, ctg, st, en, sp, cf in con.execute(
                "SELECT element_id,contig,start,end,span_bp,span_confidence FROM element "
                "WHERE element_set_id=?", (es,)):
            try:
                st, en = int(st), int(en)
            except (TypeError, ValueError):
                continue
            d[ctg].append((st, en, eid, sp, cf))
        return d
    A, B = load(a.set_a), load(a.set_b)

    pairs, na, nb = [], defaultdict(int), defaultdict(int)
    for ctg in set(A) & set(B):
        for as_, ae, aid, asp, acf in A[ctg]:
            for bs, be, bid, bsp, bcf in B[ctg]:
                if as_ < be and bs < ae and asp and bsp:
                    pairs.append((asp, bsp, bcf or acf))
                    na[aid] += 1
                    nb[bid] += 1
    print("%s (%s, boundaries %s, %s elements)" %
          (a.set_a, meta[a.set_a][0], "RESOLVED" if meta[a.set_a][1] else "NOT resolved",
           format(meta[a.set_a][2], ",")))
    print("%s (%s, boundaries %s, %s elements)" %
          (a.set_b, meta[a.set_b][0], "RESOLVED" if meta[a.set_b][1] else "NOT resolved",
           format(meta[a.set_b][2], ",")))
    if not pairs:
        sys.exit("\nNo overlapping loci. That is a finding, not an empty result -- check that the "
                 "two sets use the same contig naming before concluding they are disjoint.")
    print("\noverlapping locus pairs: %s   (1:1 for %s of %s A-elements, %s of %s B-elements)"
          % (format(len(pairs), ","),
             format(sum(1 for v in na.values() if v == 1), ","), format(len(na), ","),
             format(sum(1 for v in nb.values() if v == 1), ","), format(len(nb), ",")))

    q = lambda arr, p: arr[int(p * (len(arr) - 1))]

    def block(sub, label):
        if not sub:
            print("  %-24s (none)" % label)
            return
        r = sorted(max(x, y) / max(min(x, y), 1) for x, y, _ in sub)
        d = sorted(y - x for x, y, _ in sub)
        big = sum(1 for x, y, _ in sub if y > x)
        print("  %-24s n=%-6s ratio med %6.2f  p90 %7.2f | B larger %5.1f%% | median delta %+11s bp"
              % (label, format(len(sub), ","), q(r, .5), q(r, .9),
                 100.0 * big / len(sub), format(q(d, .5), ",")))

    print("\nSPAN DISAGREEMENT, same locus")
    block(pairs, "all")
    confs = sorted({p[2] for p in pairs if p[2]})
    for c in confs:
        block([p for p in pairs if p[2] == c], "span_confidence=%s" % c)
    r = sorted(max(x, y) / max(min(x, y), 1) for x, y, _ in pairs)
    print()
    for thr in (1.1, 1.5, 2.0, 5.0, 10.0):
        n = sum(1 for x in r if x >= thr)
        print("  differ by >= %5.1fx : %6s of %s (%.1f%%)"
              % (thr, format(n, ","), format(len(r), ","), 100.0 * n / len(r)))
    print("\n  A span that differs by 2x on the SAME LOCUS is not a small correction: every "
          "within-haplotype\n  similarity computed on the unresolved set is divided by a union "
          "that moves with it.")
    con.close()


def cmd_restriction(a):
    """What a span_confidence filter would DROP, by taxon -- because a filter is a scope
    restriction, not a neutral operation.

    Restricting an element set to 'measured' spans is defensible only if you can show what left.
    If the excluded rows concentrate in a lineage, the restriction is itself a SELECTION and every
    downstream number inherits that bias -- so this prints the excluded rate per genus against the
    base rate, and how few genera carry half the exclusions.
    """
    from collections import Counter, defaultdict
    con = sqlite3.connect(a.db)
    rows = con.execute("SELECT e.span_confidence, o.genus FROM element e JOIN ome o ON o.ome=e.ome "
                       "WHERE e.element_set_id=?", (a.element_set,)).fetchall()
    if not rows:
        sys.exit("FATAL: element set %s has no elements in %s" % (a.element_set, a.db))
    if all(cf is None for cf, _ in rows):
        sys.exit("FATAL: element set %s carries no span_confidence, so there is nothing to restrict "
                 "ON. That is not the same as nothing being excluded." % a.element_set)
    keep = set(a.keep.split(","))
    tot, byg = Counter(), defaultdict(Counter)
    for cf, gn in rows:
        cls = "keep" if cf in keep else "drop"
        tot[cls] += 1
        byg[gn or "(unmapped)"][cls] += 1
    N = sum(tot.values())
    base = tot["drop"] / float(N)
    print("SCOPE RESTRICTION on %s: keeping span_confidence in {%s}" % (a.element_set, a.keep))
    print("  %s of %s kept, %s dropped (%.1f%%)"
          % (format(tot["keep"], ","), format(N, ","), format(tot["drop"], ","), 100 * base))
    rk = []
    for g, c in byg.items():
        n = sum(c.values())
        if n >= a.min_n:
            rk.append((c["drop"] / float(n), n, c["drop"], g))
    rk.sort(reverse=True)
    print("\n  by GENUS (>= %d elements), ranked by drop rate:" % a.min_n)
    print("  %-26s %8s %9s %8s %9s" % ("genus", "n", "dropped", "rate", "vs base"))
    for rate, n, dr, g in rk[:10]:
        print("  %-26s %8s %9s %7.1f%% %8.2fx"
              % (g, format(n, ","), format(dr, ","), 100 * rate, rate / base if base else 0))
    ex = sorted(((c["drop"], g) for g, c in byg.items()), reverse=True)
    cum, need = 0, 0
    for i, (v, g) in enumerate(ex, 1):
        cum += v
        if cum >= 0.5 * tot["drop"]:
            need = i
            break
    print("\n  CONCENTRATION: %d genera of %d hold 50%% of the dropped elements."
          % (need, len(byg)))
    wiped = [(n, g, dr) for rate, n, dr, g in rk if rate >= 0.9]
    if wiped:
        print("  NEARLY ELIMINATED by this restriction (>=90% dropped):")
        for n, g, dr in wiped:
            print("    %-24s %s of %s" % (g, format(dr, ","), format(n, ",")))
        print("  A restriction that removes a genus almost entirely is a SELECTION. Every "
              "downstream\n  number on the restricted set inherits it, and it must be reported "
              "beside the result,\n  not in a methods note.")
        print("\n  AND IT IS A REASON TO DIAGNOSE, NOT TO FILTER. A drop rate this concentrated is "
              "rarely a\n  property of the elements -- it is usually a property of the COMPARISON. "
              "Parastagonospora\n  reached 306 of 309 here because its isolates are too syntenic "
              "for flank divergence to\n  localise a boundary at all (median span 344 kb against "
              "15-20 kb elsewhere; median 66\n  co-linear anchors against 3-7), so the walk is "
              "correctly reporting co-linearity rather\n  than mis-stopping. The fix for that is "
              "an explicit UNINFORMATIVE call in the caller, which\n  keeps the genus in the "
              "denominator as \'tested, not resolvable here\' -- not a filter that\n  deletes it "
              "and leaves \'no elements found\' as the reading.")
    con.close()


def cmd_link(a):
    """Materialise captain -> haplotype across two element sets, by coordinate overlap.

    This is what makes the database useful to someone with their own genome: relocate hands them
    captainIDs, and this answers "has this captain's element been seen before, and where". The
    captain key is an hmmsearch GENE CALL and survives a re-boundarying, which is why the lookup is
    hung off it rather than off an element id.

    IT IS AN OVERLAP, NOT AN IDENTITY, AND EVERY ROW SAYS SO. The overlap size and its fraction of
    the captain's locus are stored so a consumer can set its own bar rather than inheriting mine.
    """
    from collections import defaultdict
    con = sqlite3.connect(a.db)
    con.executescript(SCHEMA)
    aset, = con.execute("SELECT element_set_id FROM assignment WHERE assignment_id=?",
                        (a.assignment,)).fetchone() or (None,)
    if aset is None:
        sys.exit("FATAL: assignment %s not in %s" % (a.assignment, a.db))
    if aset == a.captain_set:
        sys.exit("FATAL: --captain-set and the assignment's element set are the same (%s). The link "
                 "exists to cross two sets; within one, membership is already a join." % aset)

    hap = defaultdict(list)
    for eid, ctg, st, en in con.execute(
            "SELECT e.element_id,e.contig,e.start,e.end FROM element e "
            "JOIN membership m ON m.element_id=e.element_id AND m.assignment_id=? "
            "WHERE e.element_set_id=?", (a.assignment, aset)):
        try:
            hap[ctg].append((int(st), int(en), eid))
        except (TypeError, ValueError):
            continue
    hapof = dict(con.execute("SELECT element_id,haplotype_id FROM membership WHERE assignment_id=?",
                             (a.assignment,)))

    caps = list(con.execute(
        "SELECT DISTINCT v.key_value, e.element_id, e.contig, e.start, e.end "
        "FROM evidence v JOIN element e ON e.element_id=v.element_id "
        "AND e.element_set_id=v.element_set_id "
        "WHERE v.element_set_id=? AND v.key_type='captain'", (a.captain_set,)))
    if not caps:
        sys.exit("FATAL: no captain-keyed evidence in element set %s. Nothing to link -- that is a "
                 "missing input, not an empty result." % a.captain_set)

    out, unmatched = [], 0
    for cap, ceid, ctg, cs, ce in caps:
        try:
            cs, ce = int(cs), int(ce)
        except (TypeError, ValueError):
            continue
        best = None
        for hs, he, heid in hap.get(ctg, []):
            ov = min(ce, he) - max(cs, hs)
            if ov > 0 and (best is None or ov > best[0]):
                best = (ov, heid)
        if best is None:
            unmatched += 1
            continue
        ov, heid = best
        out.append((cap, a.captain_set, ceid, a.assignment, hapof.get(heid, "?"), heid,
                    "coordinate_overlap", ov, round(ov / float(max(ce - cs, 1)), 4)))
    con.execute("DELETE FROM captain_haplotype WHERE assignment_id=?", (a.assignment,))
    con.executemany("INSERT OR REPLACE INTO captain_haplotype VALUES (?,?,?,?,?,?,?,?,?)", out)
    con.commit()
    fr = [r[8] for r in out]
    fr.sort()
    sys.stderr.write("[hapdb] linked %s of %s captains to a haplotype in %s (%s had no overlapping "
                     "element -- absence of a link, not absence of a haplotype)\n"
                     % (format(len(out), ","), format(len(caps), ","), a.assignment,
                        format(unmatched, ",")))
    if fr:
        sys.stderr.write("[hapdb]   overlap as a fraction of the captain locus: median %.2f, "
                         "p10 %.2f -- a consumer should set its own floor\n"
                         % (fr[len(fr) // 2], fr[int(0.1 * (len(fr) - 1))]))
    con.close()


def cmd_captain(a):
    """THE USER-FACING LOOKUP: "I have this captain -- has its element been seen before?"

    Answers with the haplotype, every isolate/species/genus that haplotype has been seen in, and --
    inseparably -- whether the haplotype is one object. A "seen in 7 species" answer from a bin
    containing pairs that share no sequence is counting more than one thing, so the coherence is
    printed with the span rather than beside it.

    The link itself is a COORDINATE OVERLAP across two element sets, and its size is printed. At
    p10 the overlap covers only 7% of the captain's locus -- a link that weak is a lead, not an
    identification, and the number is shown so the reader draws that line rather than the tool.
    """
    con = sqlite3.connect(a.db)
    rows = con.execute(
        "SELECT ch.haplotype_id, ch.overlap_bp, ch.frac_of_captain_locus, ch.join_method, "
        "h.n_elements, h.n_omes, h.n_species, h.n_genera, h.coherence, h.median_jaccard, "
        "h.frac_pairs_zero, a.k, a.similarity_measure "
        "FROM captain_haplotype ch JOIN haplotype h ON h.assignment_id=ch.assignment_id "
        "AND h.haplotype_id=ch.haplotype_id "
        "JOIN assignment a ON a.assignment_id=ch.assignment_id "
        "WHERE ch.captain_id=? AND ch.assignment_id=?", (a.captain, a.assignment)).fetchall()
    if not rows:
        known = con.execute("SELECT COUNT(*) FROM captain_haplotype WHERE assignment_id=?",
                            (a.assignment,)).fetchone()[0]
        print("%s: NO LINK in assignment %s." % (a.captain, a.assignment))
        print("  That is the absence of a LINK, not the absence of a haplotype. %s captains are "
              "linked in\n  this assignment; a captain missing from that set was either not in the "
              "reference corpus\n  or its locus did not overlap a clustered element."
              % format(known, ","))
        return
    for (hid, ov, fr, meth, ne, no, nsp, ng, coh, med, fz, k, meas) in rows:
        print("%s  ->  %s" % (a.captain, hid))
        print("  link: %s, %s bp = %.0f%% of the captain locus%s"
              % (meth, format(ov, ","), 100 * fr,
                 "   ** WEAK -- treat as a lead, not an identification" if fr < 0.25 else ""))
        print("  haplotype: %d elements in %d isolates / %d species / %d genera"
              % (ne, no, nsp, ng))
        line = "  coherence: %s" % coh
        if med is not None:
            import math
            ident = (" (median within-haplotype %s %.3f" % (meas, med)) + \
                    ((" ~ %.2f%% identity at k=%s)" % (100 * math.exp(math.log(med) / k), k))
                     if meas == "jaccard" and k and med > 0 else ")")
            line += ident
        print(line)
        if coh == "incoherent":
            print("  ** THIS BIN IS NOT ONE OBJECT (%.1f%% of its pairs share nothing). Its %d-species"
                  "\n     span counts more than one thing -- do not quote it as this element's range."
                  % (100 * (fz or 0), nsp))
        elif coh == "unmeasured":
            print("  ** coherence UNMEASURED -- not the same as coherent.")
        print("\n  seen in:")
        for gn, sp, ome in con.execute(
                "SELECT o.genus,o.species,o.ome FROM membership m "
                "JOIN assignment asg ON asg.assignment_id=m.assignment_id "
                "JOIN element e ON e.element_id=m.element_id AND e.element_set_id=asg.element_set_id "
                "JOIN ome o ON o.ome=e.ome WHERE m.assignment_id=? AND m.haplotype_id=? "
                "ORDER BY o.genus,o.species,o.ome", (a.assignment, hid)):
            print("    %-22s %-34s %s" % (gn or "-", (sp or "no mapping").replace("_", " "), ome))
    con.close()


def _assignments(con):
    return con.execute(
        "SELECT a.assignment_id, a.k, a.edge_threshold, a.inflation, a.similarity_measure, "
        "a.n_elements, a.n_haplotypes, a.element_set_id, s.boundary_resolved "
        "FROM assignment a JOIN element_set s ON s.element_set_id=a.element_set_id "
        "ORDER BY a.assignment_id").fetchall()


def cmd_report(a):
    con = sqlite3.connect(a.db)
    asg = _assignments(con)
    if not asg:
        sys.exit("FATAL: %s holds no assignments." % a.db)
    print("ASSIGNMENTS IN %s" % a.db)
    print("  %-20s %5s %7s %5s %-11s %8s %8s %-18s %s"
          % ("assignment", "k", "thresh", "infl", "measure", "elements", "haplo", "element_set",
             "boundaries"))
    for r in asg:
        print("  %-20s %5s %7s %5s %-11s %8s %8s %-18s %s"
              % (r[0], r[1], r[2], r[3], r[4], format(r[5], ","), format(r[6], ","), r[7],
                 "RESOLVED" if r[8] else "NOT resolved (span = annotation proxy)"))
    if any(not r[8] for r in asg):
        print("  NOTE: an element set without resolved boundaries has spans set by ANNOTATION "
              "DEPTH, not by measurement. Every within-haplotype similarity computed on it is "
              "confounded by that, and every panel built on it is PROVISIONAL.")
    if len({r[4] for r in asg}) > 1:
        print("  NOTE: this file mixes similarity measures. Jaccard and containment are DIFFERENT "
              "measures, not strict/loose settings of one -- never pool them.")

    for aid in ([a.assignment] if a.assignment else [r[0] for r in asg]):
        print("\n--- %s" % aid)
        tot, = con.execute("SELECT COUNT(*) FROM haplotype WHERE assignment_id=?", (aid,)).fetchone()
        for st, n in con.execute("SELECT coherence, COUNT(*) FROM haplotype WHERE assignment_id=? "
                                 "GROUP BY coherence ORDER BY COUNT(*) DESC", (aid,)):
            print("  coherence %-22s %6d of %d (%.1f%%)" % (st, n, tot, 100.0 * n / tot))

        # THE GUARD. Widest taxonomic spans, each carrying the coherence of its own bin -- because
        # "seen in N species" is the most quotable and most easily wrong thing here.
        print("\n  WIDEST TAXONOMIC SPANS -- coherence shown because the span means nothing "
              "without it:")
        print("  %-12s %5s %6s %7s %7s  %-22s %s"
              % ("haplotype", "n", "omes", "species", "genera", "coherence", "frac_pairs_zero"))
        q = con.execute("SELECT haplotype_id,n_elements,n_omes,n_species,n_genera,coherence,"
                        "frac_pairs_zero FROM haplotype WHERE assignment_id=? "
                        "ORDER BY n_species DESC, n_genera DESC LIMIT 10", (aid,))
        risky = 0
        for h, ne, no, nsp, ng, co, fz in q:
            flag = ""
            if co == "incoherent":
                flag, risky = "  <-- NOT ONE OBJECT", risky + 1
            elif co == "unmeasured":
                flag = "  <-- coherence unmeasured; this is not a pass"
            print("  %-12s %5d %6d %7d %7d  %-22s %s%s"
                  % (h, ne, no, nsp, ng, co,
                     "n/a" if fz is None else "%.4f" % fz, flag))
        if risky:
            print("\n  %d of the 10 widest spans sit in bins that are NOT ONE OBJECT. Their species "
                  "counts are counting more than one thing and must not be quoted as one "
                  "element's range." % risky)
        else:
            print("\n  None of the 10 widest spans is in a bin flagged incoherent -- but check the "
                  "coherence column above for 'unmeasured' before treating that as clearance.")
    con.close()


def cmd_hap(a):
    con = sqlite3.connect(a.db)
    row = con.execute("SELECT n_elements,n_omes,n_species,n_genera,n_pairs,min_jaccard,"
                      "median_jaccard,max_jaccard,frac_pairs_zero,coherence FROM haplotype "
                      "WHERE assignment_id=? AND haplotype_id=?",
                      (a.assignment, a.haplotype)).fetchone()
    if not row:
        sys.exit("FATAL: %s is not in assignment %s of %s" % (a.haplotype, a.assignment, a.db))
    ne, no, nsp, ng, npair, mn, md, mx, fz, co = row
    meas, k = con.execute("SELECT similarity_measure,k FROM assignment WHERE assignment_id=?",
                          (a.assignment,)).fetchone()
    print("%s  (assignment %s, k=%s, measure=%s)" % (a.haplotype, a.assignment, k, meas))
    print("  %d elements in %d omes / %d species / %d genera" % (ne, no, nsp, ng))
    print("  coherence: %s" % co)
    if md is not None:
        ident = ""
        if meas == "jaccard" and k:
            import math
            if md > 0:
                ident = "  (~%.2f%% identity at k=%s)" % (100 * math.exp(math.log(md) / k), k)
        print("  within-haplotype %s: min %.4f median %.4f max %.4f over %d pairs%s"
              % (meas, mn, md, mx, npair, ident))
        print("  fraction of pairs sharing nothing: %.4f" % fz)
    if co == "incoherent":
        print("  ** THIS BIN IS NOT ONE OBJECT. Its taxonomic span counts more than one thing.")
    elif co == "unmeasured":
        print("  ** COHERENCE UNMEASURED -- that is not the same as coherent.")

    print("\n  every isolate, species and genus this haplotype has been seen in:")
    q = con.execute("SELECT o.ome, o.species, o.genus, e.element_id, e.contig, "
                    "e.span_bp, a.median_j_to_rest, a.n_zero_pairs "
                    "FROM membership m "
                    "JOIN assignment asg ON asg.assignment_id=m.assignment_id "
                    "JOIN element e ON e.element_id=m.element_id "
                    "AND e.element_set_id=asg.element_set_id "
                    "JOIN ome o ON o.ome=e.ome "
                    "LEFT JOIN element_attachment a ON a.element_id=m.element_id "
                    "AND a.assignment_id=m.assignment_id "
                    "WHERE m.assignment_id=? AND m.haplotype_id=? ORDER BY o.genus,o.species,o.ome",
                    (a.assignment, a.haplotype))
    print("  %-12s %-32s %11s %9s %6s" % ("ome", "species", "span_bp", "attach", "zeros"))
    for ome, sp, gn, eid, ctg, span, att, nz in q:
        print("  %-12s %-32s %11s %9s %6s"
              % (ome, sp or "(no mapping)", "n/a" if span is None else format(span, ","),
                 "n/a" if att is None else "%.3f" % att, "n/a" if nz is None else nz))
    br, = con.execute("SELECT s.boundary_resolved FROM assignment a JOIN element_set s "
                      "ON s.element_set_id=a.element_set_id WHERE a.assignment_id=?",
                      (a.assignment,)).fetchone()
    print("\n  span_bp: %s" % ("measured boundaries." if br else
          "NOT a boundary -- min/max over DETECTED MACHINERY GENES. Two true\n"
          "  copies annotated to different depth differ here with no difference in sequence, so "
          "this\n  column must not be read as element size, and the similarities above are "
          "confounded by it."))
    con.close()


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    b = sub.add_parser("build")
    b.add_argument("--db", required=True)
    b.add_argument("--nodes", required=True)
    b.add_argument("--elements", required=True)
    b.add_argument("--ome2species", required=True)
    b.add_argument("--assignment", required=True, help="id for THIS clustering, e.g. k510_j005_i15")
    b.add_argument("--element-set", required=True, dest="element_set",
                   help="id for the ELEMENT SET being clustered, e.g. machinery_jul23. Versioned "
                        "separately from the assignment because new boundaries change the span of "
                        "the same locus.")
    b.add_argument("--boundary-method", required=True, dest="boundary_method",
                   choices=["machinery_extent", "relocate_boundary", "insert_emptysite"])
    b.add_argument("--boundary-resolved", action="store_true", dest="boundary_resolved",
                   help="set ONLY when spans are measured boundaries. Absent = the span is an "
                        "annotation-depth proxy and must not be read as element size.")
    b.add_argument("--snapshot-date", dest="snapshot_date", default=None)
    b.add_argument("--set-notes", dest="set_notes", default=None)
    b.add_argument("--method", default="sourmash+mcl")
    b.add_argument("--k", type=int)
    b.add_argument("--threshold", type=float)
    b.add_argument("--inflation", type=float)
    b.add_argument("--measure", required=True,
                   choices=["jaccard", "containment_max", "containment_min"],
                   help="containment is not a stricter jaccard, and max/min are different "
                        "questions: max = same element (membership), min = same boundary (QC)")
    b.add_argument("--coherence", help="haplotype/n_elements/n_pairs/min/median/max/frac_pairs_zero")
    b.add_argument("--attachment", help="element_id/median_j_to_rest/n_zero_pairs/n_pairs")
    b.add_argument("--source", default="shipped", choices=["shipped", "local"])
    b.add_argument("--notes", default=None)
    b.set_defaults(fn=cmd_build)

    lb = sub.add_parser("load-boundary")
    lb.add_argument("--db", required=True)
    lb.add_argument("--boundary-elements", required=True, dest="boundary_elements")
    lb.add_argument("--ome2species", required=True)
    lb.add_argument("--element-set", required=True, dest="element_set")
    lb.add_argument("--snapshot-date", dest="snapshot_date", default=None)
    lb.add_argument("--set-notes", dest="set_notes", default=None)
    lb.set_defaults(fn=cmd_load_boundary)

    cs = sub.add_parser("compare-sets")
    cs.add_argument("--db", required=True)
    cs.add_argument("--set-a", required=True, dest="set_a")
    cs.add_argument("--set-b", required=True, dest="set_b")
    cs.set_defaults(fn=cmd_compare_sets)

    rs = sub.add_parser("restriction")
    rs.add_argument("--db", required=True)
    rs.add_argument("--element-set", required=True, dest="element_set")
    rs.add_argument("--keep", default="measured")
    rs.add_argument("--min-n", type=int, default=25, dest="min_n")
    rs.set_defaults(fn=cmd_restriction)

    lk = sub.add_parser("link")
    lk.add_argument("--db", required=True)
    lk.add_argument("--assignment", required=True, help="the haplotype assignment to link INTO")
    lk.add_argument("--captain-set", required=True, dest="captain_set",
                    help="element set holding captain-keyed evidence")
    lk.set_defaults(fn=cmd_link)

    cp = sub.add_parser("captain")
    cp.add_argument("--db", required=True)
    cp.add_argument("--assignment", required=True)
    cp.add_argument("--captain", required=True)
    cp.set_defaults(fn=cmd_captain)

    r = sub.add_parser("report")
    r.add_argument("--db", required=True)
    r.add_argument("--assignment")
    r.set_defaults(fn=cmd_report)

    h = sub.add_parser("hap")
    h.add_argument("--db", required=True)
    h.add_argument("--assignment", required=True)
    h.add_argument("--haplotype", required=True)
    h.set_defaults(fn=cmd_hap)

    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
