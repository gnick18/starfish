#!/usr/bin/env python3
"""Build the atlasmini fixture: one contig, three regions, real reference proteins.

WHY A SYNTHETIC CONTIG WITH REAL PROTEINS. The thing that has to be tested is the interpretation,
not the sequence: does a captain at the edge orient the element, does a captain 32 kb in trip the
warning, does an `fre` hit get reported as not discriminating rather than as machinery. Real
coordinates would drag in a real assembly and its licence, and would fix the captain wherever that
genome happens to put it. So the coordinates are chosen and the proteins are real, which is the half
that decides whether a call is right.

The three regions are the same element seen with three different boundaries, which is exactly the
mistake this module exists to catch:

  atlasmini_good     50,000-200,000   captain 1,250 bp inside the begin edge   -> no captain warning
  atlasmini_deep     20,000-200,000   captain 32,250 bp in                     -> CAPTAIN_NOT_TERMINAL
  atlasmini_offside  60,000-200,000   captain in the upstream flank            -> CAPTAIN_IN_FLANK

Background genes are BUSCO single-copy orthologues, the correct negative control: they are core
genome by definition, so any Starship library that lights them up is over-calling.
"""
import gzip, os, random, sys

HERE = os.path.dirname(os.path.abspath(__file__))
DB = os.path.abspath(os.path.join(HERE, "..", "..", "db"))
BUSCO = os.path.expanduser("~/Desktop/BGCs_Antismash/Integration/all_busco_prots.faa.gz")
OME = "atlasmini"
CONTIG = OME + "_c1"
CONTIG_LEN = 260000


def read_fasta(path, opener=open):
    name, seq = None, []
    with opener(path, "rt") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                # the SDF/TDF reference proteins were cut from alignments, so they carry gaps. A
                # proteome does not, and this fixture is standing in for one.
                seq.append(line.strip().replace("-", "").replace(".", ""))
    if name:
        yield name, "".join(seq)


def pick(path, wanted=None, n=1, minlen=150, maxlen=1200, opener=open):
    """Take named records, or the first n that are a sensible length."""
    out = []
    for name, seq in read_fasta(path, opener):
        if wanted is not None:
            if name in wanted:
                out.append((name, seq))
                if len(out) == len(wanted):
                    break
        elif minlen <= len(seq) <= maxlen:
            out.append((name, seq))
            if len(out) == n:
                break
    return out


cap = pick(os.path.join(DB, "YRsuperfamRefs.faa"), n=1, minlen=300, maxlen=900)
d37 = pick(os.path.join(DB, "duf3723.mycoDB.faa"), n=1, minlen=300, maxlen=1200)
fre = pick(os.path.join(DB, "fre.mycoDB.faa"), n=1, minlen=200, maxlen=900)
nlr = pick(os.path.join(DB, "nlr.mycoDB.faa"), n=1, minlen=300, maxlen=1200)
plp = pick(os.path.join(DB, "plp.mycoDB.faa"), n=1, minlen=200, maxlen=900)
sdf = pick(os.path.join(DB, "starship_specific.refs.faa"), n=2, minlen=150, maxlen=900)
tdf = pick(os.path.join(DB, "starship_enriched_notsig.refs.faa"), n=1, minlen=150, maxlen=900)

if not os.path.exists(BUSCO):
    sys.exit("[FATAL] background proteins not found at %s -- this fixture needs a set of core-genome\n"
             "        proteins as its negative control. Point BUSCO at any single-copy orthologue set." % BUSCO)
bg = pick(BUSCO, n=16, minlen=200, maxlen=700, opener=gzip.open)

# contig, gene, coordinates. Everything downstream is measured from these numbers, so they are
# written once, here, and not recomputed anywhere.
LAYOUT = [
    ("g001", 4000, 6200, "+", bg[0]), ("g002", 12000, 13800, "-", bg[1]),
    ("g003", 22000, 24100, "+", bg[2]), ("g004", 33000, 35200, "-", bg[3]),
    ("g005", 44000, 46300, "+", bg[4]),
    ("g010", 51000, 53500, "+", cap[0]),
    ("g011", 56000, 58200, "-", d37[0]),
    ("g012", 62000, 63500, "+", sdf[0]),
    ("g013", 70000, 71800, "+", sdf[1]),
    ("g014", 88000, 89500, "-", tdf[0]),
    ("g015", 100000, 101500, "+", fre[0]),
    ("g016", 112000, 115000, "-", nlr[0]),
    ("g017", 130000, 131800, "+", plp[0]),
    ("g018", 141000, 143100, "+", bg[5]), ("g019", 152000, 154200, "-", bg[6]),
    ("g020", 163000, 164900, "+", bg[7]), ("g021", 172000, 174300, "-", bg[8]),
    ("g022", 183000, 185100, "+", bg[9]), ("g023", 194000, 196200, "-", bg[10]),
    ("g030", 206000, 208200, "+", bg[11]), ("g031", 217000, 219100, "-", bg[12]),
    ("g032", 229000, 231300, "+", bg[13]), ("g033", 240000, 242200, "-", bg[14]),
    ("g034", 251000, 253400, "+", bg[15]),
]

random.seed(20260910)
seq = "".join(random.choice("ACGT") for _ in range(CONTIG_LEN))
with open(os.path.join(HERE, OME + ".fna"), "w") as f:
    f.write(">%s\n" % CONTIG)
    for i in range(0, CONTIG_LEN, 80):
        f.write(seq[i:i + 80] + "\n")

with open(os.path.join(HERE, OME + ".gff3"), "w") as f:
    f.write("##gff-version 3\n")
    for gid, b, e, strand, (src, _s) in LAYOUT:
        name = "%s_%s" % (OME, gid)
        f.write("\t".join([CONTIG, "atlasmini", "mRNA", str(b), str(e), ".", strand, ".",
                           "ID=%s;Name=%s;source_protein=%s" % (name, name, src)]) + "\n")

with open(os.path.join(HERE, OME + ".faa"), "w") as f:
    for gid, b, e, strand, (src, s) in LAYOUT:
        f.write(">%s_%s %s\n%s\n" % (OME, gid, src, s))

# paths are relative to the repository root, not absolute: an absolute path baked into a committed
# fixture only works on the machine that built it. Run starfish from the repo root, or regenerate.
REL = "fixtures/atlasmini"
with open(os.path.join(HERE, "ome2assembly.txt"), "w") as f:
    f.write("%s\t%s/%s.fna\n" % (OME, REL, OME))
with open(os.path.join(HERE, "ome2gff.txt"), "w") as f:
    f.write("%s\t%s/%s.gff3\n" % (OME, REL, OME))
with open(os.path.join(HERE, "regions.bed"), "w") as f:
    f.write("%s\t50000\t200000\tatlasmini_good\n" % CONTIG)
    f.write("%s\t20000\t200000\tatlasmini_deep\n" % CONTIG)
    f.write("%s\t60000\t200000\tatlasmini_offside\n" % CONTIG)

print("wrote %d genes on %s (%d bp)" % (len(LAYOUT), CONTIG, CONTIG_LEN))
for gid, b, e, strand, (src, s) in LAYOUT:
    print("  %-6s %7d %7d %s  %-28s %d aa" % (gid, b, e, strand, src, len(s)))
