#!/usr/bin/env python3
"""Build the atlas DIAMOND database and metadata table that `starfish atlas --atlas` consumes.

The atlas is a partition of Starship-window proteins into families, each carrying a verdict about
how it is distributed: how many elements hold it, whether it is enriched inside elements against
their matched flanks, where in an element it sits, and how broadly it is spread across genera. That
verdict is the reason a hit is worth anything, so the database ships as TWO files that must be built
together and stay together:

    <out>.dmnd      diamond database of one representative protein per family
    <out>.meta.tsv  one row per family, keyed by the same id the dmnd targets carry

THE THING THAT MAKES THIS FAIL SILENTLY. A family key IS a representative protein id, so a metadata
table and a rep fasta from two different clustering runs join happily and return a small, well-
formed, WRONG answer -- ids that exist in both runs but name different families. This script
therefore refuses to build unless every family it keeps has a sequence, unless you say
--allow-partial, and it stamps the shortfall into the metadata header when you do.
"""
import argparse, hashlib, os, subprocess, sys, time

# What the report reads. Everything else in the master is dropped: a shipped database that carries
# 68 columns invites someone to join on one that was never validated for this use.
KEEP = ["family", "identity", "identity_label", "starfish_tag", "pfam", "pfam_name", "pfam_desc",
        "foldseek_confidence", "foldseek_desc", "n_proteins", "n_elements", "n_species", "n_genera",
        "top_genus", "breadth", "dir_IN_UP", "p_IN_UP", "dir_IN_CORE", "p_IN_CORE",
        "position_class", "median_relpos", "klass", "mrca_rank"]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_master(path):
    """family_master.tsv, tolerating its duplicated `starfish_tag` header.

    A dict comprehension over zip(header, values) silently keeps the LAST column of a repeated name.
    The two `starfish_tag` columns hold different things, so the first is taken and the collision is
    reported rather than resolved by accident.
    """
    rows, hdr, dupes = [], None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            if hdr is None:
                if line.startswith("#"):
                    continue
                hdr = line.split("\t")
                seen = {}
                for i, c in enumerate(hdr):
                    if c in seen:
                        dupes.append(c)
                    else:
                        seen[c] = i
                idx = seen
                continue
            if line.startswith("#"):
                continue
            v = line.split("\t")
            v += [""] * (len(hdr) - len(v))
            rows.append({c: v[i] for c, i in idx.items()})
    if dupes:
        print("[note] duplicated column name(s) in the master, first occurrence used: %s"
              % ", ".join(sorted(set(dupes))))
    return rows


def read_fasta(path):
    name, seq = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name:
        yield name, "".join(seq)


ap = argparse.ArgumentParser()
ap.add_argument("--reps", required=True, help="FASTA of family representatives, headers = family ids")
ap.add_argument("--master", required=True, help="family_master.tsv")
ap.add_argument("--out", required=True, help="output prefix; writes <out>.dmnd and <out>.meta.tsv")
ap.add_argument("--min-elements", type=int, default=1,
                help="keep families seen in at least this many elements (default 1)")
ap.add_argument("--allow-partial", action="store_true",
                help="build even when some kept families have no representative sequence")
ap.add_argument("--threads", type=int, default=4)
A = ap.parse_args()

rows = read_master(A.master)
if not rows:
    sys.exit("[FATAL] no rows read from " + A.master)
kept = []
for r in rows:
    try:
        n = int(r.get("n_elements") or 0)
    except ValueError:
        n = 0
    if n >= A.min_elements:
        kept.append(r)
want = {r["family"] for r in kept}
print("[in]  %d families in the master, %d with n_elements >= %d"
      % (len(rows), len(kept), A.min_elements))

faa = A.out + ".reps.faa"
have, written = set(), 0
with open(faa, "w") as f:
    for name, seq in read_fasta(A.reps):
        if name in want and name not in have:
            seq = seq.replace("-", "").replace(".", "").rstrip("*").replace("*", "X").upper()
            if not seq:
                continue
            f.write(">%s\n%s\n" % (name, seq))
            have.add(name)
            written += 1
missing = want - have
print("[seq] %d of %d families have a representative sequence" % (written, len(want)))
if missing:
    sample = ", ".join(sorted(missing)[:5])
    msg = ("%d families have no sequence in %s (e.g. %s).\n"
           "        A family key is a representative protein id, so this usually means the rep\n"
           "        fasta and the master came from DIFFERENT clustering runs. Check that before\n"
           "        reaching for --allow-partial: a partial build under-calls silently."
           % (len(missing), A.reps, sample))
    if not A.allow_partial:
        sys.exit("[FATAL] " + msg)
    print("[WARN] " + msg)
    with open(A.out + ".missing.ids", "w") as f:
        f.write("\n".join(sorted(missing)) + "\n")

cmd = ["diamond", "makedb", "--in", faa, "--db", A.out, "--threads", str(A.threads), "--quiet"]
try:
    subprocess.run(cmd, check=True)
except FileNotFoundError:
    sys.exit("[FATAL] diamond is not on PATH")
except subprocess.CalledProcessError as e:
    sys.exit("[FATAL] diamond makedb failed: %s" % e)

stamp = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
with open(A.out + ".meta.tsv", "w") as f:
    f.write("# STAMP %s | starfish atlas database | families=%d with a sequence, %d requested at "
            "n_elements>=%d | reps=%s sha256=%s | master=%s sha256=%s%s\n"
            % (stamp, written, len(want), A.min_elements,
               os.path.basename(A.reps), sha256(A.reps)[:16],
               os.path.basename(A.master), sha256(A.master)[:16],
               " | PARTIAL BUILD, %d families have no sequence and can never be called" % len(missing)
               if missing else ""))
    f.write("\t".join(KEEP) + "\n")
    for r in kept:
        if r["family"] not in have:
            continue
        f.write("\t".join((r.get(c, "") or "").replace("\t", " ") for c in KEEP) + "\n")

os.remove(faa)
print("[out] %s.dmnd and %s.meta.tsv" % (A.out, A.out))
print("      use with: starfish atlas --atlas %s.dmnd --atlasMeta %s.meta.tsv ..." % (A.out, A.out))
