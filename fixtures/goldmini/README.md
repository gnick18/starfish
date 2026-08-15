# goldmini — a 6-genome local control fixture

relocate runs on this in **158 s** on a laptop. That is the point: the CHTC round trip was the
iteration bottleneck, and every change to the calling logic needed a 30-minute chunk to say anything.

    cd fixtures/goldmini
    makeblastdb -in <(cat genomes/*.fna) -dbtype nucl -parse_seqids -out minidb   # once
    sed 's|genomes/|'"$PWD"'/genomes/|' assembly.mini.tsv > assembly.local.tsv    # once
    perl -I ../../lib ../../main/relocate -a assembly.local.tsv -d minidb \
         -b captains.mini.bed -i tyr --length 1000-1500000 --nohop --prefilter -T 4 -x mini -o out/

`--prefilter` is safe here: measured lossless on the full gold bundle (8/8 chunks, 0 calls gained or
lost) at a median 1.65x speedup, and it retires 11 of these 31 captains before any tiling.

## One local dependency

relocate needs `Sort::Naturally`, which the starfish container has and a bare laptop perl does not.
It is NOT vendored here -- third-party CPAN code with its own licence, and vendoring it would drift
from whatever the container ships. Fetch it into the fork's own lib, which is already on `-I`:

    curl -sL https://cpan.metacpan.org/authors/id/B/BI/BINGOS/Sort-Naturally-1.03.tar.gz | tar xz
    mkdir -p lib/Sort && cp Sort-Naturally-1.03/lib/Sort/Naturally.pm lib/Sort/

Without it every run dies instantly with `Can't locate Sort/Naturally.pm`. That is a loud failure and
the good kind -- the same missing module took out all 8 gold jobs in 0 s each rather than producing a
wrong benchmark.

## Why these six genomes

Chosen for the CONTROLS they carry, not for being small.

**NEGATIVE control — `cocsat1` + `bipsor2`.** *Cochliobolus sativus* and *Bipolaris sorokiniana* are
the teleomorph and anamorph of ONE fungus: the same organism under two names, present in starbase as
two genomes. Every call between them must be `SAME_SITE`, and the flank identity must be ~100%.
Measured: **6 SAME_SITE, 2 ONE_SIDED, 0 DIFFERENT_SITE**, `flankPid` 100.000/100.000 on most rows.
A change that produces a `DIFFERENT_SITE` here has invented movement between a genome and itself.

This pair was not chosen by hand -- `flankPid` surfaced it on its first run against the gold bundle,
which is also the evidence that the flank-identity column earns its place.

**POSITIVE control — `fusoxy12_12720`**, the one `RELOCATED` verdict. Thin, and stated as such.

**Conspecific pairs** for the calls to be possible at all: `fuscul2`/`fuscul3` (*F. culmorum*) and
`fusoxy12`/`fusoxy13` (*F. oxysporum*). relocate is presence/PRESENCE and needs a comparable copy;
with only six genomes most captains have none, which is why 14 of 31 come back `NOT_TESTED`.

## Expected output, as of 2026-08-15

`out/mini.relocate.captains.tsv` -- 31 rows, one per captain **including the untested ones**:

| verdict | n |
|---|---|
| NOT_TESTED | 14 |
| FOUND_SAME_SITE | 12 |
| ONE_SIDED_ONLY | 3 |
| RELOCATED | 1 |

**Read this file, not `.stats`.** Re-aggregating `.stats` per captain overstates failure ~1.8x --
row-level unscorable was 25.3% against 14.1% captain-level on Paracoccidioides -- because
resolvability is a property of the TARGET: 42.3% of captains there were unscorable against some
targets and callable against others. Every CHTC harness discarded this file until 2026-08-15.

## What this fixture is NOT

One RELOCATED call is enough to catch a regression and not enough to measure sensitivity. A change
that *increases* recall cannot be demonstrated here. Use the full gold bundle for that.

## Rebuilding

`fixtures/build_goldmini.sh` on the AP, then scp `~/goldmini.tar.gz`. The genomes (237 MB) are
gitignored; only this README, the builder, the captain bed and the assembly map are tracked.
