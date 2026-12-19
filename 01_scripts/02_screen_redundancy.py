#!/usr/bin/env python3
"""
02_screen_redundancy.py  --  fast redundancy screen by k-mer sketching

WHY THIS SCRIPT EXISTS
----------------------
`01_validate_dataset.py` compares sequences by full global alignment. That is
the accurate method, and on 20 sequences it ran in seconds. On 232 sequences
it timed out, and the arithmetic shows why:

    pairs            = 232 * 231 / 2            = 26,796
    cells per pair   = 11,700 * 11,700          = 136,890,000
    total cells      = 26,796 * 136,890,000     = 3.67e15

Global alignment is O(L^2) per pair and there are O(n^2) pairs, so the whole
job is O(n^2 * L^2). Multiplying sequence count by 11.6 multiplied the work by
141. That is what quadratic scaling does to you, and recognising it before you
hit "run" is a core skill.

THE STANDARD SOLUTION: K-MER SKETCHING
--------------------------------------
Instead of aligning, represent each genome as the SET of short substrings
(k-mers) it contains, then measure how much two sets overlap. This is the idea
behind Mash and sourmash, the tools the field actually uses for exactly this
job.

    Jaccard similarity  J(A,B) = |A and B| / |A or B|

Two near-identical genomes share almost all their k-mers, so J is near 1. Two
divergent genomes share far fewer, so J drops sharply. Crucially, set
intersection does not care about position, so insertions and deletions do not
wreck it the way they wrecked the naive position-by-position comparison.

Cost: building each set is O(L). Comparing two sets is roughly O(set size).
The whole job becomes tractable in seconds rather than days.

WHAT YOU GIVE UP, AND WHY THAT IS FINE HERE
-------------------------------------------
Jaccard similarity is NOT percent identity. It is a monotonic proxy: higher
Jaccard means more similar, but you cannot report "J = 0.80" as "80% identity"
in a paper. It is correct for SCREENING (which sequences are near-duplicates)
and wrong for REPORTING divergence.

So this script does the screen, and then runs TRUE pairwise alignment on a
small subsample of the non-redundant representatives to report real identity.
Right tool, right job, limitations stated.

A note on k: with k = 16 there are 4^16 = ~4.3 billion possible k-mers and a
genome holds only ~11,700 of them, so chance sharing between unrelated
sequences is negligible. Too small a k and everything looks similar; too large
and sequencing error dominates. 16 is a reasonable middle for viral genomes.

USAGE
-----
    python3 02_screen_redundancy.py ../00_raw_data/sindbis_all_20261010.fasta
    python3 02_screen_redundancy.py <fasta> --metadata ../00_raw_data/sindbis_metadata_20261010.csv
"""

import sys
import csv
import random
import itertools
from collections import Counter

# ---- pre-specified parameters (unchanged from 01_validate_dataset.py) ------
KMER_SIZE = 16
JACCARD_CLUSTER_THRESHOLD = 0.90   # at/above this, treat as the same lineage
MIN_NONREDUNDANT = 40
MIN_MEAN_DIVERGENCE_PCT = 2.0
MIN_DISTINCT_DECADES = 3
MIN_DISTINCT_COUNTRIES = 4
ALIGN_SUBSAMPLE = 12               # true alignments are expensive; sample this many
RANDOM_SEED = 20261010
# ---------------------------------------------------------------------------


def read_fasta(path):
    records, header, chunks = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if header is not None:
                    records.append((header, ''.join(chunks)))
                header, chunks = line[1:], []
            else:
                chunks.append(line.upper())
    if header is not None:
        records.append((header, ''.join(chunks)))
    return records


def kmer_set(seq, k=KMER_SIZE):
    """All distinct k-mers in seq, skipping any containing ambiguity codes."""
    unambiguous = set('ACGT')
    kmers = set()
    for i in range(len(seq) - k + 1):
        chunk = seq[i:i + k]
        if all(base in unambiguous for base in chunk):
            kmers.add(chunk)
    return kmers


def jaccard(set_a, set_b):
    if not set_a or not set_b:
        return 0.0
    intersection = len(set_a & set_b)
    union = len(set_a) + len(set_b) - intersection
    return intersection / union if union else 0.0


def true_identity(seq_a, seq_b):
    """Real percent identity by global alignment. Slow; use sparingly."""
    from Bio import Align
    aligner = Align.PairwiseAligner()
    aligner.mode = 'global'
    aligner.match_score = 1
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -0.5
    aligner.end_gap_score = 0
    alignment = aligner.align(seq_a, seq_b)[0]
    unambiguous = set('ACGT')
    matches = compared = 0
    for base_a, base_b in zip(alignment[0], alignment[1]):
        if base_a in unambiguous and base_b in unambiguous:
            compared += 1
            if base_a == base_b:
                matches += 1
    return 100.0 * matches / compared if compared else None


def load_metadata(path):
    """Read the NCBI metadata CSV. This is the AUTHORITATIVE source for
    country and date, not the FASTA headers."""
    rows = {}
    with open(path, newline='') as fh:
        for row in csv.DictReader(fh):
            acc = (row.get('Accession') or '').strip()
            if acc:
                rows[acc] = row
    return rows


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    if not args:
        print(__doc__)
        sys.exit(1)
    fasta_path = args[0]
    meta_path = None
    if '--metadata' in sys.argv:
        meta_path = sys.argv[sys.argv.index('--metadata') + 1]

    random.seed(RANDOM_SEED)
    records = read_fasta(fasta_path)

    print("=" * 74)
    print("REDUNDANCY SCREEN BY K-MER SKETCHING")
    print("=" * 74)
    print("Input: %s" % fasta_path)
    print("k = %d, Jaccard cluster threshold = %.2f, seed = %d"
          % (KMER_SIZE, JACCARD_CLUSTER_THRESHOLD, RANDOM_SEED))
    print("Sequences: %d" % len(records))
    print()

    print("Building k-mer sets ...")
    sketches = []
    for header, seq in records:
        sketches.append((header.split()[0], seq, kmer_set(seq)))
    sizes = [len(s) for _, _, s in sketches]
    print("  done. k-mers per genome: min %d, median %d, max %d"
          % (min(sizes), sorted(sizes)[len(sizes) // 2], max(sizes)))
    print()

    # ---- greedy clustering on Jaccard --------------------------------------
    print("-" * 74)
    print("A. CLUSTERING")
    print("-" * 74)
    clusters = []   # list of [rep_index, [member accessions]]
    for acc, seq, sk in sketches:
        placed = False
        for cluster in clusters:
            if jaccard(sk, cluster['sketch']) >= JACCARD_CLUSTER_THRESHOLD:
                cluster['members'].append(acc)
                placed = True
                break
        if not placed:
            clusters.append({'acc': acc, 'seq': seq, 'sketch': sk,
                             'members': [acc]})
    n_nr = len(clusters)
    print("Non-redundant lineages at Jaccard >= %.2f: %d (from %d sequences)"
          % (JACCARD_CLUSTER_THRESHOLD, n_nr, len(records)))
    print()
    print("Cluster sizes (largest first):")
    for cluster in sorted(clusters, key=lambda c: -len(c['members']))[:15]:
        print("    %-14s %3d member(s)" % (cluster['acc'],
                                           len(cluster['members'])))
    if n_nr > 15:
        print("    ... and %d more clusters" % (n_nr - 15))
    print()

    # ---- true divergence on a subsample ------------------------------------
    print("-" * 74)
    print("B. TRUE PERCENT IDENTITY (global alignment, subsampled)")
    print("-" * 74)
    pool = clusters if len(clusters) <= ALIGN_SUBSAMPLE else \
        random.sample(clusters, ALIGN_SUBSAMPLE)
    print("Aligning %d cluster representatives -> %d pairs."
          % (len(pool), len(pool) * (len(pool) - 1) // 2))
    print("(Jaccard is a screen; THESE are the numbers you report.)")
    identities = []
    for a, b in itertools.combinations(pool, 2):
        pct = true_identity(a['seq'], b['seq'])
        if pct is not None:
            identities.append(pct)
    if identities:
        identities.sort()
        mean_identity = sum(identities) / len(identities)
        mean_divergence = 100.0 - mean_identity
        print("  identity: min %.3f%%  median %.3f%%  max %.3f%%"
              % (identities[0], identities[len(identities) // 2],
                 identities[-1]))
        print("  mean identity %.3f%%  ->  mean divergence %.3f%%"
              % (mean_identity, mean_divergence))
        print("  max divergence between any pair: %.3f%%"
              % (100.0 - identities[0]))
    else:
        mean_divergence = 0.0
        print("  no pairs compared")
    print()

    # ---- spread from METADATA (authoritative) ------------------------------
    print("-" * 74)
    print("C. TEMPORAL AND GEOGRAPHIC SPREAD")
    print("-" * 74)
    decades, countries, hosts = set(), set(), Counter()
    years = []
    if meta_path:
        meta_all = load_metadata(meta_path)
        # BUG FIX 2026-10-10: previously this iterated the ENTIRE metadata CSV,
        # so running the script on a FILTERED fasta still reported spread
        # statistics for every record in the CSV. Restrict to the accessions
        # actually present in the fasta being screened.
        present = {acc.split('.')[0] for acc, _, _ in sketches}
        meta = {a: r for a, r in meta_all.items() if a.split('.')[0] in present}
        print("Source: metadata CSV (authoritative)")
        print("  rows in CSV: %d; matched to sequences in this fasta: %d"
              % (len(meta_all), len(meta)))
        if len(meta) < len(sketches):
            print("  WARNING: %d sequence(s) had no metadata row."
                  % (len(sketches) - len(meta)))
        for acc, row in meta.items():
            date = (row.get('Collection_Date') or '').strip()
            if len(date) >= 4 and date[:4].isdigit():
                year = int(date[:4])
                years.append(year)
                decades.add((year // 10) * 10)
            country = (row.get('Country') or '').strip()
            if country:
                countries.add(country.split(':')[0].strip())
            host = (row.get('Host') or '').strip()
            if host:
                hosts[host] += 1
    else:
        print("No --metadata given; spread checks skipped.")
    if years:
        print("Years: %d of %d records have a date" % (len(years), len(meta)))
        print("Range: %d to %d" % (min(years), max(years)))
        print("Decades (%d): %s" % (len(decades),
                                    ", ".join("%ds" % d for d in sorted(decades))))
        print("Sequences per decade:")
        for decade, count in sorted(Counter((y // 10) * 10 for y in years).items()):
            print("    %ds  %3d  %s" % (decade, count, "#" * min(count, 50)))
        print()
        print("Countries (%d): %s" % (len(countries), ", ".join(sorted(countries))))
        print()
        print("Hosts:")
        for host, count in hosts.most_common(10):
            print("    %-28s %3d" % (host, count))
    print()

    # ---- verdict -----------------------------------------------------------
    print("=" * 74)
    print("D. VERDICT AGAINST PRE-SPECIFIED THRESHOLDS")
    print("=" * 74)
    if mean_divergence > 40.0:
        print("  !! SANITY CHECK FAILED: %.1f%% divergence is not plausible"
              % mean_divergence)
        print()
    checks = [
        ("Non-redundant lineages", n_nr, MIN_NONREDUNDANT, "%d"),
        ("Mean divergence (%)", mean_divergence, MIN_MEAN_DIVERGENCE_PCT, "%.3f"),
        ("Distinct decades", len(decades), MIN_DISTINCT_DECADES, "%d"),
        ("Distinct countries", len(countries), MIN_DISTINCT_COUNTRIES, "%d"),
    ]
    all_passed = True
    for name, value, threshold, fmt in checks:
        passed = value >= threshold
        all_passed = all_passed and passed
        print(("  [%s]  %-26s observed " + fmt + ", required >= " + fmt)
              % ("PASS" if passed else "FAIL", name, value, threshold))
    print()
    print("OVERALL: %s" % ("PASS" if all_passed else "FAIL"))
    if all_passed:
        print("Dataset supports the planned analysis. Proceed to alignment.")
    else:
        print("Do not proceed. See options in STEP1_DOWNLOAD_INSTRUCTIONS.md.")
    print("=" * 74)


if __name__ == '__main__':
    main()
