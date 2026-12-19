#!/usr/bin/env python3
"""
01_validate_dataset.py  --  Sindbis project, Step 1: can this dataset work?

PURPOSE
-------
Step 0 showed the original 20 genomes were too redundant. This script applies
PRE-SPECIFIED pass/fail thresholds to a newly downloaded dataset, so the
decision is made by a rule written in advance, not by looking at the numbers
and deciding afterwards what counts as good enough.

THE THRESHOLDS ARE AT THE TOP OF THE FILE. Read them before you run it.
If you ever change them after seeing results, you must record that in the
lab notebook with your reason. Silently loosening a threshold to make your
data pass is the single most common form of self-deception in science.

WHAT IT MEASURES
----------------
1. Sequence count and length distribution
2. Non-redundant count at several identity thresholds (greedy clustering)
3. Mean pairwise divergence among the non-redundant set
4. Geographic and temporal spread, inferred from FASTA headers

USAGE
-----
    python3 01_validate_dataset.py ../00_raw_data/sindbis_all_YYYYMMDD.fasta
"""

import sys
import re
import random
import itertools
from collections import Counter

# ============================================================================
# PRE-SPECIFIED DECISION THRESHOLDS  -- set 2026-10-10, before any download
# ============================================================================
# Rationale for each is given so you can defend it.

MIN_NONREDUNDANT = 40
# Why 40: FRESCo's published validation examined recovery at 100, 500 and 1000
# sequences, with performance improving as sequences increase. Below ~40
# genuinely distinct genomes, fine-resolution windows will not have power.
# 40 is a floor, not a comfortable number.

MIN_MEAN_DIVERGENCE_PCT = 2.0
# Why 2%: at 0.043% (our Step 0 data) there is nothing to measure. Published
# SINV genotype comparisons report roughly 18% divergence between the European
# and Kyzylagach/XJ-160 lineages, so 2% is a modest floor that still represents
# roughly 50x more signal than the original set.

MIN_DISTINCT_DECADES = 3
# Why: sampling spread over time reduces the chance that the whole set is one
# outbreak lineage.

MIN_DISTINCT_COUNTRIES = 4
# Why: same reasoning, geographic axis.

CLUSTER_THRESHOLD_PCT = 99.0
# Identity at or above which two sequences count as the same for the purpose
# of "non-redundant count". Mirrors a common CD-HIT setting.

SUBSAMPLE_FOR_DIVERGENCE = 60
# Pairwise comparison is O(n^2). Above this many sequences we estimate
# divergence from a random subsample, with a fixed seed for reproducibility.

RANDOM_SEED = 20261010
# Fixed so the result is identical every time you run it. Never leave a
# random process unseeded in an analysis you intend to publish.
# ============================================================================


def read_fasta(path):
    """Parse FASTA into [(header, sequence)]. See 00_inspect_data.py."""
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


def aligned_identity(seq_a, seq_b, aligner):
    """Percent identity from a PROPER GLOBAL ALIGNMENT that allows gaps.

    WHY THIS REPLACED AN EARLIER, BROKEN VERSION (2026-10-10)
    ---------------------------------------------------------
    The first version of this script compared position i of sequence A with
    position i of sequence B directly, with no alignment. That is only valid
    when both sequences start at the same genomic position and contain no
    insertions or deletions relative to each other.

    It is almost never valid. In this dataset two genomes differed in length
    by 85 nt because they start at different points in the genome. Every
    position was therefore offset, and the comparison returned 24.79%
    identity, which is what you get from comparing unrelated DNA at random.
    The script reported "75% divergence" for two isolates of the same virus
    species, which is biologically impossible and should have been caught
    immediately by anyone reading the number.

    The correct aligned value for that same pair is 81.46% identity.

    LESSON: never compare sequences position-by-position unless you aligned
    them first. Sanity-check every number against what is biologically
    possible before you trust it.

    HOW THIS WORKS
    --------------
    Biopython's PairwiseAligner performs global (Needleman-Wunsch) alignment,
    inserting gaps where one sequence has an insertion or deletion relative to
    the other. End gaps are scored at zero so that a sequence missing its 5'
    or 3' terminus is not penalised for incomplete sequencing.

    Identity is then counted only at columns where BOTH sequences have an
    unambiguous base. Gap columns and ambiguity codes are excluded, because a
    gap is neither a match nor a mismatch.

    CAVEAT: pairwise alignment is slower than the naive version, roughly
    O(len_a * len_b). For full genomes this takes a second or two per pair,
    so the script subsamples when there are many sequences.
    """
    alignment = aligner.align(seq_a, seq_b)[0]
    row_a, row_b = alignment[0], alignment[1]
    unambiguous = set('ACGT')
    matches = compared = 0
    for base_a, base_b in zip(row_a, row_b):
        if base_a in unambiguous and base_b in unambiguous:
            compared += 1
            if base_a == base_b:
                matches += 1
    if compared == 0:
        return None
    return 100.0 * matches / compared


def make_aligner():
    """Build the aligner with scoring parameters stated explicitly.

    These values are reported in the Methods section. Never leave scoring
    parameters at library defaults without knowing what they are.
    """
    from Bio import Align
    aligner = Align.PairwiseAligner()
    aligner.mode = 'global'
    aligner.match_score = 1
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -0.5
    aligner.end_gap_score = 0      # free end gaps: see docstring above
    return aligner


def extract_year(header):
    """Pull a plausible 4-digit year (1900-2029) from a FASTA header."""
    years = re.findall(r'(19[0-9]{2}|20[0-2][0-9])', header)
    return int(years[-1]) if years else None


def extract_country_hint(header):
    """Very rough country/region guess from header text.

    This is a HEURISTIC and will miss things. Its only job is to flag the
    obvious case where every sequence came from one place. The authoritative
    source is the metadata CSV you downloaded from NCBI, not the header.
    """
    hints = {
        'sweden': 'Sweden', 'SE_': 'Sweden', 'ockelbo': 'Sweden',
        'finland': 'Finland', 'russia': 'Russia', 'germany': 'Germany',
        'HU_': 'Hungary', 'hungary': 'Hungary', 'italy': 'Italy',
        'slovakia': 'Slovakia', 'israel': 'Israel',
        'south africa': 'South Africa', 'babanki': 'Cameroon',
        'china': 'China', 'XJ-160': 'China', 'xinjiang': 'China',
        'azerbaijan': 'Azerbaijan', 'kyzylagach': 'Azerbaijan',
        'australia': 'Australia', 'whataroa': 'New Zealand',
        'egypt': 'Egypt', 'india': 'India', 'saudi': 'Saudi Arabia',
        'uganda': 'Uganda', 'kenya': 'Kenya',
    }
    low = header.lower()
    found = set()
    for key, country in hints.items():
        if key.lower() in low:
            found.add(country)
    return found


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(1)

    random.seed(RANDOM_SEED)
    global ALIGNER
    ALIGNER = make_aligner()
    path = sys.argv[1]
    records = read_fasta(path)

    print("=" * 74)
    print("STEP 1: DATASET VALIDATION AGAINST PRE-SPECIFIED THRESHOLDS")
    print("=" * 74)
    print("Input: %s" % path)
    print("Random seed: %d (fixed)" % RANDOM_SEED)
    print()
    print("Thresholds set in advance:")
    print("  non-redundant sequences      >= %d" % MIN_NONREDUNDANT)
    print("  mean pairwise divergence     >= %.1f%%" % MIN_MEAN_DIVERGENCE_PCT)
    print("  distinct sampling decades    >= %d" % MIN_DISTINCT_DECADES)
    print("  distinct countries (approx)  >= %d" % MIN_DISTINCT_COUNTRIES)
    print()

    # ---- basic counts ----------------------------------------------------
    print("-" * 74)
    print("A. COUNTS")
    print("-" * 74)
    total = len(records)
    lengths = [len(s) for _, s in records]
    print("Sequences read: %d" % total)
    print("Length: min %d, max %d, mean %.0f"
          % (min(lengths), max(lengths), sum(lengths) / len(lengths)))
    print()

    print("Pairwise identity computed by GLOBAL ALIGNMENT WITH GAPS")
    print("(Biopython PairwiseAligner; match +1, mismatch -1, gap open -5,")
    print("gap extend -0.5, end gaps free). This is slower than an ungapped")
    print("comparison and it is the only version that gives correct answers.")
    print()

    # ---- redundancy ------------------------------------------------------
    print("-" * 74)
    print("B. REDUNDANCY")
    print("-" * 74)
    representatives = []
    for header, seq in records:
        is_new = True
        for _, rep_seq in representatives:
            pct = aligned_identity(seq, rep_seq, ALIGNER)
            if pct is not None and pct >= CLUSTER_THRESHOLD_PCT:
                is_new = False
                break
        if is_new:
            representatives.append((header, seq))
    n_nr = len(representatives)
    print("Non-redundant at >= %.1f%% identity: %d (from %d)"
          % (CLUSTER_THRESHOLD_PCT, n_nr, total))
    print("Redundancy ratio: %.2f sequences per distinct lineage"
          % (total / n_nr if n_nr else 0))
    print()

    # ---- divergence ------------------------------------------------------
    print("-" * 74)
    print("C. DIVERGENCE AMONG NON-REDUNDANT SEQUENCES")
    print("-" * 74)
    pool = representatives
    if len(pool) > SUBSAMPLE_FOR_DIVERGENCE:
        pool = random.sample(pool, SUBSAMPLE_FOR_DIVERGENCE)
        print("(estimated from a random subsample of %d)" % len(pool))
    identities = []
    for (_, seq_a), (_, seq_b) in itertools.combinations(pool, 2):
        pct = aligned_identity(seq_a, seq_b, ALIGNER)
        if pct is not None:
            identities.append(pct)
    if identities:
        identities.sort()
        mean_identity = sum(identities) / len(identities)
        mean_divergence = 100.0 - mean_identity
        print("Pairs compared: %d" % len(identities))
        print("Identity:  min %.3f%%  median %.3f%%  max %.3f%%"
              % (identities[0], identities[len(identities) // 2],
                 identities[-1]))
        print("Mean identity: %.3f%%   ->   mean divergence %.3f%%"
              % (mean_identity, mean_divergence))
        print("Max divergence between any pair: %.3f%%"
              % (100.0 - identities[0]))
    else:
        mean_divergence = 0.0
        print("No comparable pairs.")
    print()

    # ---- spread ----------------------------------------------------------
    print("-" * 74)
    print("D. TEMPORAL AND GEOGRAPHIC SPREAD (from headers; approximate)")
    print("-" * 74)
    years = [y for y in (extract_year(h) for h, _ in records) if y]
    decades = sorted({(y // 10) * 10 for y in years})
    print("Years parsed from headers: %d of %d sequences" % (len(years), total))
    if years:
        print("Range: %d to %d" % (min(years), max(years)))
        print("Decades represented (%d): %s"
              % (len(decades), ", ".join("%ds" % d for d in decades)))
        print("Sequences per decade:")
        for decade, count in sorted(Counter((y // 10) * 10
                                            for y in years).items()):
            bar = "#" * min(count, 50)
            print("    %ds  %3d  %s" % (decade, count, bar))
    countries = set()
    for header, _ in records:
        countries |= extract_country_hint(header)
    print()
    print("Countries/regions detected in headers (%d): %s"
          % (len(countries), ", ".join(sorted(countries)) or "none detected"))
    print("NOTE: this is a keyword heuristic. Use the NCBI metadata CSV as the")
    print("authoritative source for the supplementary table.")
    print()

    # ---- verdict ---------------------------------------------------------
    print("=" * 74)
    print("E. VERDICT AGAINST PRE-SPECIFIED THRESHOLDS")
    print("=" * 74)
    checks = [
        ("Non-redundant sequences", n_nr, MIN_NONREDUNDANT, n_nr >= MIN_NONREDUNDANT, "%d"),
        ("Mean divergence (%)", mean_divergence, MIN_MEAN_DIVERGENCE_PCT,
         mean_divergence >= MIN_MEAN_DIVERGENCE_PCT, "%.3f"),
        ("Distinct decades", len(decades), MIN_DISTINCT_DECADES,
         len(decades) >= MIN_DISTINCT_DECADES, "%d"),
        ("Distinct countries", len(countries), MIN_DISTINCT_COUNTRIES,
         len(countries) >= MIN_DISTINCT_COUNTRIES, "%d"),
    ]
    # SANITY CHECK: catch impossible values before trusting any verdict.
    # Two isolates of the same virus species cannot be 50% divergent.
    if mean_divergence > 40.0:
        print("  !! SANITY CHECK FAILED !!")
        print("  Mean divergence of %.1f%% is not biologically plausible for"
              % mean_divergence)
        print("  isolates of one virus species. Either the file contains")
        print("  sequences from different viruses, or the alignment failed.")
        print("  Investigate before reading anything below.")
        print()

    all_passed = True
    for name, value, threshold, passed, fmt in checks:
        status = "PASS" if passed else "FAIL"
        if not passed:
            all_passed = False
        print(("  [%s]  %-28s observed " + fmt + ", required >= " + fmt)
              % (status, name, value, threshold))
    print()
    if all_passed:
        print("OVERALL: PASS")
        print("This dataset can support the planned analysis. Proceed to")
        print("Step 2 (alignment). Record these numbers in the lab notebook")
        print("and in the Methods section.")
    else:
        print("OVERALL: FAIL")
        print("Do NOT proceed to alignment with this dataset.")
        print("Options, in order of preference:")
        print("  1. Broaden the download (more genotypes, wider date range).")
        print("  2. Add the Sindbis-like viruses (Whataroa, Babanki,")
        print("     Kyzylagach, XJ-160) and analyse at clade level. This is a")
        print("     real change of scope: write the reason in the notebook.")
        print("  3. Change the question to one this data can answer.")
        print()
        print("Do not lower the thresholds. If you believe a threshold was")
        print("wrong, say so in the notebook with your reasoning, dated, and")
        print("accept that a reviewer may ask about it.")
    print("=" * 74)


if __name__ == '__main__':
    main()
