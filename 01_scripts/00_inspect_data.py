#!/usr/bin/env python3
"""
00_inspect_data.py  --  Sindbis project, Step 0: know your data

PURPOSE
-------
Before choosing a study design you must know how much INDEPENDENT information
your sequence set actually contains. Twenty sequences from one outbreak carry
far less information than twenty sequences from twenty countries, even though
both are "n = 20".

This script answers three questions:
  1. How many sequences are there, and how long are they?
  2. How redundant are they? (pairwise identity between every pair)
  3. How many distinct sequences remain after collapsing near-identical ones?

WHY NO EXTERNAL LIBRARIES
-------------------------
Pure standard-library Python. It runs anywhere, and you can read every line
and explain it. That matters because you have to defend this.

USAGE
-----
    python3 00_inspect_data.py ../00_raw_data/sindbis_genomes_ORIGINAL.fasta
"""

import sys
import itertools
from collections import Counter


def read_fasta(path):
    """Read a FASTA file into a list of (header, sequence) tuples.

    A FASTA file looks like:
        >ID description
        ACGTACGT...
        ACGTACGT...
        >ID2 description
        ...
    So: a line starting with '>' begins a new record; every line after it,
    until the next '>', is part of that record's sequence.
    """
    records = []
    header = None
    chunks = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if header is not None:
                    records.append((header, ''.join(chunks)))
                header = line[1:]
                chunks = []
            else:
                chunks.append(line.upper())
    if header is not None:
        records.append((header, ''.join(chunks)))
    return records


def pairwise_identity(seq_a, seq_b):
    """Percent identity between two sequences of EQUAL length.

    We compare position by position and count matches. Positions where either
    sequence has an ambiguity code (anything that is not A, C, G or T) are
    skipped entirely, because a match or mismatch there is not informative.

    CAVEAT YOU MUST UNDERSTAND AND STATE:
    this is an UNGAPPED comparison. It is only valid when the two sequences
    are the same length and have no insertions or deletions relative to each
    other. For closely related genomes of identical length that is usually
    true, but it is an assumption, not a fact. A real alignment (MAFFT) is
    the rigorous version and comes later in the project.
    """
    unambiguous = set('ACGT')
    matches = 0
    compared = 0
    for base_a, base_b in zip(seq_a, seq_b):
        if base_a in unambiguous and base_b in unambiguous:
            compared += 1
            if base_a == base_b:
                matches += 1
    if compared == 0:
        return None, 0
    return 100.0 * matches / compared, compared


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(1)

    path = sys.argv[1]
    records = read_fasta(path)

    print("=" * 72)
    print("STEP 0: DATA INSPECTION")
    print("=" * 72)
    print("Input file: %s" % path)
    print()

    # ---- Question 1: how many, and how long? ----------------------------
    print("-" * 72)
    print("1. SEQUENCE COUNT AND LENGTHS")
    print("-" * 72)
    print("Number of sequences: %d" % len(records))
    lengths = [len(seq) for _, seq in records]
    print("Length: min %d, max %d, mean %.1f" %
          (min(lengths), max(lengths), sum(lengths) / len(lengths)))
    length_counts = Counter(lengths)
    print("Distinct lengths present:")
    for length, count in sorted(length_counts.items()):
        print("    %6d nt  ->  %d sequence(s)" % (length, count))
    print()

    # Ambiguity check: N's and other non-ACGT characters signal poor-quality
    # sequencing, which matters because they silently shrink your usable data.
    print("Ambiguous (non-ACGT) base content per sequence:")
    for header, seq in records:
        accession = header.split()[0]
        ambiguous = sum(1 for base in seq if base not in 'ACGT')
        flag = "   <-- CHECK" if ambiguous > len(seq) * 0.01 else ""
        print("    %-14s %6d nt, %4d ambiguous (%.3f%%)%s" %
              (accession, len(seq), ambiguous,
               100.0 * ambiguous / len(seq), flag))
    print()

    # ---- Question 2: how redundant? -------------------------------------
    print("-" * 72)
    print("2. PAIRWISE IDENTITY (redundancy check)")
    print("-" * 72)
    print("Comparing only sequences of equal length (ungapped comparison).")
    print()

    # Group by length so we only compare like with like.
    by_length = {}
    for header, seq in records:
        by_length.setdefault(len(seq), []).append((header.split()[0], seq))

    all_identities = []
    for length, group in sorted(by_length.items()):
        if len(group) < 2:
            print("  Length %d: only %d sequence, no pairs to compare."
                  % (length, len(group)))
            continue
        identities = []
        for (id_a, seq_a), (id_b, seq_b) in itertools.combinations(group, 2):
            pct, compared = pairwise_identity(seq_a, seq_b)
            if pct is not None:
                identities.append((pct, id_a, id_b))
                all_identities.append(pct)
        identities.sort()
        print("  Length %d nt  (%d sequences, %d pairs)"
              % (length, len(group), len(identities)))
        print("    identity: min %.3f%%, median %.3f%%, max %.3f%%"
              % (identities[0][0],
                 identities[len(identities) // 2][0],
                 identities[-1][0]))
        print("    most divergent pair:  %s vs %s  (%.3f%%)"
              % (identities[0][1], identities[0][2], identities[0][0]))
        print("    most similar pair:    %s vs %s  (%.3f%%)"
              % (identities[-1][1], identities[-1][2], identities[-1][0]))
        print()

    # ---- Question 3: how many are effectively distinct? ------------------
    print("-" * 72)
    print("3. EFFECTIVE SAMPLE SIZE AT DIFFERENT IDENTITY THRESHOLDS")
    print("-" * 72)
    print("Greedy clustering: walk through sequences in order; a sequence")
    print("joins an existing cluster if it is at least THRESHOLD%% identical")
    print("to that cluster's representative, otherwise it starts a new one.")
    print("This is the same idea CD-HIT uses, simplified.")
    print()

    for threshold in (99.9, 99.5, 99.0, 98.0, 95.0, 90.0):
        for length, group in sorted(by_length.items()):
            if len(group) < 2:
                continue
            representatives = []
            for seq_id, seq in group:
                joined = False
                for rep_id, rep_seq in representatives:
                    pct, _ = pairwise_identity(seq, rep_seq)
                    if pct is not None and pct >= threshold:
                        joined = True
                        break
                if not joined:
                    representatives.append((seq_id, seq))
            print("  >= %5.1f%% identity  ->  %2d cluster(s) among the %d "
                  "sequences of length %d"
                  % (threshold, len(representatives), len(group), length))
    print()

    # ---- Verdict ---------------------------------------------------------
    print("=" * 72)
    print("WHAT THIS MEANS FOR THE STUDY DESIGN")
    print("=" * 72)
    if all_identities:
        median_identity = sorted(all_identities)[len(all_identities) // 2]
        print("Median pairwise identity across comparable pairs: %.3f%%"
              % median_identity)
        divergence = 100.0 - median_identity
        print("That is roughly %.3f%% divergence." % divergence)
        print()
        if divergence < 2.0:
            print("VERDICT: this set is highly redundant.")
            print("A codon-model method such as FRESCo estimates synonymous")
            print("substitution rates from observed substitutions. If there")
            print("are almost no substitutions between your sequences, there")
            print("is nothing for the model to estimate from. You cannot")
            print("measure a rate of change in a set that has barely changed.")
            print()
            print("This does NOT mean the project is dead. It means the")
            print("genome-wide synonymous-constraint design is the wrong")
            print("design for THIS data, and you need either (a) more")
            print("divergent sequences, or (b) a question that this data can")
            print("actually answer.")
        else:
            print("VERDICT: there is measurable divergence here. Proceed to")
            print("a proper alignment and re-check with gaps handled.")
    print()
    print("NEXT STEP: do not design anything until you have read the numbers")
    print("above and can say out loud what they mean.")
    print("=" * 72)


if __name__ == '__main__':
    main()
