#!/usr/bin/env python3
"""
04_build_tree.py  --  align the field isolates and build a tree

WHY WE ARE BUILDING A TREE AT ALL
---------------------------------
Not to look at the tree. To measure ONE number: TOTAL TREE LENGTH, the sum of
all branch lengths, in substitutions per site.

That number is what determines whether FRESCo can work. FRESCo asks, for each
window, whether the synonymous substitution rate is lower than the gene-wide
average. To detect a rate difference you need substitutions to have actually
happened somewhere on the tree. Total tree length is a direct measure of how
much evolutionary change your data contains.

Counting sequences is the wrong instinct. 87 near-identical sequences carry
less information than 10 divergent ones. Tree length measures the thing that
matters; sequence count only correlates with it.

WHAT THIS SCRIPT DOES
---------------------
  1. Multiple sequence alignment with FAMSA (via pyfamsa).
  2. Distance matrix from the alignment.
  3. Neighbour-joining tree.
  4. Reports total tree length, mean root-to-tip distance, and the longest and
     shortest branches.

THREE LIMITATIONS YOU MUST BE ABLE TO STATE
-------------------------------------------
  1. This is NEIGHBOUR-JOINING on a distance matrix, not MAXIMUM LIKELIHOOD.
     NJ is fast and gives usable branch lengths, but it does not model
     substitution processes properly and it is not what FRESCo expects as
     input. For the final analysis you need an ML tree from IQ-TREE with a
     model chosen by ModelFinder. This script answers "is there enough signal
     to bother?", not "here is my final tree".

  2. The distance used here is a simple identity-based distance, which
     SATURATES. When sequences are very divergent, multiple substitutions hit
     the same site and you only ever see one, so observed distance
     underestimates true distance. Real phylogenetics applies a substitution
     model correction (Jukes-Cantor, K2P, GTR) for exactly this reason. So the
     tree length reported here is a LOWER BOUND on the truth.

  3. FAMSA is a fast progressive aligner. It is good, but a whole-genome viral
     alignment should be inspected by eye before anything is concluded from
     it, and ideally compared against MAFFT.

Because of 2, if this script says you have enough signal, you have enough. If
it says you are marginal, the ML answer may be better. It cannot tell you that
you have LESS signal than you really do.

USAGE
-----
    python3 04_build_tree.py ../02_intermediate/sindbis_field_isolates.fasta \\
                             ../02_intermediate/
"""

import sys
import os
from collections import Counter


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


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)
    fasta_in, outdir = sys.argv[1], sys.argv[2]
    os.makedirs(outdir, exist_ok=True)

    from pyfamsa import Aligner, Sequence
    from Bio import AlignIO, Phylo
    from Bio.Align import MultipleSeqAlignment
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor

    records = read_fasta(fasta_in)
    print("=" * 74)
    print("ALIGNMENT AND TREE")
    print("=" * 74)
    print("Input: %s  (%d sequences)" % (fasta_in, len(records)))
    print()

    # ---- 1. align -------------------------------------------------------
    print("-" * 74)
    print("1. MULTIPLE SEQUENCE ALIGNMENT (FAMSA)")
    print("-" * 74)
    seqs = [Sequence(h.split()[0].encode(), s.encode()) for h, s in records]
    aligner = Aligner(guide_tree="upgma")
    msa = aligner.align(seqs)
    aln_len = len(msa[0].sequence)
    print("Aligned length: %d columns" % aln_len)
    print("Ungapped input lengths: %d to %d"
          % (min(len(s) for _, s in records), max(len(s) for _, s in records)))
    print("Gap columns added: %d"
          % (aln_len - max(len(s) for _, s in records)))
    print()

    aln_path = os.path.join(outdir, "field_isolates_aligned.fasta")
    with open(aln_path, 'w') as out:
        for seq in msa:
            out.write(">%s\n" % seq.id.decode())
            text = seq.sequence.decode()
            for i in range(0, len(text), 60):
                out.write(text[i:i + 60] + "\n")
    print("Alignment written: %s" % aln_path)
    print()

    # ---- alignment quality: how gappy is it? -----------------------------
    print("-" * 74)
    print("2. ALIGNMENT QUALITY CHECK")
    print("-" * 74)
    columns_gap_frac = []
    rows = [s.sequence.decode() for s in msa]
    n_rows = len(rows)
    for i in range(aln_len):
        gaps = sum(1 for r in rows if r[i] == '-')
        columns_gap_frac.append(gaps / n_rows)
    well_covered = sum(1 for g in columns_gap_frac if g <= 0.2)
    half_gapped = sum(1 for g in columns_gap_frac if g > 0.5)
    print("Columns with <=20%% gaps (well covered): %d (%.1f%%)"
          % (well_covered, 100.0 * well_covered / aln_len))
    print("Columns with >50%% gaps (suspect):       %d (%.1f%%)"
          % (half_gapped, 100.0 * half_gapped / aln_len))
    if half_gapped > aln_len * 0.15:
        print("WARNING: a large fraction of columns are mostly gaps. That")
        print("usually means sequences of very different length or a poor")
        print("alignment. INSPECT IT BY EYE before trusting the tree.")
    print()

    # ---- 3. distances and tree ------------------------------------------
    print("-" * 74)
    print("3. DISTANCE MATRIX AND NEIGHBOUR-JOINING TREE")
    print("-" * 74)
    bio_aln = MultipleSeqAlignment([
        SeqRecord(Seq(s.sequence.decode()), id=s.id.decode(), description="")
        for s in msa
    ])
    print("Computing identity distances ...")
    calculator = DistanceCalculator('identity')
    dm = calculator.get_distance(bio_aln)
    print("Building NJ tree ...")
    constructor = DistanceTreeConstructor()
    tree = constructor.nj(dm)
    tree.root_at_midpoint()

    tree_path = os.path.join(outdir, "field_isolates_nj.newick")
    Phylo.write(tree, tree_path, "newick")
    print("Tree written: %s" % tree_path)
    print()

    # ---- 4. THE NUMBER WE CAME FOR --------------------------------------
    print("=" * 74)
    print("4. TREE LENGTH  --  the quantity that decides FRESCo's feasibility")
    print("=" * 74)
    branch_lengths = [c.branch_length for c in tree.find_clades()
                      if c.branch_length is not None]
    total_length = sum(branch_lengths)
    terminals = tree.get_terminals()
    root_to_tip = [tree.distance(tree.root, t) for t in terminals]

    print("Tips (sequences):              %d" % len(terminals))
    print("Branches with a length:        %d" % len(branch_lengths))
    print()
    print("TOTAL TREE LENGTH:             %.4f substitutions/site" % total_length)
    print("Mean root-to-tip distance:     %.4f" % (sum(root_to_tip) / len(root_to_tip)))
    print("Max root-to-tip distance:      %.4f" % max(root_to_tip))
    print("Longest single branch:         %.4f" % max(branch_lengths))
    print("Median branch length:          %.6f"
          % sorted(branch_lengths)[len(branch_lengths) // 2])
    negative = [b for b in branch_lengths if b < 0]
    if negative:
        print()
        print("NOTE: %d branches have NEGATIVE length. This is a known artifact"
              % len(negative))
        print("of neighbour-joining on distance matrices that do not perfectly")
        print("fit a tree. It is not a bug in the data. An ML method does not")
        print("produce negative branches. Another reason the final tree must")
        print("come from IQ-TREE.")
    print()
    print("INTERPRETATION GUIDE (rule of thumb, state it as such)")
    print("  < 0.1   very little change; codon models will struggle")
    print("  0.1-1   workable, improving with more taxa")
    print("  > 1     substantial signal")
    print()
    print("Remember limitation 2 in the docstring: identity distance saturates,")
    print("so this total is a LOWER BOUND on true divergence.")
    print("=" * 74)


if __name__ == '__main__':
    main()
