#!/usr/bin/env python3
"""
07_scenario_metrics.py  --  measure one scenario, identically to every other

Runs align -> distance -> NJ tree on one scenario FASTA and reports the
metrics that decide feasibility. Every scenario is measured with the SAME
code and the SAME parameters, so differences between scenarios come from the
DATA, not from the method. That is the whole point of a sensitivity analysis:
hold the method fixed, vary the judgement call, see what moves.

Appends one row to a shared TSV so the scenarios can be compared side by side.

USAGE
    python3 07_scenario_metrics.py ../02_intermediate/scenario_STRICT.fasta \\
                                   ../03_results/scenario_comparison.tsv
"""

import sys
import os
import itertools


def read_fasta(path):
    records, header, chunks = [], None, []
    for line in open(path):
        line = line.rstrip('\n')
        if not line.strip():
            continue
        if line.startswith('>'):
            if header is not None:
                records.append((header, ''.join(chunks)))
            header, chunks = line[1:], []
        else:
            chunks.append(line.strip().upper())
    if header is not None:
        records.append((header, ''.join(chunks)))
    return records


def kmer_set(seq, k=16):
    ok = set('ACGT')
    return {seq[i:i + k] for i in range(len(seq) - k + 1)
            if all(b in ok for b in seq[i:i + k])}


def jaccard(a, b):
    if not a or not b:
        return 0.0
    inter = len(a & b)
    return inter / (len(a) + len(b) - inter)


def main():
    fasta_in, tsv_out = sys.argv[1], sys.argv[2]
    name = os.path.basename(fasta_in).replace('scenario_', '').replace('.fasta', '')

    from pyfamsa import Aligner, Sequence
    from Bio.Align import MultipleSeqAlignment
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    from Bio.Phylo.TreeConstruction import DistanceCalculator, DistanceTreeConstructor

    records = read_fasta(fasta_in)
    n = len(records)

    # non-redundant count (same threshold as script 02)
    sketches = [(h.split()[0], kmer_set(s)) for h, s in records]
    reps = []
    for acc, sk in sketches:
        if not any(jaccard(sk, rsk) >= 0.90 for _, rsk in reps):
            reps.append((acc, sk))
    n_nr = len(reps)

    # align
    msa = Aligner(guide_tree="upgma").align(
        [Sequence(h.split()[0].encode(), s.encode()) for h, s in records])
    aln_len = len(msa[0].sequence)
    rows = [s.sequence.decode() for s in msa]
    gapfrac = [sum(1 for r in rows if r[i] == '-') / len(rows)
               for i in range(aln_len)]
    well_covered = 100.0 * sum(1 for g in gapfrac if g <= 0.2) / aln_len

    # tree
    bio = MultipleSeqAlignment([
        SeqRecord(Seq(s.sequence.decode()), id=s.id.decode(), description="")
        for s in msa])
    dm = DistanceCalculator('identity').get_distance(bio)
    tree = DistanceTreeConstructor().nj(dm)
    tree.root_at_midpoint()
    bl = [c.branch_length for c in tree.find_clades()
          if c.branch_length is not None]
    total_len = sum(bl)
    tips = tree.get_terminals()
    r2t = [tree.distance(tree.root, t) for t in tips]

    # divergence among distance-matrix entries (upper triangle)
    dists = [dm[i, j] for i, j in itertools.combinations(range(len(dm.names)), 2)]
    mean_div = 100.0 * sum(dists) / len(dists)
    max_div = 100.0 * max(dists)

    header = ("scenario\tn_seqs\tn_nonredundant\taln_len\tpct_well_covered"
              "\ttree_length\tmean_root_to_tip\tmax_root_to_tip"
              "\tmean_divergence_pct\tmax_divergence_pct\n")
    line = ("%s\t%d\t%d\t%d\t%.1f\t%.4f\t%.4f\t%.4f\t%.3f\t%.3f\n"
            % (name, n, n_nr, aln_len, well_covered, total_len,
               sum(r2t) / len(r2t), max(r2t), mean_div, max_div))

    os.makedirs(os.path.dirname(tsv_out), exist_ok=True)
    if not os.path.exists(tsv_out):
        open(tsv_out, 'w').write(header)
    open(tsv_out, 'a').write(line)

    print("%-12s n=%-4d nr=%-4d tree_length=%.4f  mean_div=%.2f%%  max_div=%.2f%%"
          % (name, n, n_nr, total_len, mean_div, max_div))


if __name__ == '__main__':
    main()
