#!/usr/bin/env python3
"""
35_nt_level_recombination_check.py -- is the structural MaxChi2 hit an alignment artifact?

WHY THIS EXISTS (2026-11-10)
  The codon alignment of the 73 STRICT structural sequences gave MaxChi2 = 689.1
  (p = 0.0199) at alignment nt ~3286, and 86.7 once OM179803.1 and MG679378.1 were
  removed. GenBank shows both carry the SAME single 61-nt deletion near structural
  codon 1093. It shifts the frame, so a codon-aware aligner cannot place the sequence
  downstream of it. This script tests whether the hit is just that: it aligns the
  structural region at NUCLEOTIDE level (not codon-aware), where a 61-nt gap is
  allowed, and reruns the project's own screen (script 33) with and without the two.

WHAT IT DOES, STEP BY STEP
  1. Reads where each sequence's structural ORF starts from
     02_intermediate/codon_aln_BROAD/gene_extraction_report.tsv (column start_found,
     1-based; the same anchors that built the codon alignments), keeps gene == structural.
  2. Cuts that start plus REGION_LEN nt out of each GENOME in scenario_STRICT.fasta BY
     POSITION, not by ORF. That matters: an ORF-based cut stops at the premature stop codon
     and would throw away the downstream bases of the two frameshifted genomes.
  3. Aligns with MAFFT --auto.
  4. Runs 01_scripts/33_recombination_screen.py twice: all sequences, and with --drop
     sequences removed. Same permutation settings and seed both times.

WHAT IT DOES NOT DO
  It does not read any synplot2 output, so nothing here touches the blinded observed column.
  It does not prove the absence of recombination: one alignment, one seed, and script 33 is
  an in-house Phi_w + MaxChi2, not PhiPack or RDP5 (planned separately).

USAGE (from the project root; needs mafft on PATH)
  python3 -I 01_scripts/35_nt_level_recombination_check.py \
      --drop OM179803.1 --drop MG679378.1 | tee 05_logs/35_nt_level_recombination_20261110.txt

OUTPUTS
  02_intermediate/nt_level_structural/   unaligned region, MAFFT alignment, the alignment minus --drop
  03_results/recombination/nt_level_20261110/screen_all/ and screen_minus_drop/   script 33 outputs
"""
import argparse
import csv
import os
import re
import subprocess
import sys

REPORT = "02_intermediate/codon_aln_BROAD/gene_extraction_report.tsv"
GENOMES = "02_intermediate/scenario_STRICT.fasta"
OUT_INT = "02_intermediate/nt_level_structural"
OUT_RES = "03_results/recombination/nt_level_20261110"


def read_fasta(path):
    """Return {first-word-of-header: sequence} (upper-case, no whitespace)."""
    seqs, name, buf = {}, None, []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                seqs[name] = "".join(buf).upper()
            name, buf = line[1:].split()[0], []
        elif line.strip():
            buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf).upper()
    return seqs


def write_fasta(path, records):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n{seq}\n")


def run_screen(aln, out_dir, perms, chi2_perms, seed):
    """Run script 33 on one alignment and return its printed summary lines."""
    cmd = [sys.executable, "-I", "01_scripts/33_recombination_screen.py", "--out", out_dir,
           "--perms", str(perms), "--chi2-perms", str(chi2_perms), "--seed", str(seed), aln]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        sys.exit(f"script 33 failed on {aln}:\n{res.stderr[-800:]}")
    keep = [l.strip() for l in res.stdout.splitlines()
            if re.search(r"informative|Phi_w|Max chi2|VERDICT", l)]
    return keep


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--drop", action="append", default=[], help="accession to remove in the second run (repeatable)")
    ap.add_argument("--region-len", type=int, default=3800, help="nt to cut from the structural ORF start")
    ap.add_argument("--perms", type=int, default=1000)
    ap.add_argument("--chi2-perms", type=int, default=200)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args()

    os.makedirs(OUT_INT, exist_ok=True)
    os.makedirs(OUT_RES, exist_ok=True)

    # 1. structural ORF starts, one per sequence that the codon-alignment build kept
    starts = {}
    with open(REPORT) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["gene"] == "structural" and row["kept"] == "yes":
                starts[row["sequence"]] = int(row["start_found"])
    genomes = read_fasta(GENOMES)
    # keep only genomes that are in STRICT (the report also lists the outgroups, which were dropped for structural)
    names = [n for n in genomes if n in starts]
    print(f"structural ORF starts found for {len(names)} of {len(genomes)} STRICT genomes")

    # 2. cut by POSITION from the genome, not by ORF
    region, short = [], []
    for n in names:
        s = starts[n] - 1
        seq = genomes[n][s:s + a.region_len]
        region.append((n, seq))
        if len(seq) < a.region_len - 100:
            short.append((n, len(seq)))
    print(f"region lengths: min {min(len(s) for _, s in region)} max {max(len(s) for _, s in region)}")
    if short:
        print("WARNING: shorter than expected (genome ends early):", short)
    unaligned = f"{OUT_INT}/structural_region_unaligned.fasta"
    write_fasta(unaligned, region)

    # 3. nucleotide-level alignment (no codon constraint, so a 61-nt gap is allowed)
    aln = f"{OUT_INT}/structural_nt.aln.fasta"
    with open(aln, "w") as fh:
        res = subprocess.run(["mafft", "--auto", "--thread", str(a.threads), unaligned],
                             stdout=fh, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        sys.exit("mafft failed:\n" + res.stderr[-800:])
    aligned = read_fasta(aln)
    print(f"MAFFT: {len(aligned)} sequences, alignment length {len(next(iter(aligned.values())))}")

    # report internal gap runs of the dropped sequences: this is where the 61-nt deletion shows up
    for d in a.drop:
        if d not in aligned:
            print(f"NOTE: {d} not in the alignment"); continue
        s, runs, st = aligned[d], [], None
        for i, c in enumerate(s):
            if c == "-" and st is None:
                st = i
            if c != "-" and st is not None:
                if i - st >= 10:
                    runs.append((st + 1, i - st))
                st = None
        print(f"{d}: internal gap runs >=10 nt (alignment column, length) = {runs}")

    aln_drop = f"{OUT_INT}/structural_nt_minus_drop.aln.fasta"
    write_fasta(aln_drop, [(n, s) for n, s in aligned.items() if n not in set(a.drop)])

    # 4. the project's own screen, same settings both times
    for label, path in (("all", aln), ("minus_drop", aln_drop)):
        print(f"\n=== script 33 on structural nucleotide alignment: {label} ({sum(1 for l in open(path) if l.startswith('>'))} sequences)")
        for line in run_screen(path, f"{OUT_RES}/screen_{label}", a.perms, a.chi2_perms, a.seed):
            print("  " + line[:220])
    print("\nCompare: codon-alignment result stored in 03_results/recombination/ was MaxChi2 689.1, p = 0.0199 (73 sequences).")


if __name__ == "__main__":
    main()
