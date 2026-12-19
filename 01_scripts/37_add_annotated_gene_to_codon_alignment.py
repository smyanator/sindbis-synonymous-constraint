#!/usr/bin/env python3
"""
37_add_annotated_gene_to_codon_alignment.py -- add ONE sequence to an existing codon alignment,
using that sequence's own annotated CDS coordinates, and keep everything in frame.

WHY THIS EXISTS (2026-11-10)
  Decision D10: add Whataroa virus (NC_016961.1) to the STRUCTURAL partition; leave Aura out.
  Script 22 finds a gene with a 30-nt probe taken from the SINV reference. For Whataroa that
  probe landed at the wrong place (anchor 19/30, 15.3% amino-acid identity), which is why the
  outgroups were dropped from structural (BROADENING_RESULT.md section 3). The fix is to use
  the outgroup's OWN GenBank annotation: NC_016961.1 structural polyprotein, CDS 7526..11266
  (1-based, inclusive), 1246 aa plus stop.

WHAT IT DOES, STEP BY STEP
  1. Cuts the CDS out of the genome by the coordinates you pass, then CHECKS it: starts with ATG,
     length divisible by 3, ends in a stop codon, no internal stop, and (with --expect-aa) the
     expected protein length. It exits if any check fails.
  2. Translates the existing codon alignment row by row into a protein alignment (gap codon '---'
     becomes '-').
  3. MAFFT --add puts the new protein into that protein alignment. The existing columns are not
     re-aligned. MAFFT may insert new all-gap columns for the old sequences.
  4. CHECKS that removing the new row and all-gap columns gives back the original protein
     alignment exactly. It exits if not.
  5. Builds the new codon alignment: old sequences keep their original codons (gap columns added as
     '---'); the new sequence is back-translated from its own CDS codons.
  6. CHECKS the result: every row length divisible by 3, no row has an internal stop, and translating
     every row reproduces the new protein alignment exactly.
  7. Writes the codon alignment, and a column map (new codon column -> original codon column or
     'inserted') so any position, such as the TF frameshift codons, can be traced.

WHAT IT DOES NOT DO
  It does not run any analysis. It does not read synplot2 output.

USAGE (from the project root; needs mafft on PATH)
  python3 -I 01_scripts/37_add_annotated_gene_to_codon_alignment.py \
      --alignment 02_intermediate/codon_aln_STRICT61/structural.codon.aln.fasta \
      --genome 00_raw_data/whataroa_20261104.fasta --name NC_016961.1 \
      --cds-start 7526 --cds-end 11266 --expect-aa 1246 \
      --out 02_intermediate/codon_aln_STRICT61_WHATAROA \
      | tee 05_logs/37_whataroa_structural_20261110.txt
"""
import argparse
import os
import subprocess
import sys

from Bio import SeqIO
from Bio.Seq import Seq


def fail(msg):
    sys.exit("FAIL: " + msg)


def translate_codon_row(row):
    prot = []
    for i in range(0, len(row), 3):
        c = row[i:i + 3]
        if c == "---":
            prot.append("-")
        elif "-" in c:
            fail(f"partial gap codon {c!r} at codon {i // 3 + 1}")
        else:
            prot.append(str(Seq(c).translate()))
    return "".join(prot)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--alignment", required=True, help="existing codon alignment (FASTA, in frame)")
    ap.add_argument("--genome", required=True, help="FASTA with the genome of the new sequence")
    ap.add_argument("--name", required=True, help="name for the new row, e.g. NC_016961.1")
    ap.add_argument("--cds-start", type=int, required=True, help="1-based first nt of the CDS")
    ap.add_argument("--cds-end", type=int, required=True, help="1-based last nt of the CDS, stop codon included")
    ap.add_argument("--expect-aa", type=int, default=None, help="expected protein length, stop excluded")
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    # 1. the new CDS, with checks
    g = list(SeqIO.parse(a.genome, "fasta"))
    if len(g) != 1:
        fail(f"{a.genome} has {len(g)} records, expected 1")
    cds = str(g[0].seq).upper()[a.cds_start - 1:a.cds_end]
    print(f"genome {g[0].id}: {len(g[0].seq)} nt; CDS {a.cds_start}..{a.cds_end} = {len(cds)} nt")
    if len(cds) % 3:
        fail("CDS length not divisible by 3")
    prot = str(Seq(cds).translate())
    if cds[:3] != "ATG":
        fail(f"CDS starts with {cds[:3]}, not ATG")
    if prot[-1] != "*":
        fail("CDS does not end in a stop codon")
    if "*" in prot[:-1]:
        fail(f"internal stop at residue {prot.index('*') + 1}")
    cds_nostop, prot = cds[:-3], prot[:-1]
    if a.expect_aa is not None and len(prot) != a.expect_aa:
        fail(f"protein is {len(prot)} aa, expected {a.expect_aa}")
    print(f"CDS checks passed: ATG start, stop codon {cds[-3:]}, no internal stop, {len(prot)} aa")

    # 2. existing alignment -> protein alignment
    old = {r.id: str(r.seq).upper() for r in SeqIO.parse(a.alignment, "fasta")}
    if a.name in old:
        fail(f"{a.name} is already in the alignment")
    ncol = {len(s) for s in old.values()}
    if len(ncol) != 1 or list(ncol)[0] % 3:
        fail(f"alignment rows are not one length divisible by 3: {ncol}")
    old_prot = {n: translate_codon_row(s) for n, s in old.items()}
    n_orig_cols = len(next(iter(old_prot.values())))
    print(f"existing alignment: {len(old)} sequences, {n_orig_cols} codon columns")
    # MAFFT silently drops columns that are gap in every sequence. After removing sequences from an
    # alignment such columns can exist, so strip them HERE, say so, and keep the original numbering
    # for the column map. (In the 71-sequence structural set these are columns used only by the two
    # frameshifted sequences that were removed.)
    used = [i for i in range(n_orig_cols) if any(p[i] != "-" for p in old_prot.values())]
    if len(used) != n_orig_cols:
        dropped = [i + 1 for i in range(n_orig_cols) if i not in set(used)]
        print(f"stripped {len(dropped)} all-gap codon column(s) before MAFFT (original numbering): {dropped}")
        old_prot = {n: "".join(p[i] for i in used) for n, p in old_prot.items()}
        old = {n: "".join(s[i * 3:i * 3 + 3] for i in used) for n, s in old.items()}
    n_old_cols = len(used)

    # 3. MAFFT --add (does not re-align the existing columns)
    old_aln = f"{a.out}/old_protein.aln.fasta"
    new_seq = f"{a.out}/new_protein.fasta"
    with open(old_aln, "w") as fh:
        for n, s in old_prot.items():
            fh.write(f">{n}\n{s}\n")
    with open(new_seq, "w") as fh:
        fh.write(f">{a.name}\n{prot}\n")
    added = f"{a.out}/protein_with_new.aln.fasta"
    with open(added, "w") as fh:
        res = subprocess.run(["mafft", "--thread", str(a.threads), "--add", new_seq, old_aln],
                             stdout=fh, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        fail("mafft failed:\n" + res.stderr[-600:])
    new_prot = {r.id: str(r.seq).upper().replace(".", "-") for r in SeqIO.parse(added, "fasta")}
    if a.name not in new_prot:
        fail(f"{a.name} missing from MAFFT output")

    # 4. check the old alignment came back unchanged
    keep = [i for i in range(len(new_prot[a.name]))
            if any(new_prot[n][i] != "-" for n in old)]            # columns used by at least one old sequence
    inserted = [i for i in range(len(new_prot[a.name])) if i not in set(keep)]
    for n in old:
        if "".join(new_prot[n][i] for i in keep) != old_prot[n]:
            fail(f"MAFFT changed the existing alignment for {n}")
    # columns the old sequences use must keep the original order and number
    if len(keep) != n_old_cols:
        # an original all-gap column (possible after dereplication) would disappear; handle explicitly
        fail(f"existing alignment had {n_old_cols} columns but {len(keep)} are non-gap after MAFFT; "
             "an all-gap column exists in the input")
    print(f"MAFFT --add: new alignment has {len(new_prot[a.name])} columns; {len(inserted)} inserted for the new sequence; "
          "existing alignment verified unchanged")

    # 5. build the new codon alignment
    cod_iter = [cds_nostop[i:i + 3] for i in range(0, len(cds_nostop), 3)]
    new_row, k = [], 0
    for ch in new_prot[a.name]:
        if ch == "-":
            new_row.append("---")
        else:
            c = cod_iter[k]; k += 1
            if str(Seq(c).translate()) != ch:
                fail(f"back-translation mismatch at residue {k}")
            new_row.append(c)
    if k != len(cod_iter):
        fail(f"used {k} of {len(cod_iter)} codons of the new sequence")
    out = {}
    keep_set = set(keep)
    keep_pos = {col: j for j, col in enumerate(keep)}
    for n, s in old.items():
        row = []
        for col in range(len(new_prot[a.name])):
            row.append(s[keep_pos[col] * 3:keep_pos[col] * 3 + 3] if col in keep_set else "---")
        out[n] = "".join(row)
    out[a.name] = "".join(new_row)

    # 6. final checks
    L = {len(s) for s in out.values()}
    if len(L) != 1 or list(L)[0] % 3:
        fail("final rows not equal length divisible by 3")
    for n, s in out.items():
        p = translate_codon_row(s)
        if "*" in p:
            fail(f"{n} has an internal stop at codon {p.index('*') + 1}")
        if p != new_prot[n]:
            fail(f"{n}: translation does not reproduce the protein alignment")
    print(f"final codon alignment: {len(out)} sequences x {list(L)[0] // 3} codon columns; all rows in frame, no internal stops, "
          "translation reproduces the protein alignment")

    path = f"{a.out}/structural.codon.aln.fasta"
    with open(path, "w") as fh:
        for n, s in out.items():
            fh.write(f">{n}\n{s}\n")
    with open(f"{a.out}/column_map.tsv", "w") as fh:
        fh.write("new_codon_column\toriginal_codon_column\n")
        for col in range(len(new_prot[a.name])):
            fh.write(f"{col + 1}\t{used[keep_pos[col]] + 1 if col in keep_set else 'inserted'}\n")
    print(f"wrote {path} and {a.out}/column_map.tsv")
    ident = sum(1 for i in range(len(new_prot[a.name])) if new_prot[a.name][i] != "-" and
                new_prot.get("NC_001547.1", "")[i:i + 1] == new_prot[a.name][i])
    if "NC_001547.1" in new_prot:
        ref_len = len(old_prot["NC_001547.1"].replace("-", ""))
        print(f"{a.name} vs NC_001547.1: {ident} identical columns of {ref_len} reference residues "
              f"({ident / ref_len * 100:.1f}%; compare 78.8% from the pairwise BLOSUM62 alignment)")


if __name__ == "__main__":
    main()
