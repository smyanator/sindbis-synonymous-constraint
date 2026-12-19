#!/usr/bin/env python3
"""
15_verify_orfs_and_tf.py - verify reference ORF coordinates and locate the TF overlap.

WHY THIS EXISTS
  Both analysis plans require the ORF coordinates used by script 14 (60-7613 and 7662-11396)
  to be checked against the reference record before the first real run. NCBI is not reachable
  from this machine, so this script checks them against the reference SEQUENCE instead, which
  is the stronger check anyway: it confirms start codon, codon alignment, reading frame, and
  that a stop codon sits immediately after each range.

  It also locates the -1 ribosomal frameshift site that produces the TF protein
  (Firth AE, Chung BY, Fleeton MN, Atkins JF. Virol J 2008;5:108. doi:10.1186/1743-422X-5-108),
  so the TF overlap can be used as a PRE-SPECIFIED POSITIVE CONTROL for synonymous-constraint
  detection. Rationale: TF is a known, strongly constrained overlapping frame. If a method
  cannot recover TF in this alignment, a null result on smaller RNA structures carries no
  information. The converse does NOT hold: TF is ~29 codons and the candidate hairpins are
  6-13 codons, so detecting TF does not establish power at hairpin scale.

CONVENTION NOTE
  The ranges below are CODING ONLY and EXCLUDE the terminal stop codon. A GenBank CDS
  normally INCLUDES it, so the NCBI record for MF459683 will read 60..7616 and 7662..11399.
  State this in the methods or it reads as an off-by-three error.

USAGE
  python3 -I 01_scripts/15_verify_orfs_and_tf.py \
    --seq 02_intermediate/kutchko2018_SINV_seq.txt
"""
import argparse, sys

STOPS = {"TAA", "TAG", "TGA"}
# Coordinates under test. Change only with a dated LAB_NOTEBOOK.md entry.
NSP_ORF        = (60, 7613)
STRUCTURAL_ORF = (7662, 11396)
OPAL_CODON     = 5763          # readthrough codon in the nsP frame
SLIPPERY       = "TTTTTTA"     # UUUUUUA, the -1 frameshift motif

def codon(seq, i):
    """Return the 3 nt codon starting at 1-based position i."""
    return seq[i - 1:i + 2]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seq", required=True, help="reference sequence, plain text, one record")
    a = ap.parse_args()

    seq = open(a.seq).read().strip().upper().replace("\n", "")
    print("=" * 74)
    print("ORF AND TF VERIFICATION AGAINST THE REFERENCE SEQUENCE")
    print("=" * 74)
    print(f"Input: {a.seq}")
    print(f"Length: {len(seq)} nt")

    ok = True

    print("\n--- A. ORF coordinate checks (coding only, stop excluded) ---")
    for name, (s, e) in (("nsP", NSP_ORF), ("structural", STRUCTURAL_ORF)):
        span = e - s + 1
        start_c, last_c, next_c = codon(seq, s), codon(seq, e - 2), codon(seq, e + 1)
        aligned = span % 3 == 0
        checks = [
            ("start codon is ATG",            start_c == "ATG",      start_c),
            ("span divisible by 3",           aligned,               f"{span} nt = {span/3:.2f} codons"),
            ("last in-range codon not a stop", last_c not in STOPS,  last_c),
            ("stop codon immediately after",  next_c in STOPS,       f"{next_c} at {e+1}..{e+3}"),
        ]
        print(f"\n  {name} ORF {s}-{e}")
        for label, passed, detail in checks:
            print(f"    [{'PASS' if passed else 'FAIL'}] {label}: {detail}")
            ok &= passed

    print("\n--- B. Opal readthrough codon ---")
    oc, in_frame = codon(seq, OPAL_CODON), (OPAL_CODON - NSP_ORF[0]) % 3 == 0
    print(f"    [{'PASS' if oc == 'TGA' and in_frame else 'FAIL'}] codon at {OPAL_CODON} is {oc}, "
          f"in nsP frame: {in_frame}")
    ok &= (oc == "TGA" and in_frame)

    print("\n--- C. TF frameshift site and overlap extent ---")
    S = STRUCTURAL_ORF[0]
    hits = []
    i = seq.find(SLIPPERY)
    while i != -1:
        p = i + 1
        if S <= p <= STRUCTURAL_ORF[1]:
            hits.append(p)
        i = seq.find(SLIPPERY, i + 1)

    if len(hits) != 1:
        print(f"    [FAIL] expected exactly one {SLIPPERY} inside the structural ORF, found {len(hits)}: {hits}")
        ok = False
    else:
        p = hits[0]
        print(f"    [PASS] single slippery {SLIPPERY} at {p}..{p+6}")
        print(f"           context: {seq[p-8:p-1]}.{seq[p-1:p+6]}.{seq[p+6:p+13]}")
        # The -1 frame sits at residue class 2 relative to the structural ORF start.
        j, n = p, 0
        while j + 2 <= len(seq):
            c = codon(seq, j)
            if c in STOPS:
                break
            n += 1
            j += 3
        c0 = (p - 3 - S) // 3 + 1          # structural-ORF codon index at the shift
        c1 = (j - S) // 3 + 1
        print(f"           -1 frame from {p}: {n} sense codons, stop {codon(seq,j)} at {j}..{j+2}")
        print(f"           TF overlap, genome nt:              {p}..{j+2}  ({j+2-p+1} nt)")
        print(f"           TF overlap, structural ORF codons:  ~{c0}..{c1}")
        print(f"           NOTE: Firth (email, 3 Nov 2026) states 27 codons for SINV; this")
        print(f"                 script counts {n} from the heptamer. The difference is a")
        print(f"                 counting convention and is not yet resolved. Do not quote")
        print(f"                 either number as settled until he confirms which he used.")

    print("\n" + "=" * 74)
    print("OVERALL:", "PASS" if ok else "FAIL")
    print("=" * 74)
    return 0 if ok else 1

if __name__ == "__main__":
    sys.exit(main())
