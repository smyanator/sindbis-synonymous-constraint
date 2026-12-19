#!/usr/bin/env python3
"""
29_prep_synplot2_input.py  --  turn one codon alignment + its ML tree into a
                               synplot2 input directory.

satisfy yourself you can explain it before this is used for anything that goes
in the paper. It is mechanical plumbing (file splitting and a tree traversal),
it computes no statistic and makes no scientific choice, but it is not yours
until you have read it.

WHY THIS EXISTS
  synplot2 (Firth 2014, NAR 42:12425-39; github.com/AndrewFirth12/synplot2)
  does not take an alignment file. Its README requires:
    * ONE FASTA file per sequence, all in the working directory, all the same
      length, gaps as '---' in the zero frame, length a multiple of 3
    * a pairs.txt listing sequence pairs "tracing around a phylogenetic tree",
      so that every branch is crossed EXACTLY TWICE
    * file names in pairs.txt matching the FASTA file names exactly, one pair
      per line, separated by a single SPACE (not a tab), no leading or
      trailing whitespace anywhere, and no trailing blank line

  The codon alignments from script 22 already satisfy every sequence-side
  requirement, verified 2026-11-09: lengths 6015/1848/3756 all divisible by 3,
  zero codons containing 1 or 2 gaps, and back-translation integrity 73/73 with
  no mismatches. So no EMBOSS tranalign step is needed; script 22 did that job.

  The remaining piece is pairs.txt, which is what this script builds.

WHAT "TRACING AROUND THE TREE" MEANS, AND WHY IT IS AN EULER TOUR
  An Euler tour of a tree traverses every edge exactly twice, once outward and
  once back. Reading the leaves off in the order that tour meets them gives the
  left-to-right ladder order of the leaves as the tree is drawn. Pairing
  consecutive leaves in that order, and closing the loop from the last back to
  the first, produces exactly n pairs for n leaves, and those n paths together
  cross every branch exactly twice. That is the property synplot2 corrects for.

  Confirmed against Firth's own example: 7 input sequences, and his
  EXAMPLE/Output/synplot_data.txt has exactly 7 rows.

  His README notes there are multiple valid 2-d drawings of one tree, so
  multiple valid pairs files. "Just pick one." This script picks the one given
  by the Newick file's own nesting order, which is deterministic, so the same
  tree always yields the same pairs file.

WHICH TAXON SET TO USE, AND WHY IT IS THE DEREPLICATED ONE
  Run this on the DEREPLICATED codon alignment and its matching tree, i.e. the
  FRESCo inputs (nsP123 65, nsP4 49, structural 63 sequences), NOT the full
  73-sequence script 22 alignment.

  Two reasons. First, Firth's README warns in capitals: "Avoid putting extra
  sequence pairs in the pairs file, or the p-values will be artificially
  inflated!" An exact duplicate adds a pair that contributes no substitutions
  while still adding expected counts. Second, using the same taxon set as the
  FRESCo runs keeps synplot2 and FRESCo directly comparable, which is the whole
  point of running Firth's power calculation against this project's scans.

USAGE
  python3 -I 01_scripts/29_prep_synplot2_input.py \
      --aln  02_intermediate/fresco_STRICT/nsP123/nsP123.codon.fasta \
      --tree 02_intermediate/fresco_STRICT/nsP123/nsP123.treefile \
      --out  02_intermediate/synplot2_STRICT/nsP123

  Then, on the Mac, with synplot2 compiled and on PATH:
      cd 02_intermediate/synplot2_STRICT/nsP123 && synplot2 pairs.txt

  That writes synplot_data.txt and synplot_plot.txt. synplot_plot.txt IS the
  4-column file (codon, obs, exp, stddev) that 28_firth_power_zscore.csh wants
  as synplot_out.plot.
"""

import argparse, os, re, sys


def read_fasta(path):
    """Return [(name, seq)] preserving file order. Name is the first
    whitespace-delimited token of the header."""
    recs, name, chunks = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(chunks)))
                name = line[1:].strip().split()[0] if line[1:].strip() else ""
                chunks = []
            elif line.strip():
                chunks.append(line.strip())
    if name is not None:
        recs.append((name, "".join(chunks)))
    return recs


def newick_leaf_order(path):
    """Leaf names in the order the Newick string nests them, which is the
    ladder order of the drawn tree and therefore the order an Euler tour meets
    them. Strips comments, branch lengths and support values, then takes every
    bare name token left."""
    s = open(path).read().strip()
    s = re.sub(r"\[[^\]]*\]", "", s)          # drop [&&NHX...] style comments
    out, token = [], ""
    for ch in s:
        if ch in "(),;":
            tok = token.strip()
            if tok:
                # a leaf token looks like NAME:branchlen or NAME; an internal
                # node label looks like :branchlen or SUPPORT:branchlen
                nm = tok.split(":", 1)[0].strip()
                if nm and not re.fullmatch(r"[0-9.eE+-]+", nm):
                    out.append(nm)
            token = ""
        else:
            token += ch
    tok = token.strip()
    if tok:
        nm = tok.split(":", 1)[0].strip()
        if nm and not re.fullmatch(r"[0-9.eE+-]+", nm):
            out.append(nm)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--aln", required=True, help="codon alignment FASTA")
    ap.add_argument("--tree", required=True, help="Newick tree over the same names")
    ap.add_argument("--out", required=True, help="output directory to create")
    ap.add_argument("--ext", default=".fasta", help="extension for the per-sequence files")
    a = ap.parse_args()

    recs = read_fasta(a.aln)
    if not recs:
        sys.exit("no sequences read from %s" % a.aln)
    seqs = dict(recs)
    if len(seqs) != len(recs):
        sys.exit("duplicate sequence names in %s" % a.aln)

    lens = sorted({len(s) for s in seqs.values()})
    print("sequences      : %d" % len(seqs))
    print("alignment len  : %s" % lens)
    if len(lens) != 1:
        sys.exit("FAIL ragged lengths; synplot2 needs equal-length sequences")
    L = lens[0]
    if L % 3:
        sys.exit("FAIL alignment length %d is not a multiple of 3" % L)

    # synplot2 requires gaps in whole codons in the zero frame
    bad = 0
    for n, s in seqs.items():
        for k in range(0, L, 3):
            g = s[k:k + 3].count("-")
            if g in (1, 2):
                bad += 1
    print("codons w/ 1-2 gaps: %d  -> %s" % (bad, "OK" if bad == 0 else "FAIL"))
    if bad:
        sys.exit("FAIL gaps are not confined to whole codons; synplot2 will misparse frame")

    order = newick_leaf_order(a.tree)
    print("tree leaves     : %d" % len(order))
    missing = [n for n in order if n not in seqs]
    extra = [n for n in seqs if n not in order]
    if missing or extra:
        sys.exit("FAIL name mismatch; tree-only=%s aln-only=%s" % (missing[:5], extra[:5]))
    if len(order) != len(seqs):
        sys.exit("FAIL tree has %d leaves but alignment has %d sequences" % (len(order), len(seqs)))

    os.makedirs(a.out, exist_ok=True)

    # one FASTA per sequence, 60 nt per line, LF only
    for n in order:
        fn = n + a.ext
        if " " in fn:
            sys.exit("FAIL name %r contains a space; synplot2 forbids it" % n)
        s = seqs[n]
        with open(os.path.join(a.out, fn), "w", newline="\n") as fh:
            fh.write(">%s\n" % n)
            for k in range(0, L, 60):
                fh.write(s[k:k + 60] + "\n")

    # pairs.txt: consecutive leaves in tour order, closing the loop.
    # n pairs for n leaves => every branch crossed exactly twice.
    pairs = [(order[i], order[(i + 1) % len(order)]) for i in range(len(order))]
    with open(os.path.join(a.out, "pairs.txt"), "w", newline="\n") as fh:
        # EVERY line gets a terminating newline, the last one included.
        #
        # BUG FIXED 2026-11-09: this previously omitted the final newline, on a
        # misreading of the README's "no white space at the beginning or end of
        # the line, or at the beginning or end of the file". That clause forbids
        # SPACES and TABS, not the line terminator. Firth's own
        # EXAMPLE/Input/pairs.txt ends with 0x0a and has 7 complete lines for 7
        # sequences.
        #
        # Without the terminator synplot2 never closes the final line and
        # silently drops the last pair: 64 processed instead of 65, 48 instead
        # of 49, 62 instead of 63. That is not cosmetic. The last pair is the
        # one that closes the Euler tour, so without it one branch of the tree
        # is crossed ONCE rather than twice, which breaks the exactly-twice
        # property synplot2 corrects for and biases every expected count.
        #
        # ALWAYS check that "Processing sequence pair" lines == leaf count.
        for x, y in pairs:
            fh.write("%s%s %s%s\n" % (x, a.ext, y, a.ext))

    print()
    print("wrote %d sequence files + pairs.txt -> %s" % (len(order), a.out))
    print("pairs           : %d (equals leaf count, so each branch is crossed twice)" % len(pairs))
    print()
    print("Next, on the Mac with synplot2 compiled and on PATH:")
    print("    cd %s && synplot2 pairs.txt" % a.out)


if __name__ == "__main__":
    main()
