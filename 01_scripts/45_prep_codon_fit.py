#!/usr/bin/env python3
"""
45_prep_codon_fit.py -- inputs for the IQ-TREE codon-model fits used by 42_sim_study.py.
For each final partition: writes <out>/<part>.clean.fasta (alignment with stop codons /
ambiguity codons masked to '---'; none of the former were present) and <out>/<part>.tree3x.nwk (the real ML tree with
every branch length x3, a starting guess in substitutions per codon; IQ-TREE re-optimises all branch lengths).
Then run, per partition (this is what produced the stored fits):
   iqtree3 -s <part>.clean.fasta -st CODON -te <part>.tree3x.nwk -m MGK+F3X4+I+G4 -T 4 --prefix <part>_mgI
"""
import argparse, collections, importlib.util, json, os, re
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("se", os.path.join(HERE, "41_sim_engine.py")); se = importlib.util.module_from_spec(spec); spec.loader.exec_module(se)
PARTS = {"nsP123": ("02_intermediate/fresco_BROAD/nsP123/nsP123.codon.fasta", "02_intermediate/fresco_BROAD/nsP123/nsP123.treefile"),
         "nsP4": ("02_intermediate/fresco_BROAD/nsP4/nsP4.codon.fasta", "02_intermediate/fresco_BROAD/nsP4/nsP4.treefile"),
         "structural": ("02_intermediate/fresco_STRICT61WHATAROA/structural/structural.codon.fasta", "02_intermediate/fresco_STRICT61WHATAROA/structural/structural.treefile")}


def read_fasta(p):
    d = collections.OrderedDict(); k = None
    for l in open(p):
        l = l.rstrip("\n")
        if l.startswith(">"):
            k = l[1:].split()[0]; d[k] = []
        elif k:
            d[k].append(l.strip())
    return collections.OrderedDict((a, "".join(b).upper()) for a, b in d.items())


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--project", default=os.path.dirname(HERE)); ap.add_argument("--out", required=True)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); summ = {}
    for name, (aln, tree) in PARTS.items():
        seqs = read_fasta(os.path.join(a.project, aln)); L = len(next(iter(seqs.values()))); stops = amb = gaps = 0; clean = {}
        for k, s in seqs.items():
            out = []
            for j in range(0, L, 3):
                c = s[j:j + 3]
                if c == "---": gaps += 1; out.append(c)
                elif set(c) - set("ACGT"): amb += 1; out.append("---")
                elif se.CODON2AA[c] == "*": stops += 1; out.append("---")
                else: out.append(c)
            clean[k] = "".join(out)
        with open(os.path.join(a.out, name + ".clean.fasta"), "w") as fh:
            for k, s in clean.items(): fh.write(">%s\n%s\n" % (k, s))
        txt = open(os.path.join(a.project, tree)).read().strip()
        open(os.path.join(a.out, name + ".tree3x.nwk"), "w").write(re.sub(r":([0-9.eE+-]+)", lambda m: ":%.10g" % (float(m.group(1)) * 3), txt) + "\n")
        nodes = se.parse_newick(txt)
        summ[name] = dict(sequences=len(seqs), codons=L // 3, whole_codon_gaps=gaps, ambiguous_codons_masked=amb, stop_codons_masked=stops,
                          tips_match=set(se.leaf_names(nodes)) == set(seqs), tree_length_per_nt_site=round(sum(n["length"] for n in nodes[1:]), 4))
    print(json.dumps(summ, indent=1)); assert all(v["tips_match"] for v in summ.values())


if __name__ == "__main__":
    main()
