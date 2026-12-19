from Bio import AlignIO
import itertools, statistics

for g in ["nsP123","nsP4","structural"]:
    a = AlignIO.read(f"02_intermediate/codon_aln_STRICT/{g}.pep.aln.fasta","fasta")
    ids=[]
    for x,y in itertools.combinations(a,2):
        m=n=0
        for p,q in zip(str(x.seq), str(y.seq)):
            if p not in "-X*" and q not in "-X*":
                n+=1; m+=(p==q)
        if n: ids.append(100*m/n)

    print(g, "pairs", len(ids), "| min %.1f median %.1f max %.1f | frac<65%%: %.3f | frac<75%%: %.3f"% (min(ids), statistics.median(ids), max(ids), sum(i<65 for i in ids)/len(ids), sum(i<75 for i in ids)/len(ids)))
