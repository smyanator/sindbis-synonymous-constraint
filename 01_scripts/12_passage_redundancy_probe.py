#!/usr/bin/env python3
"""
12_passage_redundancy_probe.py

A fast diagnostic, not a replacement for the alignment-based metrics.

Question: if the 145 Morley 2015 passage lineages were admitted, how much
genuinely new sequence diversity would they add?

Method: 16-mer Jaccard similarity, the same prescreen 07_scenario_metrics.py
uses to count non-redundant sequences. This is a PROXY for percent identity,
not percent identity. It is used here because a full multiple alignment of 218
near-full-length genomes does not finish inside this shell's time limit, and
because the question being asked is coarse: do these records cluster into one
near-identical blob, or do they spread out?

Report k-mer figures as k-mer figures. Do not put them in a table beside
alignment-derived identities as though they were the same measurement.

Usage
    python3 12_passage_redundancy_probe.py
"""
import re, csv, itertools, os

K = 16
THRESH = 0.99   # the same redundancy threshold as the feasibility gate

def read_fasta(path):
    recs, h, c = [], None, []
    for line in open(path):
        line = line.rstrip("\n")
        if not line.strip(): continue
        if line.startswith(">"):
            if h is not None: recs.append((h, "".join(c)))
            h, c = line[1:], []
        else: c.append(line.strip().upper())
    if h is not None: recs.append((h, "".join(c)))
    return recs

def acc_of(t): return re.split(r"[|\s]", t.strip())[0].split(".")[0]
def kmers(s):  return {s[i:i+K] for i in range(len(s)-K+1)}
def jac(a, b):
    if not a or not b: return 0.0
    return len(a & b) / len(a | b)

strict  = read_fasta("02_intermediate/scenario_STRICT.fasta")
passage = read_fasta("02_intermediate/scenario_PASSAGE_IN.fasta")

refs = list(csv.DictReader(open("03_results/sindbis_genbank_references_20261023.csv")))
morley = {r["accession"] for r in refs if r["title"].startswith("Rate of novel host invasion")}

strict_acc = {acc_of(h) for h, _ in strict}
m_recs = [(acc_of(h), s) for h, s in passage if acc_of(h) in morley]
s_recs = [(acc_of(h), s) for h, s in strict]
print("STRICT sequences: %d" % len(s_recs))
print("passage lineages admitted: %d" % len(m_recs))
assert len(m_recs) == 145

mk = {a: kmers(s) for a, s in m_recs}
sk = {a: kmers(s) for a, s in s_recs}

# 1. how similar are the 145 to each other?
pairs = list(itertools.combinations(sorted(mk), 2))
sims = [jac(mk[a], mk[b]) for a, b in pairs]
sims.sort()
n = len(sims)
print("\n--- similarity WITHIN the 145 passage lineages (%d pairs) ---" % n)
print("  min %.4f   median %.4f   mean %.4f   max %.4f"
      % (sims[0], sims[n//2], sum(sims)/n, sims[-1]))
print("  pairs at or above %.2f k-mer Jaccard: %d of %d (%.1f%%)"
      % (THRESH, sum(1 for x in sims if x >= THRESH), n,
         100.0*sum(1 for x in sims if x >= THRESH)/n))

# 2. greedy non-redundant count among the 145 alone
def greedy_nr(keys, kd, thresh):
    reps = []
    for a in keys:
        if all(jac(kd[a], kd[r]) < thresh for r in reps):
            reps.append(a)
    return reps
nr_m = greedy_nr(sorted(mk), mk, THRESH)
print("\n--- non-redundant count at %.2f ---" % THRESH)
print("  among the 145 passage lineages alone: %d" % len(nr_m))

# 3. how many of the 145 are non-redundant AGAINST the STRICT set
novel = []
for a in sorted(mk):
    if all(jac(mk[a], sk[b]) < THRESH for b in sk):
        novel.append(a)
print("  of the 145, not within %.2f of ANY STRICT sequence: %d" % (THRESH, len(novel)))

# 4. combined greedy non-redundant, STRICT first then passage
allk = dict(sk); allk.update(mk)
order = sorted(sk) + sorted(mk)
nr_all = greedy_nr(order, allk, THRESH)
nr_strict_only = greedy_nr(sorted(sk), sk, THRESH)
print("  STRICT alone, k-mer non-redundant: %d" % len(nr_strict_only))
print("  STRICT + 145 passage, k-mer non-redundant: %d" % len(nr_all))
print("  net new non-redundant sequences contributed by 145 records: %d"
      % (len(nr_all) - len(nr_strict_only)))

# 5. nearest STRICT neighbour of the passage set
best = max(((a, b, jac(mk[a], sk[b])) for a in list(mk)[:1] for b in sk),
           key=lambda t: t[2])
print("\n  example: %s nearest STRICT sequence is %s at k-mer Jaccard %.4f"
      % (best[0], best[1], best[2]))
print("\nNOTE: all figures above are 16-mer Jaccard, a proxy for identity.")
