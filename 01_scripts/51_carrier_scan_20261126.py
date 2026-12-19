#!/usr/bin/env python3
"""carrier_scan_20261126.py -- which sequences show a two-parent split at a GARD breakpoint?  (exploratory ranking, written 2026-11-26)
For each breakpoint and each sequence S: window = +-W alignment columns around the breakpoint (A/C/G/T columns only). X = the sequence closest to S
on the left half, Y = closest on the right half (X != Y required). Informative sites = columns where X and Y differ and S, X, Y are all A/C/G/T.
Fisher exact test of [left: S matches X / matches Y] against [right: S matches X / matches Y]. X and Y are chosen from the same data, so p-values
are for RANKING only (not corrected for the number of sequences, 51-67, or for the choice of X and Y).
Input: the RDP5 bundle ZIP (alignments/<part>_final.fasta, hashes checked against the project's final alignments).
Usage: python carrier_scan_20261126.py --bundle-zip RDP5_Windows_Bundle_20261124_v2.zip --out carrier_scan.tsv"""
import argparse, csv, hashlib, zipfile
import numpy as np
from scipy.stats import fisher_exact
ap = argparse.ArgumentParser(); ap.add_argument("--bundle-zip", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--window", type=int, default=500); ap.add_argument("--min-inf", type=int, default=8); ap.add_argument("--top", type=int, default=5)
a = ap.parse_args()
SHA = {"nsP4": "2d1cf85b71d114ad891c4a167b339d776de1cdb0cd20deee2f583b962c703295", "structural": "37b0c18726df764b681dd18c30037c57050d2548c7a0c174c3c2976a9c7816d1",
       "nsP123": "3ee9d275c89717acdb530100a1239729cf336ca7605890397f3d46236c719722"}
# Breakpoints are the positions HyPhy GARD reports (zero-based, the 'breakpoints' field and log), the same convention in every row and in sections 1.5 and 1.10 of the draft:
# real runs: nsP4 1199, structural 3029, nsP123 1418, 1931, 5027; runs without MG779534_1: structural 2967 and 2942 (also without Whataroa); nsP123 (PARTIAL run) 4932 and 2958.
# CONVENTION: a GARD zero-based breakpoint b means the left segment is 1-based columns 1..b+1 (e.g. nsP4 1199 -> segments 1-1200 and 1201-1848, as in the tract limits of section 1.9),
# so the scan splits after 1-based column b+1 (python slice boundary b+1) for every row.
BPS = {"nsP4": [(1199, "real")], "structural": [(3029, "real"), (2967, "without MG779534_1"), (2942, "without MG779534_1 and Whataroa")],
       "nsP123": [(1418, "real"), (1931, "real"), (5027, "real"), (4932, "without MG779534_1 (partial run)"), (2958, "without MG779534_1 (partial run)")]}
z = zipfile.ZipFile(a.bundle_zip); aln = {}
for p, h in SHA.items():
    b = z.read("RDP5_Windows_Bundle/alignments/%s_final.fasta" % p); assert hashlib.sha256(b).hexdigest() == h, p
    d, k = {}, None
    for l in b.decode().splitlines():
        if l.startswith(">"): k = l[1:].split()[0]; d[k] = []
        elif l.strip(): d[k].append(l.strip())
    names = list(d); aln[p] = (names, np.stack([np.array([{"A": 0, "C": 1, "G": 2, "T": 3}.get(c, -1) for c in "".join(d[n]).upper()], dtype=np.int8) for n in names]))
rows = []
for part, bl in BPS.items():
    names, X = aln[part]; L = X.shape[1]
    for bp_hyphy, source in bl:
        bp = bp_hyphy + 1   # split after 1-based column bp_hyphy + 1 (see CONVENTION above)
        lo, hi = max(0, bp - a.window), min(L, bp + a.window); res = []
        for i, n in enumerate(names):
            f = X[i]; cand = []
            for j in range(len(names)):
                if j == i: continue
                okL = (f[lo:bp] >= 0) & (X[j][lo:bp] >= 0); okR = (f[bp:hi] >= 0) & (X[j][bp:hi] >= 0)
                if okL.sum() < 100 or okR.sum() < 100: continue
                cand.append((int(((f[lo:bp] != X[j][lo:bp]) & okL).sum()), int(((f[bp:hi] != X[j][bp:hi]) & okR).sum()), j))
            if len(cand) < 3: continue
            xl = min(cand, key=lambda t: (t[0], t[1]))[2]; yr = min(cand, key=lambda t: (t[1], t[0]))[2]
            if xl == yr: continue
            A, B = X[xl], X[yr]; ok = (f >= 0) & (A >= 0) & (B >= 0) & (A != B); idx = np.arange(L)
            t = lambda m: (int((ok & m).sum()), int(((f == A) & ok & m).sum()), int(((f == B) & ok & m).sum()))
            tl, tr = t((idx >= lo) & (idx < bp)), t((idx >= bp) & (idx < hi))
            if tl[0] < a.min_inf or tr[0] < a.min_inf: continue
            res.append((fisher_exact([[tl[1], tl[2]], [tr[1], tr[2]]])[1], n, names[xl], names[yr], tl, tr))
        res.sort(key=lambda r: r[0])
        for rank, (p, n, x, y, tl, tr) in enumerate(res[:a.top], 1):
            rows.append(dict(partition=part, breakpoint_hyphy_zero_based=bp_hyphy, split_after_column_1based=bp, breakpoint_source=source, rank=rank, sequence=n, left_parent_X=x, right_parent_Y=y,
                             left_informative=tl[0], left_match_X=tl[1], left_match_Y=tl[2], right_informative=tr[0], right_match_X=tr[1], right_match_Y=tr[2], fisher_p="%.1e" % p, n_sequences_tested=len(res)))
with open(a.out, "w", newline="") as fh:
    w = csv.DictWriter(fh, rows[0].keys(), delimiter="\t"); w.writeheader(); w.writerows(rows)
print("wrote", a.out, len(rows), "rows")
