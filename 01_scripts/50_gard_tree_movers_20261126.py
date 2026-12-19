#!/usr/bin/env python3
"""50_gard_tree_movers_20261126.py -- which taxa move between the trees of adjacent GARD segments?  (written 2026-11-26)
GARD stores one tree per segment of its best model (breakpointData[k]['tree'], ['bps']). For each pair of ADJACENT segments the two trees are
turned into patristic distance matrices, each divided by its own median, and the Spearman correlation of the upper triangles is computed.
For every taxon t the correlation is recomputed WITHOUT t; the gain (correlation without t minus correlation with all taxa) says how much
that one taxon contributes to the disagreement between the two trees. Taxa with the largest gain are the best candidates for carrying the breakpoint.
Descriptive ranking only: no p-value, and a clade that moves together shows up weakly. Positive controls: MG779534_1 at its known breakpoints.
Usage: python 50_gard_tree_movers_20261126.py --project P --out OUT_DIR"""
import argparse, csv, json, os
import numpy as np
from scipy.stats import spearmanr

def parse_newick(s):
    s = s.strip().rstrip(";"); pos = 0; nodes = []   # nodes: [parent, length, name]
    def read_name():
        nonlocal pos; st = pos
        while pos < len(s) and s[pos] not in ",():;": pos += 1
        return s[st:pos]
    def read_len():
        nonlocal pos
        if pos < len(s) and s[pos] == ":":
            pos += 1; st = pos
            while pos < len(s) and s[pos] not in ",();": pos += 1
            return float(s[st:pos])
        return 0.0
    def node(parent):
        nonlocal pos
        idx = len(nodes); nodes.append([parent, 0.0, ""])
        if s[pos] == "(":
            pos += 1
            while True:
                node(idx)
                if s[pos] == ",": pos += 1; continue
                if s[pos] == ")": pos += 1; break
                raise ValueError("bad newick near %d" % pos)
            nodes[idx][2] = read_name()
        else:
            nodes[idx][2] = read_name()
        nodes[idx][1] = read_len(); return idx
    node(-1); return nodes

def leaf_distances(newick):
    nodes = parse_newick(newick); has_child = {n[0] for n in nodes if n[0] >= 0}
    leaves = [i for i in range(len(nodes)) if i not in has_child]
    names = [nodes[i][2] for i in leaves]
    def path(i):
        p, d = [], 0.0
        while i >= 0: p.append((i, d)); d += nodes[i][1]; i = nodes[i][0]
        return dict(p)
    paths = [path(i) for i in leaves]; n = len(leaves); D = np.zeros((n, n))
    for a in range(n):
        for b in range(a + 1, n):
            pa, pb = paths[a], paths[b]
            # lowest common ancestor = first node on b's path (from leaf upward) that is on a's path
            for node_id, db in sorted(pb.items(), key=lambda kv: kv[1]):
                if node_id in pa: D[a, b] = D[b, a] = pa[node_id] + db; break
    return names, D

def compare(namesA, DA, namesB, DB):
    order = [n for n in namesA if n in set(namesB)]; ia = [namesA.index(n) for n in order]; ib = [namesB.index(n) for n in order]
    A = DA[np.ix_(ia, ia)]; B = DB[np.ix_(ib, ib)]; iu = np.triu_indices(len(order), 1)
    a = A[iu] / np.median(A[iu]); b = B[iu] / np.median(B[iu])
    base = spearmanr(a, b)[0]; gains = []
    for t in range(len(order)):
        keep = np.array([k for k in range(len(order)) if k != t]); Ak = A[np.ix_(keep, keep)]; Bk = B[np.ix_(keep, keep)]; iuk = np.triu_indices(len(keep), 1)
        gains.append(spearmanr(Ak[iuk] / np.median(Ak[iuk]), Bk[iuk] / np.median(Bk[iuk]))[0] - base)
    return order, base, np.array(gains)

def group_gain(order, A, B, idx):
    keep = np.array([k for k in range(len(order)) if k not in set(idx)]); iu = np.triu_indices(len(order), 1); iuk = np.triu_indices(len(keep), 1)
    Ak = A[np.ix_(keep, keep)]; Bk = B[np.ix_(keep, keep)]
    full = spearmanr(A[iu] / np.median(A[iu]), B[iu] / np.median(B[iu]))[0]
    return spearmanr(Ak[iuk] / np.median(Ak[iuk]), Bk[iuk] / np.median(Bk[iuk]))[0] - full

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--project", required=True); ap.add_argument("--out", required=True); ap.add_argument("--top", type=int, default=4); ap.add_argument("--clade", default="OL943983_1,OL943984_1,OL943985_1,OL943986_1"); ap.add_argument("--n-random", type=int, default=2000)
    a = ap.parse_args(); P = a.project; R = P + "/03_results/recombination/"; os.makedirs(a.out, exist_ok=True)
    RUNS = [("nsP4 real", R + "gard_final_20261122_095218/gard_nsP4.json"), ("structural real", R + "gard_final_20261122_095218/gard_structural.json"),
            ("nsP123 real", R + "gard_final_20261122_095218/gard_nsP123.json"),
            ("nsP4 without MG779534_1", R + "h7_check_20261125/gard_nsP4_noMG779534.json"), ("structural without MG779534_1", R + "h7_check_20261125/gard_structural_noMG779534.json"),
            ("structural without MG779534_1 and Whataroa", R + "followups_20261125/gard_structural_noMG779534_noWhataroa.json"),
            ("nsP123 without MG779534_1 (PARTIAL run)", R + "followups_20261125/gard_nsP123_noMG779534_PARTIAL_3bp.json")]
    rows = []; crow = []; clade = [x for x in a.clade.split(",") if x]; rng = np.random.default_rng(20261126)
    for label, fn in RUNS:
        j = json.load(open(fn)); bd = j["breakpointData"]; ks = sorted(bd, key=int)
        segs = [(tuple(bd[k]["bps"][0]), bd[k]["tree"]) for k in ks]
        assert all("tree" in bd[k] and "bps" in bd[k] for k in ks), "unexpected GARD JSON layout in " + fn
        trees = [leaf_distances(t) for _, t in segs]
        for s in range(len(segs) - 1):
            order, base, gains = compare(trees[s][0], trees[s][1], trees[s + 1][0], trees[s + 1][1])
            rk = np.argsort(-gains)
            ordr = [n for n in trees[s][0] if n in set(trees[s + 1][0])]; ia = [trees[s][0].index(n) for n in ordr]; ib = [trees[s + 1][0].index(n) for n in ordr]
            AA = trees[s][1][np.ix_(ia, ia)]; BB = trees[s + 1][1][np.ix_(ib, ib)]
            present = [c for c in clade if c in ordr]
            if len(present) >= 3:   # the group is the clade members that are in this alignment (the structural and nsP4 alignments are de-replicated)
                obs = group_gain(ordr, AA, BB, [ordr.index(c) for c in present])
                null = np.array([group_gain(ordr, AA, BB, list(rng.choice(len(ordr), len(present), replace=False))) for _ in range(a.n_random)])
                crow.append(dict(run=label, left_segment="%d-%d" % segs[s][0], right_segment="%d-%d" % segs[s + 1][0], group="+".join(present), gain_removing_group="%.4f" % obs,
                                 random_sets_median="%.4f" % np.median(null), random_sets_95th="%.4f" % np.percentile(null, 95), random_sets_max="%.4f" % null.max(), fraction_random_sets_at_least_as_large="%.4f" % ((1 + (null >= obs).sum()) / (1 + len(null)))))
            boundary = segs[s][0][1]   # last 1-based column of the left segment (= HyPhy zero-based breakpoint + 1)
            for r, t in enumerate(rk[:a.top], 1):
                rows.append(dict(run=label, left_segment="%d-%d" % segs[s][0], right_segment="%d-%d" % segs[s + 1][0], split_after_column_1based=boundary, n_taxa=len(order),
                                 spearman_all_taxa="%.3f" % base, rank=r, taxon=order[t], gain_when_removed="%.3f" % gains[t], median_gain_all_taxa="%.4f" % np.median(gains)))
    with open(os.path.join(a.out, "gard_tree_movers.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, rows[0].keys(), delimiter="\t"); w.writeheader(); w.writerows(rows)
    if crow:
        with open(os.path.join(a.out, "gard_tree_clade_check.tsv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, crow[0].keys(), delimiter="\t"); w.writeheader(); w.writerows(crow)
        print("\nCLADE CHECK (clade members %s removed together; %d random sets of the same size as the null)" % ("+".join(clade), a.n_random))
        for r in crow: print("  %-44s %-22s [%s] gain %s | random sets: median %s, 95th %s, max %s | fraction >= observed %s" % (r["run"], r["left_segment"] + " vs " + r["right_segment"], str(r["group"].count("+") + 1), r["gain_removing_group"], r["random_sets_median"], r["random_sets_95th"], r["random_sets_max"], r["fraction_random_sets_at_least_as_large"]))
    last = None
    for r in rows:
        key = (r["run"], r["left_segment"])
        if key != last: print("== %s | segments %s vs %s | taxa %s | Spearman(all) %s | median gain %s" % (r["run"], r["left_segment"], r["right_segment"], r["n_taxa"], r["spearman_all_taxa"], r["median_gain_all_taxa"])); last = key
        print("     %d %-12s gain %s" % (int(r["rank"]), r["taxon"], r["gain_when_removed"]))
if __name__ == "__main__": main()
