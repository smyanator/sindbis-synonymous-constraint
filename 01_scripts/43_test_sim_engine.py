#!/usr/bin/env python3
"""
43_test_sim_engine.py -- unit tests for 41_sim_engine.py.  Run:  python 43_test_sim_engine.py   (exit code 0 = all pass)
Needs numpy and scipy only.
"""
import importlib.util, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("se", os.path.join(HERE, "41_sim_engine.py"))
se = importlib.util.module_from_spec(spec); spec.loader.exec_module(se)
res = []
def check(name, ok, detail=""):
    res.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name + ("  " + detail if detail else ""))

pi_pos = np.array([[.30,.20,.25,.25],[.28,.22,.22,.28],[.20,.30,.25,.25]])
m = se.CodonModel(pi_pos, 3.0, 0.1, 0.5, ncat=4); Q = m.Q()
check("61 sense codons, no stop codon is a state", len(se.SENSE) == 61 and all(se.CODON2AA[c] != "*" for c in se.SENSE))
check("Q rows sum to 0", np.abs(Q.sum(1)).max() < 1e-12)
check("off-diagonals non-negative", (Q - np.diag(np.diag(Q))).min() >= 0)
check("stationary: pi Q = 0", np.abs(m.pi @ Q).max() < 1e-12)
check("detailed balance (reversible)", np.abs(m.pi[:, None] * Q - (m.pi[:, None] * Q).T).max() < 1e-14)
check("base normalisation = 1 substitution/codon/unit time", abs(-(m.pi * np.diag(Q)).sum() - 1) < 1e-12)
P1, P2 = m.P(0.2), m.P(0.35)
check("P rows sum to 1 and P >= 0", np.abs(P1.sum(1) - 1).max() < 1e-12 and P1.min() >= 0)
check("P(0) = I", np.abs(m.P(0.0) - np.eye(61)).max() < 1e-10)
check("Chapman-Kolmogorov P(.55) = P(.2) P(.35)", np.abs(m.P(0.55) - P1 @ P2).max() < 1e-9)
check("P(large t) -> pi", np.abs(m.P(2000.0) - m.pi[None, :]).max() < 1e-8)
g = se.gamma_category_rates(0.5, 4)
check("gamma category rates: mean 1, increasing", abs(g.mean() - 1) < 1e-12 and np.all(np.diff(g) > 0))

m1 = se.CodonModel(pi_pos, 3.0, 0.1, 0.5, ncat=1)
aa = np.array([se.CODON2AA[c] for c in se.SENSE])
syn = (aa[:, None] == aa[None, :]) & ~np.eye(61, dtype=bool); non = aa[:, None] != aa[None, :]
nodes = se.parse_newick("(A:0.3,B:0.3);"); N = 200_000
st = se.simulate_states(nodes, m1, np.zeros(N, int), np.zeros(N, bool), 1.0, 1.0, 1.0, se.rep_rng(1, "unit", "free"))
Pt = m1.P(0.6)
for lab, mask in (("any", ~np.eye(61, dtype=bool)), ("syn", syn), ("nonsyn", non)):
    e = float((m1.pi[:, None] * Pt * mask).sum()); o = float(np.mean(mask[st["A"], st["B"]])); sd = np.sqrt(e * (1 - e) / N)
    check("empirical = analytic P(%s change), t=0.6" % lab, abs(o - e) < 4.5 * sd, "analytic %.5f empirical %.5f" % (e, o))

tiny = 1e-4
def rate(mod, ss=1.0, sn=1.0, mask=syn):
    return float((mod.pi[:, None] * mod.P(tiny, ss, sn) * mask).sum()) / tiny
check("s_syn=0.3 -> synonymous rate x0.30", abs(rate(m1, .3, 1) / rate(m1) - .3) < 2e-3)
check("s_syn leaves nonsynonymous rate unchanged", abs(rate(m1, .3, 1, non) / rate(m1, 1, 1, non) - 1) < 2e-3)
check("s_non=0.2 -> nonsynonymous rate x0.20", abs(rate(m1, 1, .2, non) / rate(m1, 1, 1, non) - .2) < 2e-3)
check("s_non leaves synonymous rate unchanged", abs(rate(m1, 1, .2) / rate(m1) - 1) < 2e-3)

tn = se.parse_newick("(A:0.05,B:0.05);"); M = 300_000; pl = np.zeros(M, bool); pl[:M // 2] = True
s2 = se.simulate_states(tn, m1, np.zeros(M, int), pl, 0.3, 1.0, 1.0, se.rep_rng(1, "unit", "planted"))
ps = syn[s2["A"], s2["B"]]; r_emp = ps[pl].mean() / ps[~pl].mean()
r_ana = (m1.pi[:, None] * m1.P(0.1, .3, 1.) * syn).sum() / (m1.pi[:, None] * m1.P(0.1, 1., 1.) * syn).sum()
check("simulated planted/free synonymous ratio = analytic", abs(r_emp - r_ana) < 0.03, "emp %.3f ana %.3f" % (r_emp, r_ana))

a = se.simulate_states(nodes, m1, np.zeros(500, int), np.zeros(500, bool), 1, 1, 1.0, se.rep_rng(7, "x", 0))
b = se.simulate_states(nodes, m1, np.zeros(500, int), np.zeros(500, bool), 1, 1, 1.0, se.rep_rng(7, "x", 0))
c = se.simulate_states(nodes, m1, np.zeros(500, int), np.zeros(500, bool), 1, 1, 1.0, se.rep_rng(7, "x", 1))
check("same seed -> identical; different replicate -> different", all((a[k] == b[k]).all() for k in a) and not all((a[k] == c[k]).all() for k in a))
s = se.states_to_strings(a, {"A": np.arange(500) < 10})
check("gap mask -> whole-codon '---'; ACGT elsewhere", s["A"][:30] == "---" * 10 and set(s["B"]) <= set("ACGT") and all(len(v) == 1500 for v in s.values()))
nd = se.parse_newick("((A:0.1,B:0.2)95/100:0.05,C:0.3,D:0.4);")
check("newick: support labels + trifurcating root", se.leaf_names(nd) == ["A", "B", "C", "D"] and len(nd[0]["children"]) == 3 and abs(sum(n["length"] for n in nd) - 1.05) < 1e-12)
cov = np.ones(600, bool); cov[200:230] = False
w = se.choose_windows(se.rep_rng(1, "w"), cov, 15, 6, 10)
check("windows: 6, non-overlapping, avoid uncovered block", len(w) == 6 and all(y - x >= 25 for x, y in zip(w, w[1:])) and all(not (s_ < 230 and s_ + 15 > 200) for s_ in w))

try:
    se.CodonModel(pi_pos, 3.0, 0.1, 0.5, cat_rates=[0.0, 0.5, 1.2, 2.1], cat_probs=[0.1, 0.3, 0.4, 0.2]); ok = False
except AssertionError:
    ok = True
check("category table with mean rate 1.05 is rejected", ok)
mi = se.CodonModel(pi_pos, 3.0, 0.1, 0.5, cat_rates=[0.0, 0.5, 1.0, 2.25], cat_probs=[0.1, 0.3, 0.4, 0.2])
check("rate-0 class: P = identity", np.abs(mi.P(0.8, 1.0, 1.0, 0.0) - np.eye(61)).max() < 1e-10)
nn = se.parse_newick("(A:0.4,B:0.4,C:0.4);"); K = 6000; cat = np.random.default_rng(3).choice(4, size=K, p=mi.cat_probs)
s3 = se.simulate_states(nn, mi, cat, np.zeros(K, bool), 1, 1, 1.0, se.rep_rng(5, "inv"))
same = (s3["A"] == s3["B"]) & (s3["B"] == s3["C"])
check("invariant-class sites identical across taxa; fast class varies", same[cat == 0].all() and (~same[cat == 3]).mean() > 0.5)
tp = se.parse_newick("(((A:0.1,B:0.2):0.05,(C:0.3,D:0.1):0.07):0.02,E:0.4,(F:0.25,G:0.35):0.15);")
nm = {n["name"]: i for i, n in enumerate(tp) if not n["children"]}
pr = se.prune_tree(tp, ["B", "F"]); pm = {n["name"]: i for i, n in enumerate(pr) if not n["children"]}
ok = sorted(pm) == ["A", "C", "D", "E", "G"]
for x in pm:
    for y in pm:
        if x < y:
            ok = ok and abs(se.path_length(tp, nm[x], nm[y]) - se.path_length(pr, pm[x], pm[y])) < 1e-12
check("prune_tree keeps kept-leaf set and all pairwise path lengths", ok)
check("prune_tree leaves no unary internal node", all(len(n["children"]) != 1 for n in pr))
print("\n%d passed, %d failed" % (sum(res), len(res) - sum(res)))
sys.exit(0 if all(res) else 1)
