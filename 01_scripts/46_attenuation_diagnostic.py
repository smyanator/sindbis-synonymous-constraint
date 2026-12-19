#!/usr/bin/env python3
"""
46_attenuation_diagnostic.py -- why does a planted synonymous constraint look weaker in synplot2's obs/exp than the rate that was planted?
Simulates alignments with 42_sim_study.py's engine and compares, for the tour-neighbour pairs synplot2 uses,
the TRUE ratio of exactly-synonymous codon differences inside planted windows vs elsewhere, split by the branch-length distance between the pair.
Usage: python 46_attenuation_diagnostic.py --config <sim_config.json> --out <tsv> [--reps 16]
"""
import argparse, importlib.util, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("ss", os.path.join(HERE, "42_sim_study.py")); ss = importlib.util.module_from_spec(spec); spec.loader.exec_module(ss)
se = ss.se
ap = argparse.ArgumentParser(); ap.add_argument("--config", required=True); ap.add_argument("--out", required=True); ap.add_argument("--reps", type=int, default=16)
ap.add_argument("--split", type=float, default=0.3, help="path length (substitutions/codon) separating 'short' from 'long' pairs")
a = ap.parse_args(); cfg = os.path.abspath(a.config)
aa = np.array([se.CODON2AA[c] for c in se.SENSE]); syn = (aa[:, None] == aa[None, :]) & ~np.eye(61, dtype=bool)
rows = []
for part in ("nsP123", "nsP4", "structural"):
    st = ss.get_state(cfg, part); L = st["L"]; model = st["model"]; nodes = st["nodes"]
    idx = {n["name"]: i for i, n in enumerate(nodes) if not n["children"]}
    plen = np.array([se.path_length(nodes, idx[x], idx[y]) for x, y in st["pairs"]])
    for s_syn in (0.5, 0.2):
        acc = {k: np.zeros(4) for k in ("short", "long")}
        for r in range(a.reps):
            rng = se.rep_rng(99, "diag", part, s_syn, r); w = se.choose_windows(rng, st["covered"].copy(), 15, 5, 10)
            planted = np.zeros(L, bool)
            for s0 in w: planted[s0:s0 + 15] = True
            cat = rng.choice(len(model.cat_rates), size=L, p=model.cat_probs)
            S = se.simulate_states(st["nodes"], model, cat, planted, s_syn, 1.0, st["tau"], rng)
            for (x, y), pl in zip(st["pairs"], plen):
                sy = syn[S[x], S[y]]; valid = ~st["gap"][x] & ~st["gap"][y]; k = "short" if pl < a.split else "long"
                mp = planted & valid; mf = ~planted & st["covered"] & valid
                acc[k] += np.array([sy[mp].sum(), mp.sum(), sy[mf].sum(), mf.sum()])
        for k, v in acc.items():
            rows.append((part, s_syn, k, int(((plen < a.split) if k == "short" else (plen >= a.split)).sum()), (v[0] / v[1]) / (v[2] / v[3]) if v[1] and v[2] else float("nan")))
with open(a.out, "w") as fh:
    fh.write("partition\tplanted_synonymous_rate\tpair_class\tn_pairs_in_class\ttrue_ratio_of_synonymous_differences_planted_vs_other\n")
    for r in rows:
        fh.write("%s\t%.2f\t%s\t%d\t%.3f\n" % r)
print(open(a.out).read())
