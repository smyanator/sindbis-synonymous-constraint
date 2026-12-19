#!/usr/bin/env python3
"""
33_recombination_screen.py -- recombination screen for synplot2 input alignments.

WHY THIS IS A PREREQUISITE, NOT A FOLLOW-UP
  synplot2's own README (99_vendor_synplot2/README_synplot2.txt) states:
    "synplot2 assumes a single phylogenetic tree works for the whole alignment.
     This assumption breaks down where the alignment contains recombinants.
     Recombinants can lead to lengthy plateaux in the conservation signal.
     You are advised to check alignments for recombinants."
  A plateau of apparently reduced synonymous variability is exactly the signal
  this project is looking for. Recombination produces the same artefact. So an
  unscreened alignment cannot distinguish the finding from the artefact, and the
  screen has to come before the result is interpreted.

WHAT IS IMPLEMENTED, AND WHAT IT IS NOT
  1. PHI / Phi_w, binary-incompatibility variant.
     Bruen, Philippe & Bryant (2006) Genetics 172:2665-2681 define Phi_w over a
     REFINED incompatibility score. This implements the same statistic using the
     classical BINARY four-gamete incompatibility (Hudson & Kaplan 1985) in place
     of the refined score. It is therefore equivalent in spirit to PhiPack and is
     NOT PhiPack, and must be described that way. Where a published p-value is
     needed, run PhiPack itself.
  2. Max chi-squared (Maynard Smith 1992), for breakpoint localisation.
  3. Sliding-window pairwise-identity plateau scan. This is the one that speaks
     directly to the README warning: it looks for long runs of unusually high
     identity that would masquerade as conserved-structure signal.

SITE FILTERING
  All three tests use only sites that are biallelic, parsimony-informative
  (each of the two states present in >=2 sequences), and free of gaps and
  ambiguity in EVERY sequence. Restricting to gap-free sites keeps the pairwise
  incompatibility computation exact rather than pairwise-complete. The number of
  sites surviving is reported, and is the main limit on power.

NULL AND DIRECTION
  Under a single tree, incompatibility between two sites comes only from repeat
  mutation and is independent of how far apart they sit. Under recombination,
  sites inside one block share a history and are compatible, while sites across a
  breakpoint are not. So neighbouring sites are MORE compatible than random
  pairs, and the observed Phi_w sits BELOW the distribution obtained by permuting
  site order. p = fraction of permutations with Phi_w <= observed. Small p is
  evidence FOR recombination.

USAGE
  python3 01_scripts/33_recombination_screen.py ALN.fasta [ALN.fasta ...] \
      --out 03_results/recombination [--perms 1000] [--window 100] [--seed 1]
"""

import argparse
import json
import os
import sys

import numpy as np

UNAMBIG = set("ACGT")


def read_fasta(path):
    names, seqs, name, buf = [], [], None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                names.append(name); seqs.append("".join(buf))
            name, buf = line[1:].split()[0], []
        elif line:
            buf.append(line.upper())
    if name is not None:
        names.append(name); seqs.append("".join(buf))
    return names, seqs


def informative_matrix(seqs):
    """Returns (A, positions) with A boolean (nsites, nseq): True = minor state."""
    arr = np.array([list(s) for s in seqs])          # (nseq, L)
    nseq, L = arr.shape
    keep_cols, bits = [], []
    for j in range(L):
        col = arr[:, j]
        if not set(col.tolist()) <= UNAMBIG:
            continue                                  # any gap or ambiguity -> drop
        states, counts = np.unique(col, return_counts=True)
        if len(states) != 2:
            continue                                  # biallelic only
        if counts.min() < 2:
            continue                                  # parsimony-informative only
        minor = states[np.argmin(counts)]
        bits.append(col == minor)
        keep_cols.append(j)
    if not bits:
        return np.zeros((0, nseq), dtype=bool), np.array([], dtype=int)
    return np.array(bits, dtype=bool), np.array(keep_cols, dtype=int)


def incompatibility_matrix(A):
    """Binary four-gamete incompatibility for every pair of sites.
    A is (nsites, nseq) boolean. Returns (nsites, nsites) boolean."""
    Af = A.astype(np.int32)
    Bf = (~A).astype(np.int32)
    n11 = Af @ Af.T
    n10 = Af @ Bf.T
    n01 = Bf @ Af.T
    n00 = Bf @ Bf.T
    inc = (n11 > 0) & (n10 > 0) & (n01 > 0) & (n00 > 0)
    np.fill_diagonal(inc, False)
    return inc


def phi_w(inc, order, w):
    """Mean incompatibility among pairs of sites within w positions of each
    other, given a site ordering."""
    n = len(order)
    if n < 3:
        return float("nan")
    tot, cnt = 0, 0
    for d in range(1, min(w, n - 1) + 1):
        i = order[:-d]
        j = order[d:]
        tot += int(inc[i, j].sum())
        cnt += len(i)
    return tot / cnt if cnt else float("nan")


def phi_test(inc, w, perms, rng):
    n = inc.shape[0]
    obs = phi_w(inc, np.arange(n), w)
    null = np.empty(perms)
    for k in range(perms):
        null[k] = phi_w(inc, rng.permutation(n), w)
    # one-sided: recombination drives observed BELOW the permuted distribution
    p = (np.sum(null <= obs) + 1) / (perms + 1)
    return obs, float(null.mean()), float(null.std(ddof=1)), float(p)


def max_chi2(A, positions, perms, rng, max_pairs=500):
    """Maynard Smith (1992) maximum chi-squared, over sequence pairs.
    Global statistic = max over pairs and breakpoints, with a permutation test
    that permutes site order once per replicate (preserving pair structure)."""
    nsites, nseq = A.shape
    if nsites < 10 or nseq < 3:
        return None
    pairs = [(a, b) for a in range(nseq) for b in range(a + 1, nseq)]
    if len(pairs) > max_pairs:
        idx = rng.choice(len(pairs), size=max_pairs, replace=False)
        pairs = [pairs[i] for i in idx]
    ia = np.array([p[0] for p in pairs])
    ib = np.array([p[1] for p in pairs])
    # match matrix (npairs, nsites): True where the two sequences agree
    M = (A[:, ia] == A[:, ib]).T.astype(np.int32)
    npairs = M.shape[0]

    k = np.arange(1, nsites)                   # breakpoint after site k-1
    nL = k.astype(np.float64)
    nR = (nsites - k).astype(np.float64)

    def stat(Mx):
        cum = np.cumsum(Mx, axis=1)
        total = cum[:, -1][:, None].astype(np.float64)
        mL = cum[:, :-1].astype(np.float64)
        mR = total - mL
        # 2x2 chi-squared on (match, mismatch) x (left, right)
        a = mL; b = nL[None, :] - mL
        c = mR; d = nR[None, :] - mR
        n = float(nsites)
        num = n * (a * d - b * c) ** 2
        den = (a + b) * (c + d) * (a + c) * (b + d)
        with np.errstate(divide="ignore", invalid="ignore"):
            chi = np.where(den > 0, num / den, 0.0)
        return chi

    chi_obs = stat(M)
    gmax = float(np.nanmax(chi_obs))
    pi, pk = np.unravel_index(np.nanargmax(chi_obs), chi_obs.shape)
    bp_site = int(positions[k[pk] - 1])

    null = np.empty(perms)
    for r in range(perms):
        perm = rng.permutation(nsites)
        null[r] = float(np.nanmax(stat(M[:, perm])))
    p = (np.sum(null >= gmax) + 1) / (perms + 1)
    return {
        "max_chi2": gmax,
        "p_permutation": float(p),
        "breakpoint_alignment_nt_1based": bp_site + 1,
        "pairs_tested": npairs,
        "null_mean": float(null.mean()),
    }


def plateau_scan(seqs, window=200, step=20, top=8):
    """Sliding-window mean pairwise identity. Long runs of unusually high
    identity are what synplot2's README warns can mimic conserved structure."""
    arr = np.array([list(s) for s in seqs])
    nseq, L = arr.shape
    rows = []
    for start in range(0, max(L - window + 1, 1), step):
        sub = arr[:, start:start + window]
        valid = np.isin(sub, list(UNAMBIG))
        same, tot = 0, 0
        for a in range(nseq):
            va = valid[a]
            for b in range(a + 1, nseq):
                m = va & valid[b]
                t = int(m.sum())
                if t:
                    tot += t
                    same += int((sub[a][m] == sub[b][m]).sum())
        rows.append((start + 1, start + window, 100.0 * same / tot if tot else float("nan")))
    ids = np.array([r[2] for r in rows], dtype=float)
    mu, sd = np.nanmean(ids), np.nanstd(ids, ddof=1)
    z = (ids - mu) / sd if sd > 0 else np.zeros_like(ids)
    order = np.argsort(-z)[:top]
    return {
        "window_nt": window,
        "step_nt": step,
        "windows": len(rows),
        "mean_identity_pct": float(mu),
        "sd_identity_pct": float(sd),
        "most_conserved_windows": [
            {"start": rows[i][0], "end": rows[i][1],
             "identity_pct": round(rows[i][2], 3), "z": round(float(z[i]), 3)}
            for i in order
        ],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("alignments", nargs="+")
    ap.add_argument("--out", required=True)
    ap.add_argument("--perms", type=int, default=1000)
    ap.add_argument("--window", type=int, default=100, help="Phi_w window, in informative sites")
    ap.add_argument("--chi2-perms", type=int, default=200)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()

    os.makedirs(a.out, exist_ok=True)
    summary = {}

    for path in a.alignments:
        label = os.path.basename(path).split(".")[0]
        names, seqs = read_fasta(path)
        L = len(seqs[0]) if seqs else 0
        print(f"\n{'='*74}\n{label}: {len(names)} sequences, {L} nt\n{'='*74}")
        if len({len(s) for s in seqs}) != 1:
            print("  SKIP: alignment is ragged")
            continue

        A, pos = informative_matrix(seqs)
        nsites = A.shape[0]
        print(f"  informative, gap-free, biallelic sites: {nsites} "
              f"({100.0*nsites/L:.1f}% of columns)")
        rec = {"sequences": len(names), "alignment_nt": L,
               "informative_sites": int(nsites)}

        if nsites < 10:
            rec["verdict"] = ("TOO FEW INFORMATIVE SITES -- the screen is "
                              "uninformative, which is itself a reportable limit")
            print("  " + rec["verdict"])
            summary[label] = rec
            continue

        rng = np.random.default_rng(a.seed)
        inc = incompatibility_matrix(A)
        frac_inc = float(inc.sum()) / (nsites * (nsites - 1))
        rec["overall_incompatible_site_pairs_pct"] = round(100 * frac_inc, 3)

        w = min(a.window, nsites - 1)
        obs, nmu, nsd, p = phi_test(inc, w, a.perms, rng)
        rec["phi_w"] = {"window_informative_sites": int(w), "observed": round(obs, 6),
                        "perm_mean": round(nmu, 6), "perm_sd": round(nsd, 6),
                        "p_permutation": round(p, 6), "permutations": a.perms,
                        "variant": "binary four-gamete incompatibility, not PhiPack's refined score"}
        print(f"  Phi_w (w={w} informative sites): observed {obs:.4f} vs "
              f"permuted {nmu:.4f} +/- {nsd:.4f}   p = {p:.4f}")

        mc = max_chi2(A, pos, a.chi2_perms, rng)
        if mc:
            rec["max_chi2"] = mc
            print(f"  Max chi2 = {mc['max_chi2']:.1f} at alignment nt "
                  f"{mc['breakpoint_alignment_nt_1based']}  p = {mc['p_permutation']:.4f} "
                  f"({mc['pairs_tested']} pairs, {a.chi2_perms} perms)")

        pl = plateau_scan(seqs)
        rec["plateau_scan"] = pl
        print(f"  identity across {pl['windows']} windows of {pl['window_nt']} nt: "
              f"mean {pl['mean_identity_pct']:.2f}%  sd {pl['sd_identity_pct']:.2f}")
        print("  most conserved windows (candidate plateaux):")
        for wd in pl["most_conserved_windows"][:5]:
            print(f"    nt {wd['start']:>5}-{wd['end']:<5} identity {wd['identity_pct']:.2f}%  z={wd['z']:+.2f}")

        sig = []
        if p < 0.05:
            sig.append("Phi_w")
        if mc and mc["p_permutation"] < 0.05:
            sig.append("MaxChi2")
        if sig:
            rec["verdict"] = ("RECOMBINATION SIGNAL DETECTED by " + ", ".join(sig) +
                              ". synplot2 assumes one tree for the whole alignment, so "
                              "any plateau in its output cannot be attributed to "
                              "selection until the recombinant sequences or regions are "
                              "identified and handled. Confirm with PhiPack/RDP5 before "
                              "reporting, since this is the binary-incompatibility variant.")
        else:
            rec["verdict"] = ("No recombination signal at p<0.05 by either test. "
                              "This supports, but does not prove, synplot2's "
                              "single-tree assumption. State the tests, the number of "
                              "informative sites, and the permutation count in Methods.")
        print(f"  VERDICT: {rec['verdict']}")
        summary[label] = rec

    with open(os.path.join(a.out, "recombination_screen.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    with open(os.path.join(a.out, "recombination_screen.txt"), "w") as fh:
        fh.write("Recombination screen for synplot2 input alignments\n")
        fh.write("Phi_w: binary four-gamete variant of Bruen et al. 2006, NOT PhiPack.\n")
        fh.write("MaxChi2: Maynard Smith 1992. Plateau scan: sliding pairwise identity.\n\n")
        for k, v in summary.items():
            fh.write(f"## {k}\n")
            fh.write(f"sequences {v['sequences']}, alignment {v['alignment_nt']} nt, "
                     f"informative sites {v['informative_sites']}\n")
            if "phi_w" in v:
                pw = v["phi_w"]
                fh.write(f"Phi_w obs {pw['observed']} perm {pw['perm_mean']} "
                         f"p={pw['p_permutation']}\n")
            if "max_chi2" in v:
                m = v["max_chi2"]
                fh.write(f"MaxChi2 {m['max_chi2']:.1f} at nt "
                         f"{m['breakpoint_alignment_nt_1based']} p={m['p_permutation']}\n")
            fh.write(f"VERDICT: {v['verdict']}\n\n")
    print(f"\nwrote {a.out}/recombination_screen.{{json,txt}}")


if __name__ == "__main__":
    main()
