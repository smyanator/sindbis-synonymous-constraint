#!/usr/bin/env python3
"""
44_summarize_sim_study.py -- tables and figures from 42_sim_study.py output.
Usage:  python 44_summarize_sim_study.py --in <study dir> [--out <dir>]
Reads study.jsonl (+ phipack_*.jsonl if present).  Writes sim_summary_table.csv, null_thresholds.json,
sim_power_figure.png/.pdf, sim_broad_vs_strict.png (if the STRICT-like partitions were run), phipack_null_summary.csv.
Confidence intervals: bootstrap over REPLICATES (the windows inside one replicate share a realisation).
"""
import argparse, collections, csv, glob, json, math, os
import numpy as np
from scipy.stats import norm

PRIMARY = ["nsP123", "nsP4", "structural"]
SYN = [0.8, 0.65, 0.5, 0.35, 0.2]; PROT = [0.5, 0.2]; W = 15
# real-data PhiPack results, 2026-11-10 (03_results/recombination/PHIPACK_RESULT_20261110.md); p = 0 means p < 0.001
REAL_PHI = {"structural": dict(NSS=4.0e-3, MaxChi2=0.0, PHI_perm=6.19e-1),
            "nsP123": dict(NSS=0.0, MaxChi2=1.0e-3, PHI_perm=1.41e-1),
            "nsP4": dict(NSS=6.0e-3, MaxChi2=0.0, PHI_perm=6.2e-2)}
FOC, SEC, TEAL, GREY = "#0072B2", "#D55E00", "#009E73", "#6b6b6b"


def boot_ci(x, rng, B=2000):
    x = np.asarray(x, float); x = x[~np.isnan(x)]
    if x.size == 0:
        return (np.nan, np.nan, np.nan)
    m = rng.choice(x, size=(B, x.size)).mean(1)
    return (x.mean(), np.quantile(m, .025), np.quantile(m, .975))


def load(inp):
    rows = [json.loads(l) for l in open(os.path.join(inp, "study.jsonl"))]
    bad = [r for r in rows if not r.get("ok")]
    assert not bad, "%d failed replicates in study.jsonl" % len(bad)
    by = collections.defaultdict(list)
    for r in rows:
        by[(r["part"], r["version"])].append(r)
    for k, v in by.items():
        reps = [r["rep"] for r in v]; assert len(reps) == len(set(reps)), "duplicate replicate ids in " + str(k)
    return by


def study_tables(by, out):
    rng = np.random.default_rng(1); parts = [p for p in PRIMARY + ["nsP123_strict", "nsP4_strict"] if (p, "null") in by]
    thr, nullR = {}, {}
    for p in parts:
        nl = by[(p, "null")]; nullR[p] = float(np.mean([r["R"] for r in nl])); thr[p] = {}
        for w in (15, 25):
            z = np.array([r["zmax%d" % w] for r in nl])
            thr[p][w] = dict(mean=float(z.mean()), q50=float(np.quantile(z, .5)), q95=float(np.quantile(z, .95)),
                             q99=float(np.quantile(z, .99)), p_any_ge3=float((z >= 3).mean()), n=len(z))
    table = []
    for p in parts:
        c95 = thr[p][15]["q95"]
        for v in ["null"] + ["syn:%g" % s for s in SYN] + ["prot:%g" % s for s in PROT]:
            rs = by.get((p, v), [])
            if not rs:
                continue
            w15 = [[g for g in r["regions"] if g["name"] == "W15"] for r in rs]
            row = dict(partition=p, version=v, n_replicates=len(rs), R_mean=float(np.mean([r["R"] for r in rs])),
                       obs_exp_mean=boot_ci([np.mean([g["ratio"] for g in ws]) for ws in w15], rng)[0],
                       zc_mean=boot_ci([np.mean([g["zc"] for g in ws]) for ws in w15], rng)[0])
            for lab, t in (("ge3", 3.0), ("ge2", 2.0), ("ge_fwer95", c95)):
                m, lo, hi = boot_ci([np.mean([g["zc"] >= t for g in ws]) for ws in w15], rng)
                row["P_%s" % lab] = m; row["P_%s_lo" % lab] = lo; row["P_%s_hi" % lab] = hi
            if p == "structural":
                tf = [[g for g in r["regions"] if g["name"] == "TF"][0] for r in rs]
                row["TF_obs_exp_mean"] = float(np.mean([g["ratio"] for g in tf]))
                row["TF_P_ge3"] = float(np.mean([g["zc"] >= 3 for g in tf])); row["TF_P_ge2"] = float(np.mean([g["zc"] >= 2 for g in tf]))
            table.append(row)
    keys = sorted({k for r in table for k in r}, key=lambda k: (k not in ("partition", "version", "n_replicates"), k))
    with open(os.path.join(out, "sim_summary_table.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=keys); wr.writeheader(); wr.writerows(table)
    json.dump(dict(null_thresholds={p: {str(w): v for w, v in d.items()} for p, d in thr.items()}, null_R=nullR),
              open(os.path.join(out, "null_thresholds.json"), "w"), indent=1)
    return parts, thr, nullR, table


def figures(by, parts, thr, nullR, table, out):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    names = dict(nsP123="nsP123, 67 sequences", nsP4="nsP4, 51 sequences", structural="structural, 62 sequences")
    fig, axs = plt.subplots(2, 3, figsize=(7.4, 5.0), sharey="row", gridspec_kw=dict(hspace=0.5, wspace=0.12))
    for j, p in enumerate(PRIMARY):
        ax = axs[0, j]; R = nullR[p]; T = {r["version"]: r for r in table if r["partition"] == p}
        vs = ["null"] + ["syn:%g" % s for s in SYN]; xs = [0.0] + [1 - s for s in SYN]
        g = lambda k: np.array([T[v][k] for v in vs])
        xx = np.linspace(0, 0.85, 100)
        ax.plot(xx, 1 - norm.cdf(3 - math.sqrt(W) * R * xx), ls="--", color=GREY, lw=1.0)
        ax.fill_between(xs, g("P_ge3_lo"), g("P_ge3_hi"), color=FOC, alpha=0.18, lw=0)
        ax.plot(xs, g("P_ge3"), "-o", color=FOC, ms=3.5, lw=1.5)
        ax.plot(xs, g("P_ge_fwer95"), "-s", color=SEC, ms=3, lw=1.2)
        ax.set_ylim(-0.03, 1.03); ax.set_xlim(-0.03, 0.86); ax.set_title(names[p], loc="left", fontsize=8)
        bx = axs[1, j]
        for w, col in ((15, FOC), (25, TEAL)):
            z = np.sort([r["zmax%d" % w] for r in by[(p, "null")]])
            bx.step(z, np.arange(1, len(z) + 1) / len(z), where="post", color=col, lw=1.4)
            bx.axvline(thr[p][w]["q95"], color=SEC if w == 15 else TEAL, lw=0.9, ls=":")
        bx.axvline(3, color="k", lw=0.8); bx.set_xlim(1.5, 5.2); bx.set_ylim(0, 1.02)
        bx.text(3.95, 0.50, "P(max z \u2265 3)\n= %.0f%%" % (100 * thr[p][15]["p_any_ge3"]), fontsize=6.5, va="center")
        if j == 0:
            bx.text(3.95, 0.30, "15 codons", color=FOC, fontsize=6.5); bx.text(3.95, 0.20, "25 codons", color=TEAL, fontsize=6.5)
    axs[0, 0].set_ylabel("Fraction of planted windows detected"); axs[1, 0].set_ylabel("Cumulative fraction of genomes")
    axs[0, 1].set_xlabel("Synonymous substitutions removed in the window (fraction)")
    axs[1, 1].set_xlabel("Highest window z anywhere in a genome with no constraint planted")
    for k, ax in enumerate(axs.ravel()):
        ax.text(-0.02 if k % 3 else -0.34, 1.1, "abcdef"[k], transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="right")
    h = [Line2D([], [], color=FOC, marker="o", ms=3.5, lw=1.5), Line2D([], [], color=SEC, marker="s", ms=3, lw=1.2), Line2D([], [], color=GREY, ls="--", lw=1.0),
         Line2D([], [], color="k", lw=0.8), Line2D([], [], color=SEC, ls=":", lw=0.9), Line2D([], [], color=TEAL, ls=":", lw=0.9)]
    fig.legend(h, ["z \u2265 3 in the window", "z \u2265 partition-wide 95th-percentile threshold", "Firth formula, if obs/exp = true rate", "z = 3", "partition-wide 95th percentile, 15-codon scan", "partition-wide 95th percentile, 25-codon scan"],
               loc="upper center", ncol=3, frameon=False, fontsize=6.5, bbox_to_anchor=(0.5, 1.07), columnspacing=1.2)
    fig.savefig(os.path.join(out, "sim_power_figure.png"), dpi=300, bbox_inches="tight"); fig.savefig(os.path.join(out, "sim_power_figure.pdf"), bbox_inches="tight")
    figs = [fig]
    if "nsP123_strict" in parts and "nsP4_strict" in parts:
        f2, a2 = plt.subplots(1, 2, figsize=(5.2, 2.7), sharey=True, gridspec_kw=dict(wspace=0.08))
        for ax, p in zip(a2, ["nsP123", "nsP4"]):
            xs = [0.0] + [1 - s_ for s_ in SYN]; vs = ["null"] + ["syn:%g" % s_ for s_ in SYN]
            for q, col, lw, ms, z in ((p + "_strict", GREY, 3.0, 5.0, 2), (p, FOC, 1.3, 2.8, 3)):
                T = {r["version"]: r for r in table if r["partition"] == q}
                ax.fill_between(xs, [T[v]["P_ge3_lo"] for v in vs], [T[v]["P_ge3_hi"] for v in vs], color=col, alpha=0.15, lw=0, zorder=z - 1)
                ax.plot(xs, [T[v]["P_ge3"] for v in vs], "-o", color=col, ms=ms, lw=lw, alpha=0.65 if col == GREY else 1.0, zorder=z)
            ax.set_title("%s: outgroups do not add power" % p, loc="left", fontsize=7.5); ax.set_xlim(-0.03, 0.86); ax.set_ylim(-0.03, 1.03)
        a2[0].set_ylabel("Fraction of planted windows with z \u2265 3")
        a2[0].text(0.03, 0.93, "with Aura and Whataroa", color=FOC, fontsize=6.5); a2[0].text(0.03, 0.83, "without them", color=GREY, fontsize=6.5)
        a2[0].set_xlabel(""); a2[1].set_xlabel("")
        f2.supxlabel("Synonymous substitutions removed in the window (fraction)", fontsize=8, y=-0.02)
        f2.savefig(os.path.join(out, "sim_broad_vs_strict.png"), dpi=300, bbox_inches="tight"); figs.append(f2)
    return figs


def phipack_summary(inp, out):
    res = {}
    for f in glob.glob(os.path.join(inp, "phipack_*.jsonl")):
        for l in open(f):
            r = json.loads(l)
            if r.get("ok"):
                part = r["file"].split(os.sep + "aln" + os.sep)[1].split(os.sep)[0]; ver = r["file"].split(os.sep)[-2]
                res.setdefault((part, ver), {})[r["file"]] = r
    rows = []
    for (part, ver), d in sorted(res.items()):
        v = list(d.values()); n = len(v); real = REAL_PHI.get(part)
        def frac(key, thr):
            return float(np.mean([x[key] is not None and x[key] <= thr for x in v]))
        row = dict(partition=part, null_version=ver, n=n,
                   NSS_median=float(np.median([x["NSS"] for x in v])), MaxChi2_median=float(np.median([x["MaxChi2"] for x in v])), PHI_median=float(np.median([x["PHI_perm"] for x in v])),
                   NSS_p_le_0_05=frac("NSS", .05), MaxChi2_p_le_0_05=frac("MaxChi2", .05), PHI_p_le_0_05=frac("PHI_perm", .05))
        if real:
            row.update(real_NSS=real["NSS"], real_MaxChi2=real["MaxChi2"], real_PHI=real["PHI_perm"],
                       null_frac_NSS_as_extreme_as_real=frac("NSS", real["NSS"]), null_frac_MaxChi2_as_extreme_as_real=frac("MaxChi2", real["MaxChi2"]),
                       null_frac_PHI_as_extreme_as_real=frac("PHI_perm", real["PHI_perm"]))
        rows.append(row)
    if rows:
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(os.path.join(out, "phipack_null_summary.csv"), "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=keys); wr.writeheader(); wr.writerows(rows)
    return rows


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--in", dest="inp", required=True); ap.add_argument("--out", default=None)
    a = ap.parse_args(); out = a.out or a.inp; os.makedirs(out, exist_ok=True)
    try:
        apply_figure_style()          # supplied by the agent's figure-style plugin when run inside its kernel
    except NameError:
        pass
    by = load(a.inp); parts, thr, nullR, table = study_tables(by, out)
    try:
        import matplotlib  # noqa: F401
        figures(by, parts, thr, nullR, table, out)
    except ImportError:
        print("NOTE: matplotlib is not installed in this Python, so the figures were skipped (tables are written).\n"
              "      To get them:  %s -m pip install matplotlib   then rerun this script." % os.sys.executable)
    print("NULL partition-wide max z (n=%d replicates per partition):" % thr[parts[0]][15]["n"])
    for p in parts:
        print("  %-14s w15: mean %.2f median %.2f q95 %.2f q99 %.2f P(max>=3)=%.2f | w25: q95 %.2f P(max>=3)=%.2f | null R %.4f" % (
            p, thr[p][15]["mean"], thr[p][15]["q50"], thr[p][15]["q95"], thr[p][15]["q99"], thr[p][15]["p_any_ge3"], thr[p][25]["q95"], thr[p][25]["p_any_ge3"], nullR[p]))
    print("\n%-14s %-9s %4s %8s %9s %8s %8s %10s" % ("partition", "version", "n", "obs/exp", "P(z>=3)", "P(z>=2)", "P(fwer)", "TF P(z>=3)"))
    for r in table:
        print("%-14s %-9s %4d %8.3f %9.3f %8.3f %8.3f %10s" % (r["partition"], r["version"], r["n_replicates"], r["obs_exp_mean"], r["P_ge3"], r["P_ge2"], r["P_ge_fwer95"], ("%.3f" % r["TF_P_ge3"]) if "TF_P_ge3" in r else "-"))
    for r in phipack_summary(a.inp, out):
        print("PHIPACK null", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})


if __name__ == "__main__":
    main()
