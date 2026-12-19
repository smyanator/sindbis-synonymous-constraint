#!/usr/bin/env python3
"""
30_firth_power_table.py -- Firth's obs/exp power table, and its inversion.

PROVENANCE
  The estimator implemented here is Andrew Firth's, from Fig 7 of Firth (2014),
  "Mapping overlapping functional elements embedded within the protein-coding
  regions of RNA viruses", Nucleic Acids Research 42(20):12425-12439, as sent by
  him by email 2-3 Nov 2026 in 01_scripts/28_firth_power_zscore.csh.
  CITE IT AS HIS. This script adds nothing to the estimator. It only
    (a) reproduces his csh output in a portable way,
    (b) reports the scalar R his formula reduces to, and
    (c) inverts the formula to give minimum detectable obs/exp.
  Permission to cite the correspondence as a personal communication has NOT
  yet been requested (ROADMAP.md Part 5).

PRE-UNBLINDING SAFETY
  synplot_plot.txt columns are: codon, observed, expected, sd.
  This script reads columns 3 and 4 ONLY. Column 2 (observed) is never
  referenced -- enforced structurally below by discarding it at parse time
  rather than by convention. The computation therefore uses the null model
  alone, reveals nothing about where signal sits, and can be signed into the
  analysis plan before unblinding. This is the property Firth confirmed:
  "Minimum detectable obs/exp is computable in advance from the null model
  alone."

THE ALGEBRA
      z(w, obs/exp) = sqrt(w) * R * (1 - obs/exp)
      R             = (mean expected per codon) / (RMS sd per codon)
                    = [sum(e)/n] / sqrt(sum(s^2)/n)
  Inverting for the smallest detectable effect at a declared z:
      (obs/exp)_min = 1 - z / (sqrt(w) * R)
  A value >= 1 means no suppression is detectable at that window and z.

USAGE
  python3 01_scripts/30_firth_power_table.py [--windows 5,9,15,25,45]
                                             [--targets 2,3]
Writes one TSV per partition plus a combined verdict to 03_results/power/.
"""

import argparse
import math
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SYNPLOT_DIR = os.path.join(REPO, "02_intermediate", "synplot2_STRICT")
OUT_DIR = os.path.join(REPO, "03_results", "power")

# Firth's four obs/exp columns, in his order.
OBS_EXP_COLS = (0.2, 0.5, 0.7, 0.9)

# The decision rule recorded in 28_firth_power_zscore.csh: the candidate
# hairpins are 6-13 codons, so w=9 is their realistic row, and obs/exp=0.7 is
# the effect size a real-but-modest structure would produce.
VERDICT_WINDOW = 9
VERDICT_OBS_EXP = 0.7


def load_null_model(path):
    """Return (expected, sd) pairs. Column 2 (observed) is discarded here and
    is not returned, so no caller can reach it."""
    expected, sd = [], []
    for lineno, raw in enumerate(open(path), 1):
        parts = raw.split()
        if not parts:
            continue
        if len(parts) != 4:
            sys.exit(f"{path}:{lineno}: expected 4 columns, got {len(parts)}")
        # parts[0] codon, parts[1] OBSERVED -- deliberately not bound.
        try:
            expected.append(float(parts[2]))
            sd.append(float(parts[3]))
        except ValueError:
            sys.exit(f"{path}:{lineno}: non-numeric in column 3 or 4")
    if not expected:
        sys.exit(f"{path}: no data rows")
    return expected, sd


def compute_R(expected, sd):
    n = len(expected)
    mean_e = sum(expected) / n
    rms_sd = math.sqrt(sum(s * s for s in sd) / n)
    if rms_sd == 0:
        sys.exit("RMS sd is zero; R undefined")
    return mean_e / rms_sd, n, mean_e, rms_sd


def z_for(window, R, obs_exp):
    return math.sqrt(window) * R * (1.0 - obs_exp)


def min_detectable_obs_exp(window, R, z_target):
    return 1.0 - z_target / (math.sqrt(window) * R)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--windows", default="5,9,15,25,45")
    ap.add_argument("--targets", default="2,3")
    args = ap.parse_args()

    windows = [int(w) for w in args.windows.split(",")]
    targets = [float(t) for t in args.targets.split(",")]

    os.makedirs(OUT_DIR, exist_ok=True)

    partitions = sorted(
        d for d in os.listdir(SYNPLOT_DIR)
        if os.path.isfile(os.path.join(SYNPLOT_DIR, d, "synplot_plot.txt"))
    )
    if not partitions:
        sys.exit(f"no synplot_plot.txt found under {SYNPLOT_DIR}")

    summary = []

    for part in partitions:
        path = os.path.join(SYNPLOT_DIR, part, "synplot_plot.txt")
        expected, sd = load_null_model(path)
        R, n, mean_e, rms_sd = compute_R(expected, sd)

        out = os.path.join(OUT_DIR, f"power_{part}.tsv")
        with open(out, "w") as fh:
            fh.write(f"# partition\t{part}\n")
            fh.write(f"# source\t{os.path.relpath(path, REPO)}\n")
            fh.write(f"# codons_n\t{n}\n")
            fh.write(f"# mean_expected_per_codon\t{mean_e:.6f}\n")
            fh.write(f"# rms_sd_per_codon\t{rms_sd:.6f}\n")
            fh.write(f"# R\t{R:.4f}\n")
            fh.write("# estimator: Firth (2014) NAR 42(20):12425-12439, Fig 7\n")
            fh.write("# columns 3,4 of synplot_plot.txt only; observed never read\n")
            fh.write("\n")

            fh.write("# TABLE 1: mean z-score expected for a feature of width w\n")
            fh.write("# at mean obs/exp within the window. Reproduces 28_firth_power_zscore.csh.\n")
            fh.write("window\t" + "\t".join(f"z_at_obsexp_{c}" for c in OBS_EXP_COLS) + "\n")
            for w in windows:
                cells = "\t".join(f"{z_for(w, R, c):.3f}" for c in OBS_EXP_COLS)
                fh.write(f"{w}\t{cells}\n")
            fh.write("\n")

            fh.write("# TABLE 2: minimum detectable obs/exp, by inversion.\n")
            fh.write("# >=1.000 means no level of suppression reaches the target z at that window.\n")
            fh.write("window\t" + "\t".join(f"min_obsexp_at_z{t:g}" for t in targets) + "\n")
            for w in windows:
                cells = []
                for t in targets:
                    v = min_detectable_obs_exp(w, R, t)
                    cells.append("none" if v <= 0 else f"{v:.3f}")
                fh.write(f"{w}\t" + "\t".join(cells) + "\n")

        verdict = {}
        for t in targets:
            z_actual = z_for(VERDICT_WINDOW, R, VERDICT_OBS_EXP)
            verdict[t] = (z_actual, z_actual >= t)
        summary.append((part, n, R, verdict))
        print(f"wrote {os.path.relpath(out, REPO)}")

    # Combined verdict
    vpath = os.path.join(OUT_DIR, "VERDICT.txt")
    with open(vpath, "w") as fh:
        fh.write("FIRTH POWER VERDICT -- computed from the null model alone,\n")
        fh.write("before any observed value is read.\n\n")
        fh.write(f"Decision rule (28_firth_power_zscore.csh): the candidate hairpins are\n")
        fh.write(f"6-13 codons, so w={VERDICT_WINDOW} is their realistic row. If the expected z at\n")
        fh.write(f"w={VERDICT_WINDOW}, obs/exp={VERDICT_OBS_EXP} falls below the declared target, then a null at\n")
        fh.write("hairpin scale is uninformative BY CONSTRUCTION, and the honest paper is\n")
        fh.write("the quantified power paper rather than an association paper.\n\n")
        for part, n, R, verdict in summary:
            fh.write(f"{part}: n={n} codons, R={R:.4f}\n")
            for t, (z_actual, passes) in sorted(verdict.items()):
                mark = "REACHES" if passes else "FALLS SHORT OF"
                fh.write(f"  z at w={VERDICT_WINDOW}/obsexp={VERDICT_OBS_EXP} = {z_actual:.3f}  ->  {mark} target z={t:g}\n")
            fh.write("\n")
        fh.write("The target z (2 or 3) must be declared in the signed plan.\n")
        fh.write("Both are reported here so the declaration is not made by reading this file.\n")
    print(f"wrote {os.path.relpath(vpath, REPO)}")


if __name__ == "__main__":
    main()
