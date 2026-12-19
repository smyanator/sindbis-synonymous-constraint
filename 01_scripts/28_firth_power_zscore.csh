#!/bin/csh

# ===========================================================================
# PROVENANCE: this script is Andrew Firth's, not Smyan's.
#
# Received by email from Andrew Firth (Cambridge), 2-3 Nov 2026, in reply to a
# question about synplot2 vs FRESCo power at this project's divergence. Saved
# into the repo verbatim on 2026-11-09; only this header block was added.
# Nothing below the header has been edited.
#
# It implements the power calculation behind Fig 7 of Firth (2014),
# "Mapping overlapping functional elements embedded within the protein-coding
# regions of RNA viruses", Nucleic Acids Research 42(20):12425-12439.
#
# CITE IT AS HIS. Permission to cite the correspondence as a personal
# communication has NOT yet been requested (see ROADMAP.md Part 5).
#
# ---------------------------------------------------------------------------
# WHAT IT COMPUTES
#
#   z(window, obs/exp) = sqrt(window) * sum(expected) / sqrt(sum(sd^2) * n)
#                        scaled by (1 - obs/exp)
#
# That is the MEAN z-SCORE you should expect for a feature of a given width at
# a given level of reduced synonymous variability.
#
# WHY IT CAN BE RUN BEFORE UNBLINDING, which is the whole point:
#
#   The awk reads ONLY column 3 (expected) and column 4 (std dev).
#   Column 1 (codon number) and column 2 (OBSERVED) are never referenced.
#
#   So this uses the null model alone. It touches no observed values, reveals
#   nothing about where signal is, and can therefore be computed and written
#   into a signed analysis plan BEFORE looking at any result. Confirmed by
#   Firth: "Minimum detectable obs/exp is computable in advance from the null
#   model alone."
#
# ---------------------------------------------------------------------------
# INPUT IT NEEDS:  ./synplot_out.plot
#
#   Whitespace-separated, one row per codon, no header:
#     col 1  codon number      (not read)
#     col 2  observed          (NOT READ -- supply anything, even 0)
#     col 3  expected synonymous substitutions at this codon, under the null
#     col 4  estimated standard deviation of that expectation
#
#   Independent of sliding window size, so one file serves every window.
#
# THIS PROJECT DOES NOT YET HAVE THAT FILE. Two routes, pick one and record
# the choice in LAB_NOTEBOOK.md before running:
#
#   (a) synplot2. Firth's own tool, so his power calculation and the analysis
#       are a matched pair. Where to obtain the current version is still an
#       OPEN QUESTION to him (asked in OUTREACH_REPLIES_20261103.md, no reply
#       recorded as of 2026-11-09).
#
#   (b) Simulate under the fitted null on this project's own ML tree: generate
#       codon alignments under the null codon model, count synonymous changes
#       per codon, take the empirical mean and sd. Needs no reply from anyone
#       and is fully in this project's control, but it is NOT the same
#       estimator Firth's Fig 7 used, so it must be described as an
#       equivalent-in-spirit reimplementation and not as his calculation.
#
#   FRESCo output CANNOT feed this script. The TSVs carry rates, log
#   likelihoods, LRT and p-value. They carry no expected counts and no
#   standard deviations.
#
# ---------------------------------------------------------------------------
# WINDOWS: the loop below is 5, 9, 15, 25, 45. That already covers this
# project's declared windows: 15 = RNA-structure primary, 25 = TF gate,
# 45 = Firth's blind overlapping-gene default (sensitivity only).
#
# ---------------------------------------------------------------------------
# HOW TO READ THE OUTPUT, and the one number everything depends on
#
# Verified 2026-11-09 against a closed form on synthetic input (500 codons,
# expected=1, sd=1): the raw z returned by the awk below equals sqrt(window)
# exactly at every window. So the pipeline reduces to
#
#     z(w, obs/exp)  =  sqrt(w) * R * (1 - obs/exp)
#
#     where  R  =  (mean expected per codon) / (RMS sd per codon)
#                  = sum(e)/n  divided by  sqrt(sum(s^2)/n)
#
# R IS THE WHOLE BALL GAME. It is a single scalar computed from the null model.
# Once R is known, every cell of the power table is one multiplication, and the
# minimum detectable obs/exp at any window follows by inversion.
#
# R REQUIRED to reach a declared z, by window and by obs/exp (pure algebra on
# the formula above, no data involved):
#
#   z = 2                                 z = 3
#   w     0.2   0.5   0.7   0.9           w     0.2   0.5   0.7   0.9
#   5    1.12  1.79  2.98  8.94           5    1.68  2.68  4.47 13.42
#   9    0.83  1.33  2.22  6.67           9    1.25  2.00  3.33 10.00
#  15    0.65  1.03  1.72  5.16          15    0.97  1.55  2.58  7.75
#  25    0.50  0.80  1.33  4.00          25    0.75  1.20  2.00  6.00
#  45    0.37  0.60  0.99  2.98          45    0.56  0.89  1.49  4.47
#
# Rows for this project:
#   w=15  declared RNA-structure primary
#   w=25  declared TF gate (TF is ~29 codons by script 15, 27 per Firth)
#   w=9   the realistic row for the candidate hairpins, which are 6-13 codons
#
# THE DECISION THIS TABLE MAKES, before any result is seen:
#   If R lands below the w=9 / obs-exp=0.7 cell, then a null at hairpin scale is
#   uninformative BY CONSTRUCTION, and the honest paper is the quantified power
#   paper rather than an association paper. That is Firth's warning made
#   numerical. Declare the target z and read the verdict off this table the
#   moment R is known, and put both in the signed plan BEFORE unblinding.
#
#   R is NOT yet computed for this project. It is the single missing input.
#
# RUN IT:   cd 01_scripts && csh 28_firth_power_zscore.csh
#           (reads ./synplot_out.plot from the current directory)
#
# NOTE: csh is macOS-side. It is not present in the device_bash Linux VM, so
# run this in Terminal on the Mac, like every other pipeline command.
# ===========================================================================

#synplot_out.plot = synplot output stats. Columns: codon number, observed, 
#  expected, estimated std dev.
#Note synplot_out.plot is indpt of sliding window size.

rm -f zscore_by_obsexp_and_window.txt
touch zscore_by_obsexp_and_window.txt
foreach window (5 9 15 25 45)
  echo -n "$window " >> zscore_by_obsexp_and_window.txt
  awk '{e+=$3}{v+=$4*$4}{n+=1}END{print sqrt("'"$window"'")*e/sqrt(v*n)}' \
    synplot_out.plot | \
    awk '{printf "%.3f %.3f %.3f %.3f\n",0.8*$1,0.5*$1,0.3*$1,0.1*$1}' \
    >> zscore_by_obsexp_and_window.txt
end
#  obs/exp = 0.2 (exp - obs = 0.8 exp)
#  obs/exp = 0.5 (exp - obs = 0.5 exp)
#  obs/exp = 0.7 (exp - obs = 0.3 exp)
#  obs/exp = 0.9 (exp - obs = 0.1 exp)

#zscore_by_obsexp_and_window.txt
#  Rows are for window sizes 5,9,15,25,45 
#  Columns are for obs/exp thresholds 0.2,0.5,0.7,0.9
#  Values are the mean z-score for a feature of width 'window' with mean 
#    obs/exp within the window of 'obs/exp'.
