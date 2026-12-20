#!/bin/bash
# FINAL_RUN/run_sim_study.sh -- the simulation study (null + power) for synplot2 and the recombination screen, on the Mac.
# Everything is deterministic (seed 20261122); the stored result was produced with these scripts.
#
#   bash FINAL_RUN/run_sim_study.sh preflight     # tools + unit tests (28 tests); changes nothing
#   bash FINAL_RUN/run_sim_study.sh study         # re-run the 8,000-replicate study into a NEW scratch folder, then copy to 03_results/sim_study/rerun_<stamp>
#   bash FINAL_RUN/run_sim_study.sh phipack       # PhiPack on 100 nothing-planted alignments per partition (about 25 min on 13 cores); needs a prior `study` with the same STAMP
#   bash FINAL_RUN/run_sim_study.sh summarize     # tables (+ figures if matplotlib is available)
# Long jobs write to ~/sindbis_sim_scratch/<STAMP>, NOT the Desktop project folder (long writes there lost output twice for OpenRDP);
# finished files are copied into the project at the end. Nothing already in the project is overwritten.
set -uo pipefail
P="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ENVB="${ENVB:-$(dirname "$(command -v python3)")}"
PY="$ENVB/python"
STAGE=${1:-}
STAMP=${STAMP:-$(date +%Y%m%d_%H%M%S)}
FIT="${FIT_DIR:-$P/03_results/sim_study/20261122_final/model_fit}"
SCR="$HOME/sindbis_sim_scratch/$STAMP"
export PATH="$ENVB:$PATH"
die() { echo "STOP: $*"; exit 2; }

stage_preflight() {
  [ -x "$PY" ] || die "no Python at $PY"
  "$PY" --version | grep -q "Python 3.11" || die "expected Python 3.11 in sindbis-final"
  "$PY" -c "import numpy, scipy; print('numpy', numpy.__version__, 'scipy', scipy.__version__)" || die "numpy/scipy missing"
  "$PY" -c "import matplotlib" 2>/dev/null && echo "matplotlib: present" || echo "matplotlib: MISSING (tables still work; figures need:  $PY -m pip install matplotlib)"
  [ -x "$P/99_vendor_synplot2/synplot2_macos_arm64" ] || die "native synplot2 missing"
  command -v Phi >/dev/null || die "Phi (PhiPack) not found in $ENVB"
  ls "$FIT"/nsP4_mgI.iqtree "$FIT"/nsP4_mgI.treefile >/dev/null 2>&1 || die "stored codon fits not found in $FIT"
  "$PY" "$P/01_scripts/43_test_sim_engine.py" | tail -n 3 || die "unit tests failed"
  echo "### preflight OK"
}

stage_study() {
  mkdir -p "$SCR/tmp" || die "cannot create $SCR"
  cd "$SCR" || die "cd"
  "$PY" "$P/01_scripts/42_sim_study.py" fit --project "$P" --config "$SCR/sim_config.json" --fit-dir "$FIT" --work "$SCR/tmp" --out "$SCR/out" || die "fit stage"
  "$PY" "$P/01_scripts/42_sim_study.py" validate --project "$P" --config "$SCR/sim_config.json" --work "$SCR/tmp" --out "$SCR/val" --reps 20 --workers 12 || die "validate stage"
  "$PY" "$P/01_scripts/42_sim_study.py" run --project "$P" --config "$SCR/sim_config.json" --work "$SCR/tmp" --out "$SCR/out" --reps 200 --workers 13 \
        --partitions nsP123,nsP4,structural,nsP123_strict,nsP4_strict --keep-aln null || die "run stage (re-run the same command to resume)"
  stage_summarize
}

stage_phipack() {
  [ -d "$SCR/out/aln" ] || die "run the study stage first with the same STAMP ($STAMP)"
  "$PY" "$P/01_scripts/42_sim_study.py" phipack --project "$P" --config "$SCR/out/config_run.json" --work "$SCR/tmp" --out "$SCR/out" --reps 100 --workers 13 \
        --partitions nsP123,nsP4,structural --version null || die "phipack stage (re-run the same command to resume)"
  stage_summarize
}

stage_summarize() {
  "$PY" "$P/01_scripts/44_summarize_sim_study.py" --in "$SCR/out" --out "$SCR/out" | tee "$SCR/out/summary_printout.txt"
  DEST="$P/03_results/sim_study/rerun_$STAMP"
  mkdir -p "$DEST" || die "cannot create $DEST"
  for f in study.jsonl phipack_null.jsonl sim_summary_table.csv null_thresholds.json phipack_null_summary.csv sim_power_figure.png sim_power_figure.pdf sim_broad_vs_strict.png config_run.json summary_printout.txt; do
    [ -f "$SCR/out/$f" ] && cp -n "$SCR/out/$f" "$DEST/"
  done
  echo "copied finished files to $DEST"; ls -l "$DEST" | awk '{print $5, $9}'
  find "$DEST" -type f -size 0 | sed 's/^/EMPTY FILE (output lost?): /'
}

case "$STAGE" in
  preflight|study|phipack|summarize) "stage_$STAGE" ;;
  *) echo "usage: STAMP=<optional fixed stamp> bash FINAL_RUN/run_sim_study.sh {preflight|study|phipack|summarize}"; exit 2 ;;
esac
