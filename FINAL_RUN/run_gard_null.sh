#!/bin/bash
# FINAL_RUN/run_gard_null.sh PART REPS_CSV OUTDIR [CPU]  -- HyPhy GARD on CLEAN simulated alignments, same command as the real run.
# Needs clean alignments from 01_scripts/42_sim_study.py (run --versions null --keep-aln null); ALN_ROOT points at
# <out>/aln (default ./work/sim_nulls/aln).  One alignment per background process; results: gard_<PART>_null_<rep>.json/.log/.done in OUTDIR.
# Cost: nsP4 about 35-45 min per alignment, structural longer (several hours for nsP123); run alignments in parallel with CPU=2 each.
set -uo pipefail
PART="${1:?partition: nsP4|structural|nsP123}"; REPS="${2:?comma list of replicate numbers}"; OUT="${3:?output folder}"; CPUN="${4:-2}"
ALN_ROOT="${ALN_ROOT:-$PWD/work/sim_nulls/aln}"
HY="${HY:-$(command -v hyphy)}"
[ -x "$HY" ] || { echo "STOP: no hyphy at $HY"; exit 2; }
mkdir -p "$OUT" || { echo "STOP: cannot create $OUT"; exit 2; }
for r in $(echo "$REPS" | tr ',' ' '); do
  n=$(printf "%03d" "$r"); aln="$ALN_ROOT/$PART/null/rep_$n.fasta"
  [ -s "$aln" ] || { echo "MISSING $aln"; continue; }
  ( s=$(date +%s)
    "$HY" CPU="$CPUN" ENV=TOLERATE_NUMERICAL_ERRORS=1 gard --type nucleotide --alignment "$aln" --mode Faster --output "$OUT/gard_${PART}_null_$n.json" > "$OUT/gard_${PART}_null_$n.log" 2>&1
    echo "rc=$? seconds=$(( $(date +%s) - s ))" > "$OUT/gard_${PART}_null_$n.done" ) &
done
wait
