#!/usr/bin/env bash
# run_pipeline.sh -- one front door for the Sindbis pipeline.
# Run from the project root:   bash run_pipeline.sh <command> [scenario]
# Every command prints what it will do, runs the numbered script UNCHANGED,
# and saves the console output to 05_logs/ with today's date in the name.
# Nothing here edits 00_raw_data/. Nothing deletes anything.
#
#   check        confirm inputs exist and raw data is unchanged (sha256)
#   scenarios    rebuild all six scenario FASTAs (06_build_scenario.py)
#   metrics      align + tree metrics for all six scenarios (07), dated TSV
#   gate [S]     pre-specified pass/fail gate (01) on one scenario (default STRICT)
#   provenance   Mantis-informed paper/provenance audit (13)
#   syn_shape [S] per-codon synonymous variability vs SHAPE (14); default scenario STRICT
#   all          check -> scenarios -> provenance -> gate STRICT -> metrics
set -euo pipefail
cd "$(dirname "$0")"

DATE=$(date +%Y%m%d)
RAW=00_raw_data/sindbis_all_20261010.fasta
META=00_raw_data/sindbis_metadata_20261010.csv
MANTIS=03_results/mantis_records_20261024.csv
SHAPE=02_intermediate/kutchko2018_SINV_shape_per_nt.csv
# ORFs in MF459683 (nsP with opal read-through, structural). Found by script 14; VERIFY against the NCBI record.
CDS=60-7613,7662-11396
SCENARIOS="STRICT QUALITY_IN COMPLEX NO_OCKELBO KYZYLAGACH_IN PASSAGE_IN"
PY=${PYTHON:-python3}

need() { [ -e "$1" ] || { echo "MISSING INPUT: $1" >&2; exit 1; }; }

cmd_check() {
  for f in "$RAW" "$META" "$MANTIS" 01_scripts/06_build_scenario.py; do need "$f"; echo "ok  $f"; done
  # Raw data is immutable by project rule. Record hashes once, then verify every run.
  # Rewritten 2026-11-09 (VALIDATION_20261107.md V5). The old version wrote hashes ONLY when the
  # manifest was absent and verified otherwise, so a newly downloaded raw file was never added and
  # was silently unprotected. Its glob 00_raw_data/* also skipped subdirectories. This version
  # verifies AND reconciles, and fails loudly on an unhashed raw file.
  SUM=05_logs/raw_data_sha256.txt
  if command -v shasum >/dev/null 2>&1; then HASH="shasum -a 256"; else HASH="sha256sum"; fi
  RAWFILES() { find 00_raw_data -type f ! -name '.DS_Store' -print0 | sort -z; }
  if [ ! -f "$SUM" ]; then
    RAWFILES | xargs -0 $HASH > "$SUM"
    echo "recorded raw-data hashes -> $SUM (first run, $(wc -l < "$SUM" | tr -d ' ') files)"
  else
    chk=$(mktemp); disk=$(mktemp); man=$(mktemp)
    trap 'rm -f "$chk" "$disk" "$man"' RETURN
    if ! $HASH -c "$SUM" > "$chk" 2>&1; then
      grep -v ': OK$' "$chk" >&2
      echo "RAW DATA CHANGED OR MISSING -- stop and investigate before running anything" >&2
      return 1
    fi
    RAWFILES | tr '\0' '\n' | sed '/^$/d' | sort > "$disk"
    sed 's/^[0-9a-f]*  //' "$SUM" | sort > "$man"
    new_files=$(comm -23 "$disk" "$man")
    if [ -n "$new_files" ]; then
      echo "RAW FILES PRESENT BUT NOT IN THE MANIFEST (immutability NOT guaranteed for these):" >&2
      echo "$new_files" >&2
      echo "" >&2
      echo "Add them deliberately, then record it in LAB_NOTEBOOK.md:" >&2
      echo "  find 00_raw_data -type f ! -name '.DS_Store' -print0 | sort -z | xargs -0 shasum -a 256 > $SUM" >&2
      return 1
    fi
    echo "raw data unchanged ($(wc -l < "$SUM" | tr -d ' ') files verified, 0 unhashed)"
  fi
}

cmd_scenarios() {
  for s in $SCENARIOS; do
    echo "== build $s"
    $PY 01_scripts/06_build_scenario.py "$s" "$RAW" "$META" 02_intermediate/ | tee "05_logs/06_scenario_${s}.txt"
  done
}

cmd_metrics() {
  OUT=03_results/scenario_comparison_${DATE}.tsv
  [ -e "$OUT" ] && { echo "$OUT exists; delete or rename it first (07 appends rows)" >&2; exit 1; }
  for s in $SCENARIOS; do
    echo "== metrics $s (about 1.5 minutes)"
    $PY 01_scripts/07_scenario_metrics.py "02_intermediate/scenario_${s}.fasta" "$OUT" | tee "05_logs/07_metrics_${s}_${DATE}.txt"
  done
  echo "wrote $OUT"
}

cmd_gate() {
  S=${1:-STRICT}; need "02_intermediate/scenario_${S}.fasta"
  $PY 01_scripts/01_validate_dataset.py "02_intermediate/scenario_${S}.fasta" | tee "05_logs/01_validate_${S}_${DATE}.txt"
}

cmd_syn_shape() {
  S=${1:-STRICT}; need "02_intermediate/scenario_${S}.fasta"; need "$SHAPE"
  $PY 01_scripts/14_site_syn_vs_shape.py "02_intermediate/scenario_${S}.fasta" "$SHAPE" "03_results/syn_vs_shape_${S}_${DATE}" --cds "$CDS" | tee "05_logs/14_syn_vs_shape_${S}_${DATE}.txt"
}

cmd_provenance() {
  $PY -I 01_scripts/13_provenance_audit.py "$MANTIS" 3
}

case "${1:-}" in
  check) cmd_check ;;
  scenarios) cmd_check; cmd_scenarios ;;
  metrics) cmd_metrics ;;
  gate) cmd_gate "${2:-STRICT}" ;;
  provenance) cmd_provenance ;;
  syn_shape) cmd_syn_shape "${2:-STRICT}" ;;
  all) cmd_check; cmd_scenarios; cmd_provenance; cmd_gate STRICT; cmd_metrics ;;
  *) sed -n '2,15p' "$0"; exit 1 ;;
esac
