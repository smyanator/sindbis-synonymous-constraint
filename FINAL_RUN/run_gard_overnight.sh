#!/bin/bash
# FINAL_RUN/run_gard_overnight.sh -- HyPhy GARD on the three final alignments, one at a time, smallest first.
# Run overnight, in your Terminal:
#     caffeinate -i bash /path/to/repo/FINAL_RUN/run_gard_overnight.sh
# Full-size runtime was NEVER measured (a 270-nt, 51-taxon slice took 13 s). Same command as stage_gard in run_final_mac.sh, but the output is
# written to ~/sindbis_gard_results (not the Desktop folder, where long jobs have lost output) and copied into the project afterwards.
set -uo pipefail
P="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
HY="${HY:-$(command -v hyphy)}"
STAMP=$(date +%Y%m%d_%H%M%S); OUT="$HOME/sindbis_gard_results/$STAMP"
[ -x "$HY" ] || { echo "STOP: no hyphy at $HY"; exit 2; }
mkdir -p "$OUT"
for e in "nsP4:02_intermediate/fresco_BROAD/nsP4/nsP4.codon.fasta" \
         "structural:02_intermediate/fresco_STRICT61WHATAROA/structural/structural.codon.fasta" \
         "nsP123:02_intermediate/fresco_BROAD/nsP123/nsP123.codon.fasta"; do
  name="${e%%:*}"; aln="$P/${e#*:}"
  [ -s "$aln" ] || { echo "MISSING $aln"; continue; }
  echo "--- GARD $name start $(date '+%F %T')"; s=$(date +%s)
  "$HY" ENV=TOLERATE_NUMERICAL_ERRORS=1 gard --type nucleotide --alignment "$aln" --mode Faster --output "$OUT/gard_$name.json" > "$OUT/gard_$name.log" 2>&1
  rc=$?; echo "--- GARD $name end   $(date '+%F %T')  exit=$rc  $(( $(date +%s) - s )) s"
  [ -s "$OUT/gard_$name.json" ] && echo "    wrote $OUT/gard_$name.json ($(wc -c < "$OUT/gard_$name.json") bytes)" || echo "    NO OUTPUT: see $OUT/gard_$name.log"
done
mkdir -p "$P/03_results/recombination"
cp -n -R "$OUT" "$P/03_results/recombination/gard_final_$STAMP" && echo "copied into $P/03_results/recombination/gard_final_$STAMP"
