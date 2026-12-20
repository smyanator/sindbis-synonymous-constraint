#!/bin/bash
# FINAL_RUN/run_followups_20261125.sh JOB   -- follow-up recombination runs. Nothing here reads
# the observed column of any synplot2 file and nothing here depends on the unsigned analysis plan.
#
#   bash FINAL_RUN/run_followups_20261125.sh phipack_loo                    # PhiPack: full / no MG779534_1 / no outgroups / leave-one-out, ~15-40 min
#   bash FINAL_RUN/run_followups_20261125.sh gard_structural_noH7_noWhataroa # GARD structural without MG779534_1 and Whataroa, ~30-60 min
#   bash FINAL_RUN/run_followups_20261125.sh gard_structural_noH7_noOL94398x # (added 2026-11-26) GARD structural without MG779534_1 and without OL943983_1, OL943984_1, OL943986_1, ~45-60 min
#   bash FINAL_RUN/run_followups_20261125.sh fubar                           # (added 2026-11-26) EXPLORATORY FUBAR on the three final codon alignments + trees, 1-3 h; output in followups_20261125/fubar_exploratory/
#   bash FINAL_RUN/run_followups_20261125.sh gard_nsP4_rv                    # (added 2026-11-26) GARD on the real nsP4 alignment with site rate variation (--rv GDD, 3 classes), sensitivity check, 1-2 h
#   bash FINAL_RUN/run_followups_20261125.sh gard_planted_nsP4               # (added 2026-11-26) GARD on the planted-recombinant nsP4 alignments made by 01_scripts/52_planted_recombination_power.py (3 at a time)
#   bash FINAL_RUN/run_followups_20261125.sh gard_nsP123_noH7               # GARD nsP123 without MG779534_1, about 4 h (the real run took 3.8 h)
#   bash FINAL_RUN/run_followups_20261125.sh gard_structural_null           # GARD on 6 CLEAN structural alignments, final stage, 1-3 h
#   bash FINAL_RUN/run_followups_20261125.sh all                            # all four in a load-safe order: phipack_loo, then the two GARD jobs together, then gard_structural_null (about 6-8 h in total)
# LESSON (2026-11-25): the load average reached about 90 on 14 cores when eight GARD processes ran together with a runaway PhiPack job (a script bug, since fixed).
# Which of the two mattered more was not measured. Keep to two GARD jobs at once, and run gard_structural_null (six processes) alone.
#   bash FINAL_RUN/run_followups_20261125.sh status
# On the Mac, prefix a long job with  caffeinate -i  so it does not sleep.  Safe to re-run: a finished job is skipped.
# Work happens in $WORK (default ~/sindbis_followups, NOT the Desktop folder, where long jobs have lost output);
# results are copied to $OUTROOT (default 03_results/recombination/followups_20261125) as each job finishes.
set -uo pipefail
P="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ENVB="${ENVB:-$(dirname "$(command -v python3)")}"
PY="$ENVB/python"; HY="$ENVB/hyphy"; PHI="$ENVB/Phi"
WORK="${WORK:-$HOME/sindbis_followups}"; OUTROOT="${OUTROOT:-$P/03_results/recombination/followups_20261125}"
NULLS="$P/03_results/sim_study/20261122_final/null_alignments_regenerated_20261125"
JOB="${1:-}"
for x in "$PY" "$HY" "$PHI"; do [ -x "$x" ] || { echo "STOP: missing $x"; exit 2; }; done
mkdir -p "$WORK" "$OUTROOT" || { echo "STOP: cannot create $WORK or $OUTROOT"; exit 2; }

# make_fasta OUT.fasta PARTITION NAME1[,NAME2..]   -> the final alignment without the named sequences
make_fasta() { "$PY" - "$P/FINAL_RUN/windows_rdp5/$2_final.fasta" "$1" "$3" <<'EOF'
import sys
src, dst, drop = sys.argv[1], sys.argv[2], set(sys.argv[3].split(","))
recs = []
for l in open(src):
    l = l.rstrip("\n")
    if l.startswith(">"): recs.append([l, []])
    elif l.strip(): recs[-1][1].append(l.strip())
keep = [r for r in recs if r[0][1:].split()[0] not in drop]
assert len(recs) - len(keep) == len(drop), ("names not all found", drop, len(recs), len(keep))
open(dst, "w").write("".join(h + "\n" + "".join(s) + "\n" for h, s in keep)); print("wrote", dst, len(keep), "sequences")
EOF
}

# gard_one NAME ALIGNMENT CPU   (same command as the real runs: hyphy ENV=TOLERATE_NUMERICAL_ERRORS=1 gard --type nucleotide --mode Faster)
gard_one() {
  local name="$1" aln="$2" cpu="$3"
  if [ -s "$OUTROOT/$name.json" ] && grep -q '^rc=0' "$OUTROOT/$name.done" 2>/dev/null; then echo "SKIP $name (already finished)"; return 0; fi
  local s=$(date +%s)
  "$HY" CPU="$cpu" ENV=TOLERATE_NUMERICAL_ERRORS=1 gard --type nucleotide --alignment "$aln" --mode Faster --output "$WORK/$name.json" > "$WORK/$name.log" 2>&1
  local rc=$?
  if [ $rc -eq 0 ] && [ -s "$WORK/$name.json" ]; then cp "$WORK/$name.json" "$WORK/$name.log" "$OUTROOT/"; fi
  echo "rc=$rc seconds=$(( $(date +%s) - s ))" > "$OUTROOT/$name.done"; echo "$name: rc=$rc"
}

job_phipack_loo() { "$PY" "$P/01_scripts/49_phipack_leave_one_out.py" --project "$P" --out "$WORK/phipack_loo" --work "$WORK/tmp_phi" --phi "$PHI" --workers "${PHI_WORKERS:-5}" \
                    && mkdir -p "$OUTROOT/phipack_loo" && cp "$WORK/phipack_loo/"* "$OUTROOT/phipack_loo/" && echo "phipack_loo: copied to $OUTROOT/phipack_loo"; }
job_gard_structural_noH7_noWhataroa() { make_fasta "$WORK/structural_noMG779534_noWhataroa.fasta" structural MG779534_1,NC_016961_1 \
                    && gard_one gard_structural_noMG779534_noWhataroa "$WORK/structural_noMG779534_noWhataroa.fasta" 1; }
job_gard_structural_noH7_noOL94398x() { make_fasta "$WORK/structural_noMG779534_noOL94398x.fasta" structural MG779534_1,OL943983_1,OL943984_1,OL943986_1 \
                    && gard_one gard_structural_noMG779534_noOL94398x "$WORK/structural_noMG779534_noOL94398x.fasta" 1; }
job_fubar() {
  mkdir -p "$OUTROOT/fubar_exploratory"
  for t in "BROAD nsP4" "STRICT61WHATAROA structural" "BROAD nsP123"; do
    set -- $t; tag="$1"; gene="$2"; name="fubar_$gene"
    if [ -s "$OUTROOT/fubar_exploratory/$name.json" ] && grep -q '^rc=0' "$OUTROOT/fubar_exploratory/$name.done" 2>/dev/null; then echo "SKIP $name"; continue; fi
    local s=$(date +%s)
    "$HY" CPU="${FUBAR_CPU:-2}" fubar --alignment "$P/02_intermediate/fresco_$tag/$gene/$gene.codon.fasta" --tree "$P/02_intermediate/fresco_$tag/$gene/$gene.treefile" --output "$WORK/$name.json" > "$WORK/$name.log" 2>&1
    local rc=$?; [ $rc -eq 0 ] && [ -s "$WORK/$name.json" ] && cp "$WORK/$name.json" "$WORK/$name.log" "$OUTROOT/fubar_exploratory/"
    echo "rc=$rc seconds=$(( $(date +%s) - s ))" > "$OUTROOT/fubar_exploratory/$name.done"; echo "$name: rc=$rc"
  done; }
job_gard_nsP4_rv() {
  local name=gard_nsP4_rvGDD3; if [ -s "$OUTROOT/$name.json" ] && grep -q '^rc=0' "$OUTROOT/$name.done" 2>/dev/null; then echo "SKIP $name"; return 0; fi
  local s=$(date +%s)
  "$HY" CPU=2 ENV=TOLERATE_NUMERICAL_ERRORS=1 gard --type nucleotide --alignment "$P/FINAL_RUN/windows_rdp5/nsP4_final.fasta" --mode Faster --rv GDD --rate-classes 3 --output "$WORK/$name.json" > "$WORK/$name.log" 2>&1
  local rc=$?; [ $rc -eq 0 ] && [ -s "$WORK/$name.json" ] && cp "$WORK/$name.json" "$WORK/$name.log" "$OUTROOT/"
  echo "rc=$rc seconds=$(( $(date +%s) - s ))" > "$OUTROOT/$name.done"; echo "$name: rc=$rc"; }
job_gard_planted_nsP4() {
  local A="$OUTROOT/planted_power/aln" R="$OUTROOT/planted_power/gard"; mkdir -p "$R" "$WORK/planted"
  [ -n "$(ls "$A"/nsP4_*.fasta 2>/dev/null)" ] || { echo "STOP: no planted nsP4 alignments in $A (run 01_scripts/52_planted_recombination_power.py make first)"; return 2; }
  local n=0
  for f in "$A"/nsP4_*.fasta; do
    local b=$(basename "$f" .fasta)
    if [ -s "$R/$b.json" ] && grep -q '^rc=0' "$R/$b.done" 2>/dev/null; then continue; fi
    ( local s=$(date +%s); "$HY" CPU=1 ENV=TOLERATE_NUMERICAL_ERRORS=1 gard --type nucleotide --alignment "$f" --mode Faster --output "$WORK/planted/$b.json" > "$WORK/planted/$b.log" 2>&1
      local rc=$?; [ $rc -eq 0 ] && [ -s "$WORK/planted/$b.json" ] && cp "$WORK/planted/$b.json" "$R/"; echo "rc=$rc seconds=$(( $(date +%s) - s ))" > "$R/$b.done" ) &
    n=$((n+1)); if [ $((n % 3)) -eq 0 ]; then wait; fi
  done; wait; echo "gard_planted_nsP4: finished $n runs"; }
job_gard_nsP123_noH7() { make_fasta "$WORK/nsP123_noMG779534.fasta" nsP123 MG779534_1 && gard_one gard_nsP123_noMG779534 "$WORK/nsP123_noMG779534.fasta" 2; }
job_gard_structural_null() {
  [ -s "$NULLS/structural/null/rep_005.fasta" ] || { echo "STOP: clean alignments missing in $NULLS"; return 2; }
  mkdir -p "$WORK/gard_null_structural" "$OUTROOT/gard_null_structural"
  ALN_ROOT="$NULLS" bash "$P/FINAL_RUN/run_gard_null.sh" structural 0,1,2,3,4,5 "$WORK/gard_null_structural" 1
  for f in "$WORK/gard_null_structural"/*; do b=$(basename "$f"); case "$b" in *.json) grep -q '^rc=0' "${f%.json}.done" 2>/dev/null && cp "$f" "$OUTROOT/gard_null_structural/";; *.log|*.done) cp "$f" "$OUTROOT/gard_null_structural/";; esac; done
  echo "gard_structural_null: copied to $OUTROOT/gard_null_structural"; }

job_status() { echo "== $OUTROOT"; ls -la "$OUTROOT" 2>/dev/null | awk 'NR>1{print $5, $9}'; for f in "$OUTROOT"/*.done "$OUTROOT"/gard_null_structural/*.done; do [ -f "$f" ] && echo "$(basename "$f"): $(cat "$f")"; done 2>/dev/null; }

case "$JOB" in
  phipack_loo|gard_structural_noH7_noWhataroa|gard_structural_noH7_noOL94398x|gard_nsP123_noH7|gard_structural_null|fubar|gard_nsP4_rv|gard_planted_nsP4) "job_$JOB" ;;
  all) job_phipack_loo; job_gard_structural_noH7_noWhataroa & job_gard_nsP123_noH7 & wait; job_gard_structural_null; job_status ;;
  status) job_status ;;
  *) sed -n 2,14p "$0"; exit 2 ;;
esac
