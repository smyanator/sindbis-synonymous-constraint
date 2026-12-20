#!/bin/bash
# FINAL_RUN/run_final_mac.sh -- the final analysis stages, one at a time, on the Mac.
#
# USAGE (from anywhere; it changes into the project root itself):
#   conda activate sindbis-final          # see FINAL_RUN/environment_final.yml
#   bash FINAL_RUN/run_final_mac.sh preflight
#   bash FINAL_RUN/run_final_mac.sh power        # re-derives R for the 3 final partitions and compares with the logged R
#   bash FINAL_RUN/run_final_mac.sh phipack      # PhiPack (PHI, NSS, Max Chi^2) on the 3 final alignments
#   bash FINAL_RUN/run_final_mac.sh gard         # HyPhy GARD, LONG (not timed at full size)
#   bash FINAL_RUN/run_final_mac.sh bstill       # B-STILL.  REFUSES until ANALYSIS_PLAN_syn_vs_shape.md is signed
#   bash FINAL_RUN/run_final_mac.sh fresco       # FRESCo w15 and w25. REFUSES until the plan is signed
#
# Every stage writes a log to 05_logs/final_<stage>_<timestamp>.txt and outputs to a NEW timestamped folder, so nothing
# earlier is overwritten. Nothing here reads the observed column (column 2) of any synplot_plot.txt.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 2
[ -d 01_scripts ] || { echo "cannot find the project root"; exit 2; }
ROOT=$PWD
STAGE=${1:-}
STAMP=${STAMP:-$(date +%Y%m%d_%H%M%S)}

# The three FINAL partitions (decisions D1, D9, D10). Format: TAG GENE ORIGINAL_CODON_ALIGNMENT
FINAL=(
  "STRICT61WHATAROA structural 02_intermediate/codon_aln_STRICT61_WHATAROA/structural.codon.aln.fasta"
  "BROAD nsP123 02_intermediate/codon_aln_BROAD/nsP123.codon.aln.fasta"
  "BROAD nsP4 02_intermediate/codon_aln_BROAD/nsP4.codon.aln.fasta"
)
CODON() { echo "02_intermediate/fresco_$1/$2/$2.codon.fasta"; }     # deduplicated, FRESCo-safe names
TREE()  { echo "02_intermediate/fresco_$1/$2/$2.treefile"; }

gate() {
  if grep -qE 'Signed and dated.*:[[:space:]]*_{4,}' ANALYSIS_PLAN_syn_vs_shape.md; then
    echo "REFUSING TO RUN '$STAGE'."
    echo "ANALYSIS_PLAN_syn_vs_shape.md still has a blank 'Signed and dated' line. README rule 5: write the hypothesis and sign it BEFORE"
    echo "the analysis that could confirm or contradict it. Fill in your predictions in your own words, sign and date it, then rerun."
    echo "(This is a convenience check on one line of text. It cannot judge whether the plan is complete.)"
    exit 3
  fi
}
need() { for t in "$@"; do command -v "$t" >/dev/null 2>&1 || { echo "MISSING TOOL: $t"; exit 2; }; done; }

stage_preflight() {
  echo "### preflight $(date '+%F %T')"
  need mafft iqtree hyphy Phi python3 shasum
  python3 -c "import Bio; print('biopython', Bio.__version__)" || exit 2
  echo "mafft:   $(mafft --version 2>&1 | head -1)"
  echo "iqtree:  $(iqtree --version 2>&1 | head -1)"
  echo "hyphy:   $(hyphy --version 2>&1 | head -1)"
  [ -x 99_vendor_synplot2/synplot2_macos_arm64 ] && echo "native synplot2: present" || { echo "MISSING: 99_vendor_synplot2/synplot2_macos_arm64 (build command is in the header of 01_scripts/36_rebuild_partition_synplot2.sh)"; exit 2; }
  bad=$(shasum -a 256 -c 05_logs/raw_data_sha256.txt 2>&1 | grep -vc ': OK$')
  echo "raw-data hash lines not OK: $bad (expected 0)"; [ "$bad" = "0" ] || exit 2
  for e in "${FINAL[@]}"; do set -- $e; for f in "$(CODON $1 $2)" "$(TREE $1 $2)" "$3"; do [ -s "$f" ] && echo "ok  $f" || { echo "MISSING $f"; exit 2; }; done; done
  [ -s 01_scripts/md/FRESCO_code/FRESCO.bf ] && echo "ok  FRESCO.bf" || { echo "MISSING FRESCO.bf"; exit 2; }
  if grep -qE 'Signed and dated.*:[[:space:]]*_{4,}' ANALYSIS_PLAN_syn_vs_shape.md; then echo "analysis plan: NOT SIGNED (bstill and fresco will refuse)"; else echo "analysis plan: signed line is filled"; fi
  echo "### preflight OK"
}

stage_power() {
  echo "### power re-derivation $(date '+%F %T')  (blinded: columns 3 and 4 only)"
  fails=0
  for e in "${FINAL[@]}"; do set -- $e; tag=$1; gene=$2; aln=$3
    new="CHK${STAMP}_${tag}"
    bash 01_scripts/36_rebuild_partition_synplot2.sh "$new" "$gene" "$aln" > "05_logs/final_power_${new}_${gene}.txt" 2>&1 || { echo "FAILED: $tag $gene (see 05_logs/final_power_${new}_${gene}.txt)"; fails=$((fails+1)); continue; }
    r_new=$(awk 'NR==2{print $8}' "03_results/synplot2_power/R_${new}_${gene}.tsv")
    r_old=$(awk 'NR==2{print $8}' "03_results/synplot2_power/R_${tag}_${gene}.tsv")
    ok=$(awk -v a="$r_new" -v b="$r_old" 'BEGIN{d=a-b; if(d<0)d=-d; print (d<0.002)?"PASS":"FAIL"}')
    echo "$ok  $tag $gene: R now $r_new, logged R $r_old"
    [ "$ok" = "PASS" ] || fails=$((fails+1))
  done
  echo "### power done, failures: $fails"; [ "$fails" = "0" ]
}

stage_phipack() {
  out="03_results/recombination/phipack_final_$STAMP"; mkdir -p "$out"
  echo "### PhiPack $(date '+%F %T') -> $out   (p = 0.00e+00 means p < 0.001, with 1000 permutations)"
  printf "partition\tn_sequences\tNSS_p\tMaxChi2_p\tPHI_permutation_p\tPHI_normal_p\n" > "$out/summary.tsv"
  for e in "${FINAL[@]}"; do set -- $e; tag=$1; gene=$2
    d="$out/${tag}_${gene}"; mkdir -p "$d"
    n=$(grep -c '>' "$ROOT/$(CODON $tag $gene)")
    ( cd "$d" && Phi -f "$ROOT/$(CODON $tag $gene)" -t D -p 1000 -o > phi.log 2>&1 ) || { echo "Phi failed for $tag $gene"; continue; }
    awk -v p="${tag}_${gene}" -v n="$n" '/^NSS:/{a=$2} /^Max Chi\^2:/{b=$3} /^PHI \(Permutation\)/{c=$3} /^PHI \(Normal\)/{d=$3} END{printf "%s\t%s\t%s\t%s\t%s\t%s\n",p,n,a,b,c,d}' "$d/Phi.log" >> "$out/summary.tsv"
  done
  cat "$out/summary.tsv"
}

stage_gard() {
  out="03_results/recombination/gard_final_$STAMP"; mkdir -p "$out"
  echo "### GARD $(date '+%F %T') -> $out"
  echo "NOTE: needs ENV=TOLERATE_NUMERICAL_ERRORS=1 (HyPhy stops on a 0.001-log-likelihood mismatch otherwise; verified on a slice)."
  echo "NOTE: runtime at full size was NOT measured. A 270-nt, 51-taxon slice took 13 s. Expect much longer; run it overnight."
  for e in "${FINAL[@]}"; do set -- $e; tag=$1; gene=$2
    j="$out/gard_${tag}_${gene}.json"
    echo "--- $tag $gene start $(date +%T)"
    hyphy ENV=TOLERATE_NUMERICAL_ERRORS=1 gard --type nucleotide --alignment "$ROOT/$(CODON $tag $gene)" --mode Faster --output "$j" > "$out/gard_${tag}_${gene}.log" 2>&1
    [ -s "$j" ] && echo "    wrote $j" || echo "    NO OUTPUT (see $out/gard_${tag}_${gene}.log)"
  done
}

stage_bstill() {
  gate
  out="03_results/bstill_final_$STAMP"; mkdir -p "$out"
  echo "### B-STILL $(date '+%F %T') -> $out"
  for e in "${FINAL[@]}"; do set -- $e; tag=$1; gene=$2
    j="$out/bstill_${tag}_${gene}.json"
    hyphy B-STILL --alignment "$ROOT/$(CODON $tag $gene)" --tree "$ROOT/$(TREE $tag $gene)" --output "$j" > "$out/bstill_${tag}_${gene}.log" 2>&1
    [ -s "$j" ] && echo "wrote $j" || echo "NO OUTPUT for $tag $gene (see $out/bstill_${tag}_${gene}.log)"
  done
}

stage_fresco() {
  gate
  out="03_results/fresco_final_$STAMP"; mkdir -p "$out" "02_intermediate/fresco_bf_$STAMP"
  echo "### FRESCo $(date '+%F %T') -> $out   (p-values are UNCORRECTED; correct with 01_scripts/25_correct_fresco.py)"
  for e in "${FINAL[@]}"; do set -- $e; tag=$1; gene=$2
    for w in 15 25; do
      bf="02_intermediate/fresco_bf_$STAMP/runFRESCO_${gene}_w${w}.bf"
      python3 FINAL_RUN/make_fresco_bf.py "$(CODON $tag $gene)" "$(TREE $tag $gene)" "$w" "$bf" > /dev/null || exit 2
      echo "--- $tag $gene w=$w start $(date +%T)"
      hyphy "$bf" > "$out/fresco_${gene}_w${w}.tsv" 2> "05_logs/final_fresco_${gene}_w${w}_$STAMP.err"
      sed -n 2p "$out/fresco_${gene}_w${w}.tsv" | grep -q '^#window_start' && echo "    ok: $out/fresco_${gene}_w${w}.tsv" || echo "    BAD OUTPUT (see 05_logs/final_fresco_${gene}_w${w}_$STAMP.err)"
    done
  done
}

case "$STAGE" in
  preflight|power|phipack|gard|bstill|fresco)
    "stage_$STAGE" 2>&1 | tee "05_logs/final_${STAGE}_${STAMP}.txt"; exit "${PIPESTATUS[0]}" ;;
  *) sed -n '2,18p' "$0"; exit 2 ;;
esac
