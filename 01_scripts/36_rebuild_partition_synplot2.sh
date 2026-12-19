#!/bin/bash
# 36_rebuild_partition_synplot2.sh -- one partition, from codon alignment to synplot2 power (R), BLINDED.
#
# Why this exists (2026-11-10)
#   Decisions D1 and D9 need three rebuilds that the earlier runs do not cover:
#     STRICT61  structural without OM179803.1 and MG679378.1 (shared 61-nt frameshift)
#     BROAD     nsP123 and nsP4 with Aura NC_003900.1 and Whataroa NC_016961.1 added
#   This script does the same chain as the 2026-11-10 STRICT runs, for any partition.
#
# USAGE (from the project root; needs iqtree and python3 with Biopython on PATH)
#   bash 01_scripts/36_rebuild_partition_synplot2.sh TAG GENE ALIGNMENT [ACC1,ACC2,...] \
#        | tee 05_logs/36_TAG_GENE_20261110.txt
#   e.g.  bash 01_scripts/36_rebuild_partition_synplot2.sh STRICT61 structural \
#             02_intermediate/codon_aln_STRICT/structural.codon.aln.fasta OM179803.1,MG679378.1
#         bash 01_scripts/36_rebuild_partition_synplot2.sh BROAD nsP123 \
#             02_intermediate/codon_aln_BROAD/nsP123.codon.aln.fasta
#
# The chain, step by step
#   0. (optional) remove the listed accessions from the alignment and save the result.
#   1. 21_prep_fresco_input.py --codon-aln : collapses exact duplicates, sanitizes names, writes
#      FRESCo batch files for windows 15 and 25 (the declared windows).
#   2. IQ-TREE, ModelFinder (-m MFP), on the deduplicated alignment. Seed fixed, 4 threads.
#      NOTE: the earlier STRICT trees used 1 thread and a random seed, so they are not bit-for-bit
#      reproducible against these. Tree length and R should be compared across partitions only
#      when every partition is rerun with this same script.
#   3. 29_prep_synplot2_input.py : builds pairs.txt (a closed tour through the tree) for synplot2.
#   4. synplot2 (Firth). Needs a native binary; see SYNPLOT2 below.
#   5. R = mean(expected) / RMS(sd), from synplot_plot.txt columns 3 and 4 only.
#
# Blinding
#   synplot_plot.txt column 2 is the observed value. Nothing here reads it. Step 5 indexes
#   columns 3 and 4 only. Do not open synplot_plot.txt until the analysis plan is signed.
#
# synplot2 binary
#   99_vendor_synplot2/synplot2 is a Linux aarch64 ELF and cannot run on macOS. Build a native copy from
#   Firth's source (never commit it; the folder is gitignored):
#     g++ -O2 -isysroot /Library/Developer/CommandLineTools/SDKs/MacOSX15.4.sdk \
#         -o 99_vendor_synplot2/synplot2_macos_arm64 99_vendor_synplot2/synplot2.cxx
#   (the default MacOSX27.0 SDK in the Command Line Tools fails in tapi.) Override with SYNPLOT2=/path.
set -euo pipefail

if [ "$#" -lt 3 ]; then
  echo "usage: $0 TAG GENE ALIGNMENT [ACC1,ACC2,...]" >&2; exit 2
fi
TAG=$1; GENE=$2; ALN=$3; DROP=${4:-}
[ -d 01_scripts ] || { echo "run from the project root" >&2; exit 2; }
SYNPLOT2=${SYNPLOT2:-99_vendor_synplot2/synplot2_macos_arm64}
[ -x "$SYNPLOT2" ] || { echo "no native synplot2 at $SYNPLOT2 (see header for the build command)" >&2; exit 2; }
SYNPLOT2=$(cd "$(dirname "$SYNPLOT2")" && pwd)/$(basename "$SYNPLOT2")   # absolute, because step 4 changes directory

FR=02_intermediate/fresco_$TAG/$GENE
SP=02_intermediate/synplot2_$TAG/$GENE
RES=03_results/synplot2_power
mkdir -p "$FR" "$SP" "$RES"

echo "### $TAG $GENE  $(date '+%F %T')"

# 0. optional removal of accessions
if [ -n "$DROP" ]; then
  mkdir -p "02_intermediate/codon_aln_$TAG"
  NEW="02_intermediate/codon_aln_$TAG/$GENE.codon.aln.fasta"
  python3 -I - "$ALN" "$NEW" "$DROP" <<'EOF'
import sys
from Bio import SeqIO
src, dst, drop = sys.argv[1], sys.argv[2], set(sys.argv[3].split(","))
recs = list(SeqIO.parse(src, "fasta"))
missing = drop - {r.id for r in recs}
if missing:
    sys.exit(f"accessions not in alignment: {sorted(missing)}")
keep = [r for r in recs if r.id not in drop]
SeqIO.write(keep, dst, "fasta")
print(f"removed {sorted(drop)}: {len(recs)} -> {len(keep)} sequences, wrote {dst}")
EOF
  ALN=$NEW
fi

# 1. prepare
# --fresco must point at the real FRESCO.bf: script 21 bakes an ABSOLUTE path into every runFRESCO_*.bf, and its
# default (FRESCO_code/FRESCO.bf from the project root) does not exist. The batch files written by the first
# version of this script therefore cannot run; FINAL_RUN/run_final_mac.sh regenerates them at run time.
python3 -I 01_scripts/md/21_prep_fresco_input.py --aln "$ALN" --codon-aln --gene-name "$GENE" \
    --fresco 01_scripts/md/FRESCO_code/FRESCO.bf --windows 15,25 --out "$FR"

# 2. tree
echo "### iqtree  $(date +%T)"
iqtree -s "$FR/$GENE.codon.fasta" -m MFP -T 4 --seed 20261110 --prefix "$FR/$GENE" -redo -quiet

# 3. synplot2 inputs
echo "### script 29  $(date +%T)"
python3 -I 01_scripts/29_prep_synplot2_input.py --aln "$FR/$GENE.codon.fasta" --tree "$FR/$GENE.treefile" --out "$SP"

# 4. synplot2
echo "### synplot2  $(date +%T)"
( cd "$SP" && "$SYNPLOT2" pairs.txt > run.log 2>&1 )
NPAIRS=$(grep -c 'Processing sequence pair' "$SP/run.log" || true)
NTAXA=$(tr ' ' '\n' < "$SP/pairs.txt" | sort -u | grep -c . || true)
echo "pairs processed: $NPAIRS | taxa in tour: $NTAXA | plot rows: $(grep -c . "$SP/synplot_plot.txt")"
[ "$NPAIRS" = "$NTAXA" ] || { echo "FAIL: pairs processed != taxa in tour" >&2; exit 1; }

# 5. blinded R and tree summary
python3 -I - "$TAG" "$GENE" "$FR" "$SP" "$RES" <<'EOF'
import hashlib, math, re, sys
tag, gene, fr, sp, res = sys.argv[1:6]
expected, sd = [], []
for line in open(f"{sp}/synplot_plot.txt"):
    f = line.split()
    if len(f) >= 4:                      # columns: codon, observed, expected, sd. Index 1 (observed) is never used.
        expected.append(float(f[2])); sd.append(float(f[3]))
n = len(expected)
R = (sum(expected) / n) / math.sqrt(sum(x * x for x in sd) / n)
iq = open(f"{fr}/{gene}.iqtree").read()
tl = re.search(r"Total tree length \(sum of branch lengths\): ([\d.]+)", iq).group(1)
model = re.search(r"Best-fit model according to BIC: (\S+)", iq).group(1)
nseq = re.search(r"sequences after dereplication: (\d+)", open(f"{fr}/prep_log.txt").read()).group(1)
print(f"RESULT {tag} {gene}: sequences={nseq} codons={n} ML_tree_length={tl} model={model} R={R:.4f}")
rows = []
for w in (15, 25):
    z = math.sqrt(w) * R * 0.3
    d2 = 1 - 2 / (math.sqrt(w) * R); d3 = 1 - 3 / (math.sqrt(w) * R)
    print(f"  w={w}: z at obs/exp 0.7 = {z:.2f} | min detectable obs/exp z=2 {d2:.3f}, z=3 {d3:.3f}")
    rows.append(f"{tag}\t{gene}\t{w}\t{nseq}\t{n}\t{tl}\t{model}\t{R:.4f}\t{z:.3f}\t{d2:.3f}\t{d3:.3f}")
with open(f"{res}/R_{tag}_{gene}.tsv", "w") as fh:
    fh.write("tag\tgene\twindow\tsequences\tcodons\tml_tree_length\tmodel\tR\tz_at_obsexp_0.7\tmin_obsexp_z2\tmin_obsexp_z3\n")
    fh.write("\n".join(rows) + "\n")
for name in ("synplot_data.txt", "synplot_plot.txt", "pairs.txt"):
    print(f"  sha256 {name}: {hashlib.sha256(open(f'{sp}/{name}','rb').read()).hexdigest()}")
EOF
echo "### done  $(date +%T)"
