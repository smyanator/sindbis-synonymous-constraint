# Sindbis synonymous-constraint calibration

A pipeline for calibrating sliding-window synonymous-constraint scans against
codon-model simulations, and for measuring what such a scan can detect in a
given alignment.

The method asks a question you should answer before trusting any constraint
scan: given this alignment's depth and divergence, how much synonymous
constraint would an element need before the scan could see it? It answers by
simulating constraint-free alignments under a codon model fitted to your data,
calibrating window thresholds against those simulations, then planting
synonymous constraint of known strength and width and measuring how often the
scan recovers it.

This repository holds the pipeline, not a dataset. It was written for Sindbis
virus, but nothing in it is specific to Sindbis: run it on any set of
codon-aligned viral coding sequences.

## What you need to supply

| Input | Format | Notes |
|---|---|---|
| Coding sequences | FASTA, nucleotide | Near-complete genomes of one virus species. One record per sequence; the header's first token is used as the taxon name. |
| Sequence metadata | CSV | One row per accession. The pipeline reads `accession`, `length`, `country`, `collection_date` and `host`. Extra columns are ignored. |
| Outgroup sequences | FASTA, nucleotide | Optional. One or two related species, to raise tree length. Supplied as separate files, not merged into the main set. |
| GenBank flatfile | `.gb` | Optional. Needed only for the record-provenance audit in `05_flag_record_quality.py` and `13_provenance_audit.py`. |

Sequences must be coding regions you can align in frame. The pipeline splits
the genome into partitions you define, and every partition is treated as a
codon alignment: length divisible by three, no internal stop codons, gaps in
whole codons. `15_verify_orfs_and_tf.py` checks ORF coordinates against the
reference sequence before anything else runs.

Scale: the method is designed for tens of sequences, not thousands. Pairwise
steps are O(n²), and above the threshold set in `01_validate_dataset.py` the
divergence estimate is taken from a seeded random subsample.

## Dependencies

Python 3.11 with NumPy and SciPy. Biopython for the metadata and alignment
scripts. IQ-TREE 3.1.4 for tree inference and the codon-model fits. HyPhy
2.5.104 for GARD. PhiPack for the recombination screen. MAFFT for alignment.

`FINAL_RUN/environment_final.yml` pins the versions the reported analyses used.

synplot2 is not included here. Its author does not permit redistribution;
obtain it from https://github.com/AndrewFirth12/synplot2 and build it from
source. The scripts expect the compiled binary's path in the config file.

## Running it

Scripts are numbered in execution order. Run them from the repository root.

```sh
# 1. Does your dataset support the analysis at all?
python3 01_scripts/01_validate_dataset.py your_sequences.fasta

# 2. Audit record quality, then build an inclusion scenario
python3 01_scripts/05_flag_record_quality.py your_sequences.fasta
python3 01_scripts/06_build_scenario.py --help

# 3. Verify ORF coordinates against your reference
python3 01_scripts/15_verify_orfs_and_tf.py

# 4. Prepare synplot2 input from a codon alignment and its ML tree
python3 01_scripts/29_prep_synplot2_input.py

# 5. Power constant R, computed from the null model alone
python3 01_scripts/30_firth_power_table.py

# 6. Simulation study: null thresholds and power curves
python3 01_scripts/42_sim_study.py run --config your_config.json --out results/
python3 01_scripts/44_summarize_sim_study.py --in results/
```

Step 1 applies pass/fail thresholds set before you see your data. It will fail
on a shallow dataset, which is the point: the thresholds and the reasoning
behind each are at the top of the file, and you should read them before
changing any of them.

Step 6 is the expensive one. Budget a few hours per partition at 200
replicates, considerably more at 1,000.

`FINAL_RUN/run_sim_study.sh` and `FINAL_RUN/run_final_mac.sh` show the exact
invocations used for the reported analyses. Copy a config from
`config_dinuc_20261215.json` and edit the paths.

## Configuration

`config_*.json` files hold partition definitions, fitted model parameters, the
synplot2 binary path and the random seed. Paths are relative to the repository
root. Keep the seed fixed: an unseeded run cannot be checked by anyone,
including you.

## What you get

`44_summarize_sim_study.py` writes a summary table of detection rates per
partition and constraint level, a JSON file of null thresholds per partition
and window width, and the power figure. Thresholds are partition-specific by
design; a single genome-wide cutoff is what the method exists to argue against.

## What is not here

No dataset. The sequences, metadata and intermediate alignments behind the
published analyses are not in this repository, and neither are the per-replicate
simulation records. Bring your own data.

No empirical constraint scan. `55_window_scan_unblinded.py` refuses to run
until an analysis plan carries a signed, dated commitment and written
predictions, and it records every read of the observed column so the same file
cannot be read twice. That plan is not included, so the gate cannot pass from a
clean clone. This is deliberate.

## License

Code is MIT licensed (`LICENSE`). Documentation and configuration are released
under CC BY 4.0 (`LICENSE-data`).
