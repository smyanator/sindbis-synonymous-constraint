# Sindbis synonymous-constraint calibration

Code, summary results, and figures for a calibration and power study of sliding-window
synonymous-constraint scans in the Sindbis virus (SINV) genome.

The study asks how much synonymous constraint a comparative window scan can actually
detect in a dataset of this depth. Constraint-free alignments are simulated under
codon-substitution models fitted to each genome partition, window thresholds are
calibrated against those simulations, and synthetic constraint of known strength and
width is planted to measure recovery.

**No empirical constraint scan is reported.** The observed synonymous counts remain
blinded pending pre-registration lock; all calibration here was carried out without
reading them.

## Layout

| Path | Contents |
|---|---|
| `00_raw_data/` | Input sequence alignments and metadata. Treat as read-only. |
| `01_scripts/` | Numbered analysis pipeline, run in order. |
| `03_results/` | Summary tables, thresholds and reports cited by the manuscript. |
| `04_figures/` | Final figures and the CSV data they are drawn from. |
| `05_logs/` | Run logs for the analyses above. |
| `config_*.json` | Simulation configs; paths are relative to the repository root. |
| `run_pipeline.sh` | Driver for the main analysis chain. |

## Running it

Requires Python 3.11 with NumPy and SciPy, plus IQ-TREE 3.1.4 and HyPhy 2.5.104 on the
path. Reported analyses were run on macOS arm64 with NumPy 2.4.6 and SciPy 1.17.1.

```sh
./run_pipeline.sh
```

Scripts are numbered in execution order. `01_validate_dataset.py` applies the dataset
quality gate, `06_build_scenario.py` builds the inclusion scenarios,
`15_verify_orfs_and_tf.py` checks ORF and transframe coordinates,
`29_prep_synplot2_input.py` prepares synplot2 input from the ML trees,
`41_sim_engine.py` and `42_sim_study.py` run the simulation study, and
`44_summarize_sim_study.py` produces the summary tables and figure data.

`41_sim_engine_dinuc.txt` and `42_sim_study_dinuc.txt` are unified diffs against the
corresponding scripts. Apply them to reproduce the CpG/UpA dinucleotide-selection null
reported in `03_results/sim_study/dinuc_null_20261215/`.

`55_window_scan_unblinded.py` is the pre-registered empirical scan. **It has not been
run.** It refuses to execute until the analysis plan carries a signed, dated commitment
and written predictions, and it records every read of the observed column in a ledger so
that the same file cannot be read twice. It is included to document the pre-registration
machinery, not because any empirical scan has taken place.

## What is not here

Per-replicate simulation records, intermediate alignments and trees, OpenRDP run outputs
and the reduced-null replicate set run to about 1 GB and are not tracked. They are
available from the author on request.

synplot2 is not redistributed here. Its author's terms do not permit redistribution;
obtain it from https://github.com/AndrewFirth12/synplot2 and build it from source.

<<<<<<< Updated upstream
Several internal working documents are referred to by the scripts and the step
instructions but are not part of this repository: the project roadmap, the lab
notebook, the pre-registration analysis plan, the broadening result note, the
outreach correspondence, and the `FINAL_RUN/` driver scripts. Where a script
cites one, it is marked "not included here".
=======
## License
>>>>>>> Stashed changes

Two consequences are worth stating plainly. `55_window_scan_unblinded.py` reads
the analysis plan before it will run, so from a clean clone its gate cannot pass
and no empirical scan can be produced. And `49_phipack_leave_one_out.py` reads
alignments from `FINAL_RUN/windows_rdp5/`, so it cannot run here either. Both are
expected: no empirical constraint scan is reported in this work.

Exploratory analyses that the manuscript does not report — FRESCo scans, RNA structure
support work and record-provenance tables — are deliberately excluded so that everything
in this repository corresponds to a claim in the paper.

## License

Code in `01_scripts/` and `run_pipeline.sh` is MIT licensed (`LICENSE`).
Data, figures and results in `00_raw_data/`, `03_results/`, `04_figures/` and `05_logs/`
are released under CC BY 4.0 (`LICENSE-data`).
