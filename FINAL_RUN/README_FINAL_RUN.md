# FINAL_RUN: what is in this package and how to run it (2026-11-10)

> Paths such as `02_intermediate/`, `03_results/` and `05_logs/` are working
> directories these scripts create as they run. They are not tracked in this
> repository, and you do not need to create them yourself.


## Read this first
"The final validation" turned out to be more than one run, and one result changed what "final" means.

1. **Recombination is not settled.** PhiPack's NSS and Max Chi² tests flag all three final alignments; its PHI test and the in-house screen (script 33) do not. See
   `03_results/recombination/PHIPACK_RESULT_20261110.md`. Until the null simulation, GARD and RDP5 are in, do not write "no recombination" anywhere.
2. **The project's own harness (`31_validate_all.py`) does not check the final partitions.** It validates the older STRICT synplot2 runs. Its T1 check also calls a Linux
   binary, so on the Mac run it only with `--quick`. I did not edit it. The package's `power` stage is what re-checks the final partitions.
3. **Two things you need to do come before any unblinded analysis:** sign `ANALYSIS_PLAN_syn_vs_shape.md` (predictions in your own words) and write the notebook entries. The `bstill` and `fresco` stages refuse until the signed line is filled in.

## What was tested, and what was not

| Stage | What it does | Tested by me? | Notes |
|---|---|---|---|
| `preflight` | tools, versions, raw-data hashes, input files, plan status | Yes, passes | |
| `power` | rebuilds trees, pairs and synplot2 for the 3 final partitions, compares R with the logged R | Yes, 3 of 3 PASS | structural 1.6745, nsP123 1.7532, nsP4 1.9639 against 1.9641 logged. nsP4's tree varies slightly run to run. Blinded: columns 3 and 4 only |
| `phipack` | PHI, NSS, Max Chi² on the 3 final alignments | Yes | p-values vary by a few thousandths between runs (no seed option) |
| `gard` | HyPhy GARD, nucleotide, `--mode Faster` | **Smoke test only** (270 nt, 51 taxa, 13 s) | Needs `ENV=TOLERATE_NUMERICAL_ERRORS=1`; without it HyPhy stops on a 0.001 likelihood mismatch. **Full-size runtime unknown; run overnight** |
| `bstill` | HyPhy B-STILL on the 3 final alignments with their trees | **Smoke test only** (same slice, 10 s, valid JSON) | Refuses until the plan is signed. Full-size run and interpretation not done |
| `fresco` | FRESCo at windows 15 and 25 | **Smoke test only** (slice, 33 s, valid output format) | Refuses until the plan is signed. Batch files are generated at run time because the ones from script 21 have stale absolute paths |
| RDP5 | Windows | Not run (Windows only) | `windows_rdp5/` has the files and instructions |

## Exact commands (Mac, from any folder)
```
conda env create -f FINAL_RUN/environment_final.yml      # once; or reuse the 'phylo' environment that was used for the tests
conda activate sindbis-final
cd /path/to/this/repository
bash FINAL_RUN/run_final_mac.sh preflight
bash FINAL_RUN/run_final_mac.sh power
bash FINAL_RUN/run_final_mac.sh phipack
bash FINAL_RUN/run_final_mac.sh gard        # long
# after you have signed ANALYSIS_PLAN_syn_vs_shape.md and written the notebook entries:
bash FINAL_RUN/run_final_mac.sh bstill
bash FINAL_RUN/run_final_mac.sh fresco
```
Each stage writes `05_logs/final_<stage>_<timestamp>.txt` and a new timestamped output folder. Nothing earlier is overwritten. If a stage prints `REFUSING` or `MISSING`, it stopped on purpose; read the message.

## Windows (RDP5)
Copy `FINAL_RUN/windows_rdp5/` (or the zip) to the Windows machine and follow `WINDOWS_RDP5_INSTRUCTIONS.md`. Write your decision rule in the notebook first.

## NOT in this package (still to do before the paper)
1. **Null simulation** (decision D6, version 1: nothing planted; version 2: planted constraint). Not built. It is what calibrates PhiPack's NSS and Max Chi², and it is the power figure the paper needs.
2. **The unblinded synplot2 z-scan** on the observed column, and the TF gate before and after broadening. Not written. It needs a script that applies Firth's window statistic to column 2; write it only after the plan is signed.
3. **Correction of the final FRESCo p-values** with `01_scripts/25_correct_fresco.py` (`--fresco-dir 03_results/fresco_final_<stamp> --windows 15,25`). I have not run it on final outputs. Decide in writing whether BH is pooled over the 6 final scans, and run its `--validate` first.
4. **Interpretation** of B-STILL and FRESCo output.
5. **Yours:** sign the plan, notebook entries, JEI's preprint policy, co-author consent, permissions to cite Firth, Moss, Pond and Heise, senior author (parked), commit to git.

## Known problems found while building this
- Every `runFRESCO_*.bf` in `02_intermediate/` has absolute paths into folders that no longer exist (older ones point at `.../Research_Projects/Sindbis/...`), so they cannot run from the current location. The runner regenerates them.
- `01_scripts/36_rebuild_partition_synplot2.sh` was fixed to pass the right FRESCo path for future builds. The three final partitions were built before that fix, so their stored batch files are still the broken ones. Use the runner.
- Structural tree length changes from 1.88 to 2.16 when the two frameshifted sequences are removed (cause untested). Use one consistent set in Methods.
