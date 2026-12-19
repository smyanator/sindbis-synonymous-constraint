# Dinucleotide-Selection Null & Power Study (1,000 Replicates per Cell)

- **Date**: 2026-12-15
- **Git SHA**: `66c24ae755ce78bb89735a3946a657c8c9c27931`
- **Config**: `config_dinuc_20261215.json` (seed `20261122`; fitted MGK+F3X4+I+G4 parameters from `03_results/sim_study/20261122_final/config_run.json` plus intra-codon weights `nsP123`: `phi_cpg=0.6209`, `phi_upa=0.6845`; `nsP4`: `phi_cpg=0.8094`, `phi_upa=0.8058`; `structural`: `phi_cpg=0.5551`, `phi_upa=0.6691`)
- **Dinucleotide output**: `03_results/sim_study/dinuc_null_20261215/study.jsonl` (24,000 `ok` records, 0 errors: 1,000 replicates across 3 partitions x 8 versions)
- **Baseline files**: 1,000-replicate baseline null in `03_results/sim_study/reduced_nulls_20261129/study_null1000_20261129.jsonl` (`nsP123`, `nsP4`, `structural`, 1,000 `ok` null replicates each); baseline planted power arms in `03_results/sim_study/20261122_final/study.jsonl` (200 `ok` replicates per version/partition)

## Plain-Language Verdict on Published Table 2

1. **Table 2 stands as published within 95% bootstrap sampling uncertainty.** Across all 18 partition x window x statistic cells at 1,000 replicates, no shift exceeds either the baseline or dinucleotide 95% bootstrap CI width, and 17 of 18 cells have paired 1,000-replicate difference CIs covering zero.
2. **Adding intra-codon dinucleotide selection did not raise any genome-wide null threshold.** For the primary 15-codon 5% FWER threshold (`q95`):
   - `structural`: `3.308` [3.257, 3.363] baseline vs `3.320` [3.252, 3.362] dinuc (`+0.013`, paired 1,000-rep CI `[-0.066, +0.065]`); unchanged.
   - `nsP4`: `3.390` [3.336, 3.482] baseline vs `3.354` [3.283, 3.439] dinuc (`-0.036`, paired 1,000-rep CI `[-0.136, +0.041]`); unchanged within noise.
   - `nsP123`: `3.716` [3.659, 3.772] baseline vs `3.622` [3.567, 3.665] dinuc (`-0.094`, within the 0.114 baseline / 0.098 dinuc CI widths and with overlapping unpaired CIs at `3.659..3.665`, though the shared-seed paired 1,000-rep CI `[-0.166, -0.034]` is slightly negative). If updating `nsP123` 15-codon `q95` to the dinucleotide-calibrated 1,000-replicate value, `3.716` (published 1,000-rep) or `3.77` (published 200-rep primary) would move down slightly to `3.622`; because this shift is small (`-0.094`) and moves *downward* (making detection slightly less conservative rather than invalidating positive calls), keeping published Table 2 is safe.
3. **Critical Caveat (Intra-Codon vs Codon-Boundary Selection):** The patch (`dinuc_selection` in `01_scripts/41_sim_engine.py`) only applies `phi_cpg` and `phi_upa` to CpG and UpA dinucleotides *inside* a codon (positions 1-2 and 2-3). Real CpG/UpA depletion in alphaviruses is strongest across *codon boundaries* (position 3 of codon *i* followed by position 1 of codon *i+1*, where synonymous third-position transitions directly create or avoid CpG/UpA). Because a site-independent 61-codon simulator cannot model codon-boundary dinucleotides, these thresholds and power numbers represent a **lower bound on the dinucleotide effect, not all of it**.

## Table 1 (Step 3): Genome-Wide Null Thresholds (1,000 Replicates per Partition)

Bootstrap 95% CIs use 2,000 nonparametric resamples over the 1,000 replicates (fixed seed `20261215`). Both `study_null1000_20261129.jsonl` and `dinuc_null_20261215/study.jsonl` share the same replicate RNG seeds (`rep_rng(20261122, part, 'null', rep)`) on their first 200 replicates (and in fact across all 1,000 replicates `0..999`, verified by identical planted-window coordinates). Therefore, both the full 1,000-vs-1,000 difference (with paired 1,000-rep bootstrap CI) and the paired difference on the first 200 shared-seed replicates are shown.

| Partition | Window | Statistic | Baseline 1,000 [95% CI] | Dinuc 1,000 [95% CI] | 1,000-rep diff [paired 95% CI] | Paired diff (first 200) [95% CI] | Shift vs noise |
|---|---:|---|---|---|---|---|---|
| `nsP123` | 15 codons | `q95` | 3.716 [3.659, 3.772] | 3.622 [3.567, 3.665] | -0.094 [-0.168, -0.034] | -0.200 [-0.395, +0.047] | Inside unpaired CI width (0.114/0.097), paired 1,000 CI < 0 |
| `nsP123` | 15 codons | `q99` | 4.122 [3.967, 4.289] | 3.952 [3.835, 4.217] | -0.170 [-0.345, +0.165] | +0.015 [-0.454, +0.341] | Inside noise (|diff| < CI width; paired CI covers 0) |
| `nsP123` | 15 codons | `P(any z >= 3)` | 47.6% [44.4%, 50.9%] | 47.6% [44.6%, 50.7%] | +0.0 pp [-3.7 pp, +4.1 pp] | -9.0 pp [-17.5 pp, -1.0 pp] | Inside noise (|diff| < CI width; paired CI covers 0) |
| `nsP123` | 25 codons | `q95` | 3.678 [3.589, 3.723] | 3.602 [3.527, 3.711] | -0.076 [-0.155, +0.053] | -0.310 [-0.586, +0.025] | Inside noise (|diff| < CI width; paired CI covers 0) |
| `nsP123` | 25 codons | `q99` | 4.073 [3.932, 4.162] | 4.027 [3.892, 4.195] | -0.045 [-0.194, +0.182] | +0.086 [-0.532, +0.478] | Inside noise (|diff| < CI width; paired CI covers 0) |
| `nsP123` | 25 codons | `P(any z >= 3)` | 40.9% [37.8%, 44.0%] | 38.7% [35.6%, 41.9%] | -2.2 pp [-5.8 pp, +1.7 pp] | -5.5 pp [-13.0 pp, +2.0 pp] | Inside noise (|diff| < CI width; paired CI covers 0) |
| `nsP4` | 15 codons | `q95` | 3.390 [3.336, 3.481] | 3.354 [3.283, 3.439] | -0.036 [-0.137, +0.041] | +0.019 [-0.159, +0.150] | Inside noise (|diff| < CI width; paired CI covers 0) |
| `nsP4` | 15 codons | `q99` | 3.747 [3.586, 3.825] | 3.704 [3.638, 3.868] | -0.043 [-0.151, +0.185] | +0.094 [-0.115, +0.317] | Inside noise (|diff| < CI width; paired CI covers 0) |
| `nsP4` | 15 codons | `P(any z >= 3)` | 18.4% [16.0%, 20.9%] | 16.8% [14.4%, 19.1%] | -1.6 pp [-4.0 pp, +0.9 pp] | +2.0 pp [-4.0 pp, +7.0 pp] | Inside noise (|diff| < CI width; paired CI covers 0) |
| `nsP4` | 25 codons | `q95` | 3.314 [3.207, 3.371] | 3.246 [3.190, 3.287] | -0.068 [-0.127, +0.035] | -0.033 [-0.215, +0.165] | Inside noise (|diff| < CI width; paired CI covers 0) |
| `nsP4` | 25 codons | `q99` | 3.633 [3.566, 3.749] | 3.617 [3.483, 3.763] | -0.016 [-0.155, +0.109] | +0.051 [-0.189, +0.191] | Inside noise (|diff| < CI width; paired CI covers 0) |
| `nsP4` | 25 codons | `P(any z >= 3)` | 13.2% [11.2%, 15.3%] | 11.8% [9.9%, 13.8%] | -1.4 pp [-3.7 pp, +0.7 pp] | +0.0 pp [-5.5 pp, +5.5 pp] | Inside noise (|diff| < CI width; paired CI covers 0) |
| `structural` | 15 codons | `q95` | 3.308 [3.257, 3.363] | 3.320 [3.252, 3.362] | +0.013 [-0.065, +0.065] | +0.072 [-0.145, +0.192] | Inside noise (|diff| < CI width; paired CI covers 0) |
| `structural` | 15 codons | `q99` | 3.589 [3.481, 3.687] | 3.589 [3.481, 3.684] | -0.000 [-0.149, +0.129] | +0.015 [-0.250, +0.423] | Inside noise (|diff| < CI width; paired CI covers 0) |
| `structural` | 15 codons | `P(any z >= 3)` | 18.1% [15.8%, 20.4%] | 18.3% [15.9%, 20.6%] | +0.2 pp [-2.9 pp, +3.2 pp] | +0.5 pp [-6.5 pp, +7.5 pp] | Inside noise (|diff| < CI width; paired CI covers 0) |
| `structural` | 25 codons | `q95` | 3.304 [3.241, 3.397] | 3.277 [3.213, 3.363] | -0.027 [-0.128, +0.055] | +0.044 [-0.299, +0.333] | Inside noise (|diff| < CI width; paired CI covers 0) |
| `structural` | 25 codons | `q99` | 3.646 [3.586, 3.791] | 3.708 [3.588, 3.803] | +0.062 [-0.117, +0.174] | +0.166 [-0.149, +0.311] | Inside noise (|diff| < CI width; paired CI covers 0) |
| `structural` | 25 codons | `P(any z >= 3)` | 14.7% [12.5%, 17.0%] | 15.1% [13.0%, 17.3%] | +0.4 pp [-2.3 pp, +3.1 pp] | -0.5 pp [-6.5 pp, +5.5 pp] | Inside noise (|diff| < CI width; paired CI covers 0) |

Simulated null `R` (1,000 replicates): `nsP123` `1.6848` baseline vs `1.6576` dinuc (`-1.61%`); `nsP4` `1.9021` baseline vs `1.8894` dinuc (`-0.67%`); `structural` `1.6654` baseline vs `1.6319` dinuc (`-2.01%`).

## Table 2 (Step 4): Planted-Window Power Simulated Under Dinucleotide Selection

Each arm is evaluated against its own 1,000-replicate 15-codon `q95` threshold (`nsP123`: `3.7160` baseline vs `3.6220` dinuc; `nsP4`: `3.3895` vs `3.3540`; `structural`: `3.3076` vs `3.3204`). Note on precision: the baseline planted arm (`20261122_final/study.jsonl`) has **200 replicates per version** (`1,000` planted windows in `nsP123`/`nsP4`; `1,200` planted windows in `structural`, combining 5 random 15-codon `W15` windows and 1 31-codon `TF` window per replicate), whereas the dinuc arm has **1,000 replicates per version** (`5,000` windows in `nsP123`/`nsP4`; `6,000` in `structural`). Because precision is limited by the 200-replicate baseline arm, a separate Wilson 95% binomial CI is reported on each arm rather than one CI on the difference.

### Table 2a: All entries in `rec['regions']` (`W15` in `nsP123`/`nsP4`; `TF` + `W15` in `structural`)

| Partition | Version | Baseline k/N | Baseline power [95% CI] | Dinuc k/N | Dinuc power [95% CI] | Diff (pp) |
|---|---|---:|---|---:|---|---:|
| `nsP123` | `syn:0.8` | 0/1000 | 0.00% [0.00%, 0.38%] | 1/5000 | 0.02% [0.00%, 0.11%] | +0.02 |
| `nsP123` | `syn:0.65` | 1/1000 | 0.10% [0.02%, 0.56%] | 6/5000 | 0.12% [0.06%, 0.26%] | +0.02 |
| `nsP123` | `syn:0.5` | 14/1000 | 1.40% [0.84%, 2.34%] | 63/5000 | 1.26% [0.99%, 1.61%] | -0.14 |
| `nsP123` | `syn:0.35` | 78/1000 | 7.80% [6.29%, 9.63%] | 413/5000 | 8.26% [7.53%, 9.06%] | +0.46 |
| `nsP123` | `syn:0.2` | 466/1000 | 46.60% [43.53%, 49.70%] | 2294/5000 | 45.88% [44.50%, 47.26%] | -0.72 |
| `nsP123` | `prot:0.5` | 0/1000 | 0.00% [0.00%, 0.38%] | 0/5000 | 0.00% [0.00%, 0.08%] | +0.00 |
| `nsP123` | `prot:0.2` | 0/1000 | 0.00% [0.00%, 0.38%] | 0/5000 | 0.00% [0.00%, 0.08%] | +0.00 |
| `nsP4` | `syn:0.8` | 2/1000 | 0.20% [0.05%, 0.73%] | 6/5000 | 0.12% [0.06%, 0.26%] | -0.08 |
| `nsP4` | `syn:0.65` | 4/1000 | 0.40% [0.16%, 1.02%] | 10/5000 | 0.20% [0.11%, 0.37%] | -0.20 |
| `nsP4` | `syn:0.5` | 18/1000 | 1.80% [1.14%, 2.83%] | 63/5000 | 1.26% [0.99%, 1.61%] | -0.54 |
| `nsP4` | `syn:0.35` | 63/1000 | 6.30% [4.95%, 7.98%] | 368/5000 | 7.36% [6.67%, 8.12%] | +1.06 |
| `nsP4` | `syn:0.2` | 453/1000 | 45.30% [42.24%, 48.40%] | 2087/5000 | 41.74% [40.38%, 43.11%] | -3.56 |
| `nsP4` | `prot:0.5` | 0/1000 | 0.00% [0.00%, 0.38%] | 1/5000 | 0.02% [0.00%, 0.11%] | +0.02 |
| `nsP4` | `prot:0.2` | 0/1000 | 0.00% [0.00%, 0.38%] | 2/5000 | 0.04% [0.01%, 0.15%] | +0.04 |
| `structural` | `syn:0.8` | 3/1200 | 0.25% [0.09%, 0.73%] | 6/6000 | 0.10% [0.05%, 0.22%] | -0.15 |
| `structural` | `syn:0.65` | 3/1200 | 0.25% [0.09%, 0.73%] | 28/6000 | 0.47% [0.32%, 0.67%] | +0.22 |
| `structural` | `syn:0.5` | 47/1200 | 3.92% [2.96%, 5.17%] | 186/6000 | 3.10% [2.69%, 3.57%] | -0.82 |
| `structural` | `syn:0.35` | 221/1200 | 18.42% [16.33%, 20.71%] | 1031/6000 | 17.18% [16.25%, 18.16%] | -1.23 |
| `structural` | `syn:0.2` | 755/1200 | 62.92% [60.15%, 65.60%] | 3544/6000 | 59.07% [57.82%, 60.30%] | -3.85 |
| `structural` | `prot:0.5` | 1/1200 | 0.08% [0.01%, 0.47%] | 0/6000 | 0.00% [0.00%, 0.06%] | -0.08 |
| `structural` | `prot:0.2` | 0/1200 | 0.00% [0.00%, 0.32%] | 0/6000 | 0.00% [0.00%, 0.06%] | +0.00 |

### Table 2b: `structural` broken down by `W15` (15-codon windows) vs `TF` (31-codon positive control)

| Subset | Version | Baseline k/N | Baseline power [95% CI] | Dinuc k/N | Dinuc power [95% CI] | Diff (pp) |
|---|---|---:|---|---:|---|---:|
| structural W15 (15 codons) | `syn:0.8` | 3/1000 | 0.30% [0.10%, 0.88%] | 2/5000 | 0.04% [0.01%, 0.15%] | -0.26 |
| structural W15 (15 codons) | `syn:0.65` | 0/1000 | 0.00% [0.00%, 0.38%] | 14/5000 | 0.28% [0.17%, 0.47%] | +0.28 |
| structural W15 (15 codons) | `syn:0.5` | 13/1000 | 1.30% [0.76%, 2.21%] | 70/5000 | 1.40% [1.11%, 1.76%] | +0.10 |
| structural W15 (15 codons) | `syn:0.35` | 110/1000 | 11.00% [9.21%, 13.09%] | 502/5000 | 10.04% [9.24%, 10.90%] | -0.96 |
| structural W15 (15 codons) | `syn:0.2` | 558/1000 | 55.80% [52.71%, 58.85%] | 2569/5000 | 51.38% [49.99%, 52.76%] | -4.42 |
| structural W15 (15 codons) | `prot:0.5` | 1/1000 | 0.10% [0.02%, 0.56%] | 0/5000 | 0.00% [0.00%, 0.08%] | -0.10 |
| structural W15 (15 codons) | `prot:0.2` | 0/1000 | 0.00% [0.00%, 0.38%] | 0/5000 | 0.00% [0.00%, 0.08%] | +0.00 |
| structural TF (31 codons) | `syn:0.8` | 0/200 | 0.00% [0.00%, 1.88%] | 4/1000 | 0.40% [0.16%, 1.02%] | +0.40 |
| structural TF (31 codons) | `syn:0.65` | 3/200 | 1.50% [0.51%, 4.32%] | 14/1000 | 1.40% [0.84%, 2.34%] | -0.10 |
| structural TF (31 codons) | `syn:0.5` | 34/200 | 17.00% [12.43%, 22.82%] | 116/1000 | 11.60% [9.76%, 13.73%] | -5.40 |
| structural TF (31 codons) | `syn:0.35` | 111/200 | 55.50% [48.57%, 62.22%] | 529/1000 | 52.90% [49.80%, 55.98%] | -2.60 |
| structural TF (31 codons) | `syn:0.2` | 197/200 | 98.50% [95.68%, 99.49%] | 975/1000 | 97.50% [96.34%, 98.30%] | -1.00 |
| structural TF (31 codons) | `prot:0.5` | 0/200 | 0.00% [0.00%, 1.88%] | 0/1000 | 0.00% [0.00%, 0.38%] | +0.00 |
| structural TF (31 codons) | `prot:0.2` | 0/200 | 0.00% [0.00%, 1.88%] | 0/1000 | 0.00% [0.00%, 0.38%] | +0.00 |

## Table 3 (Step 5): Minimum Detectable Synonymous Effect (15-codon `q95`)

Inversion of Firth's formula at `w = 15`: `min_obs_exp = 1 - q95 / (sqrt(15) * R)` and `min_pct_reduction = 100 * q95 / (sqrt(15) * R)`. Reported both with real partition `R` (matching Manuscript Table 1) and with each arm's 1,000-replicate simulated null `R`.

| Partition | R basis | R (base -> dinuc) | Baseline q95 | Dinuc q95 | Min obs/exp (base -> dinuc) | Min % reduction (base -> dinuc) | Change in floor |
|---|---|---|---:|---:|---|---|---:|
| `nsP123` | Real partition R | 1.7532 | 3.7160 | 3.6220 | 0.4527 -> 0.4666 (+0.0138) | 54.73% -> 53.34% | -1.38 pp |
| `nsP123` | Simulated 1,000-rep null R | 1.6848 -> 1.6576 | 3.7160 | 3.6220 | 0.4305 -> 0.4358 (+0.0053) | 56.95% -> 56.42% | -0.53 pp |
| `nsP4` | Real partition R | 1.9641 | 3.3895 | 3.3540 | 0.5544 -> 0.5591 (+0.0047) | 44.56% -> 44.09% | -0.47 pp |
| `nsP4` | Simulated 1,000-rep null R | 1.9021 -> 1.8894 | 3.3895 | 3.3540 | 0.5399 -> 0.5417 (+0.0018) | 46.01% -> 45.83% | -0.18 pp |
| `structural` | Real partition R | 1.6745 | 3.3076 | 3.3204 | 0.4900 -> 0.4880 (-0.0020) | 51.00% -> 51.20% | +0.20 pp |
| `structural` | Simulated 1,000-rep null R | 1.6654 -> 1.6319 | 3.3076 | 3.3204 | 0.4872 -> 0.4747 (-0.0125) | 51.28% -> 52.53% | +1.25 pp |

## Methods and Exact Commands

- **Engine patch**: `01_scripts/41_sim_engine.py` adds `dinuc_selection(phi_cpg, phi_upa)` multiplying target-codon transition rates `q_ij -> q_ij * f_j` and stationary weights `pi_F3X4 * f` prior to base rate normalization `c0`. `01_scripts/42_sim_study.py` passes `phi_cpg=fp.get('phi_cpg', 1.0), phi_upa=fp.get('phi_upa', 1.0)` to `CodonModel`.
- **Null quantiles & CIs**: `q95` and `q99` computed across the 1,000 `null` replicates of `zmax15` and `zmax25` (`np.quantile`); `P(any z >= 3)` computed as fraction of replicates with `n_ge3_15 > 0` or `n_ge3_25 > 0`; 95% CIs computed from 2,000 nonparametric bootstrap resamples of the 1,000 replicates.
- **Power & binomial CIs**: Fraction of entries in `rec['regions']` with `zc >= q95_15` per `(partition, version)`, with separate 95% Wilson score binomial CIs per arm.
- **Exact commands run**:
```bash
python3 01_scripts/42_sim_study.py run \
  --config config_dinuc_20261215.json \
  --out 03_results/sim_study/dinuc_null_20261215 \
  --reps 1000 --workers 12

python3 01_scripts/44_summarize_sim_study.py --in 03_results/sim_study/dinuc_null_20261215
```
