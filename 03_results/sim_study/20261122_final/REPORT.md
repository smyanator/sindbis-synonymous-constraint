# Simulation study for the Sindbis recombination screen and synplot2 (2026-11-22)

Everything below is read from the files in this folder by a script; nothing is typed by hand. All simulation is in silico.

## Bottom line

1. **The simulation reproduces your real data without tuning.** R (synplot2's power constant) from simulated clean genomes against the logged real R: nsP123 1.682 vs 1.753 (-4.1%); nsP4 1.903 vs 1.964 (-3.1%); structural 1.668 vs 1.675 (-0.4%). The simulation runs 0.4-4.1% below the real R in every primary partition, so the power results are slightly conservative.
2. **"A window reaches z >= 3" is not a 5% test when you scan a whole gene.** In genomes with NO constraint planted, the chance that at least one 15-codon window reaches z >= 3 is nsP123 52%, nsP4 18%, structural 20%. The null 95th percentile of the highest window z is nsP123 3.77, nsP4 3.34, structural 3.32 (15-codon windows). Your ANALYSIS_PLAN decision rule needs a genome-wide threshold, not 3.
3. **Power at hairpin scale is low.** With 15-codon windows, the fraction of planted windows reaching z >= 3 when 50% / 65% / 80% of synonymous substitutions are removed: nsP123 7% / 28% / 81%; nsP4 5% / 17% / 63%; structural 4% / 22% / 71%. Firth's formula, fed the true rate, predicts 50% detection at 41-47% removal; the simulation needs far more (see point 5).
4. **Protein-level (non-synonymous) constraint does not fool synplot2.** Windows where omega is cut to 0.5x / 0.2x give obs/exp = nsP123 1.01 / 1.01, nsP4 1.01 / 1.01, structural 1.01 / 1.00 and P(z >= 3) of nsP123 0%, nsP4 0%, structural 0% (null level).
5. **Why detection is weaker than Firth's formula says: long-path pairs look saturated.** The tour pairs synplot2 sums over include a few with a long path between them (>= 0.3 substitutions per codon; 8 pairs for nsP123, 8 nsP4, 7 structural). Their synonymous differences barely respond to a planted constraint: for a planted rate of 0.2, close pairs give a true synonymous-difference ratio of nsP123 0.195, nsP4 0.233, structural 0.205 but the long-path pairs give nsP123 0.551, nsP4 0.613, structural 0.530.
6. **Broadening with Aura and Whataroa raised R but did not raise detection power.** (Simulated by pruning the two outgroups from the same fitted tree; not an independent real-data STRICT analysis.) P(z >= 3) at 80% removal is nsP123 81% with vs 80% without, nsP4 63% with vs 69% without; at 65% removal nsP123 28% vs 32%, nsP4 17% vs 20%. R was 1.68 (with) vs 1.50 (without) for nsP123 and 1.90 vs 1.66 for nsP4.
7. **TF positive control (structural, 31 codons, derived from the slippery site).** P(z >= 3) when 50% / 65% / 80% of synonymous substitutions are removed: 25.0% / 73.0% / 99.5%; with nothing planted 0.0%.
8. **PhiPack on 100 simulated genomes with NO recombination per partition (same tree, rates and heterogeneity as the data).** Runs as extreme as your real NSS p-values: nsP123 0 of 100, nsP4 0 of 100, structural 0 of 100; as extreme as your real Max Chi2 p-values: nsP123 0 of 100, nsP4 0 of 100, structural 0 of 100. So the real NSS and Max Chi2 results are not produced by this null (0 of 100 bounds the null probability of such a result at about 3% with 95% confidence; the smallest empirical p 100 runs can give is 1/101). Null-calibrated PHI p (fraction of null runs at least as extreme as the real PHI): nsP123 0.05 (real p 0.141), nsP4 0.10 (real p 0.062), structural 0.67 (real p 0.619). The stress null (invariant codons doubled, gamma shape halved) gives the same picture.

## Simulator validation: simulated clean genomes vs the real alignments (20 replicates per partition, 100 simulated genomes across the 5 partitions; no tuning)

| partition | R simulated (sd) | R real (re-derived, blinded) | mean pairwise p-distance sim / real | invariant codon fraction sim / real |
|---|---|---|---|---|
| nsP123 | 1.682 (0.018) | 1.753 | 0.1104 / 0.1070 | 0.043 / 0.053 |
| nsP4 | 1.903 (0.026) | 1.964 | 0.1155 / 0.1068 | 0.051 / 0.063 |
| structural | 1.668 (0.021) | 1.675 | 0.1031 / 0.0984 | 0.050 / 0.062 |
| nsP123_strict | 1.499 (0.015) | 1.525 | 0.0952 / 0.0922 | 0.102 / 0.101 |
| nsP4_strict | 1.652 (0.022) | 1.683 | 0.1001 / 0.0966 | 0.093 / 0.107 |

The model has fewer invariant codons than the real data in the BROAD/structural sets (nsP123 0.043 vs 0.053; nsP4 0.051 vs 0.063; structural 0.050 vs 0.062).

## Genome-wide null: highest window z in 200 genomes with nothing planted

| partition | window | mean | 95th pct | 99th pct | P(max z >= 3) |
|---|---|---|---|---|---|
| nsP123 | 15 codons | 3.08 | 3.77 | 4.17 | 52% |
| nsP123 | 25 codons | 2.99 | 3.77 | 4.17 | 40% |
| nsP4 | 15 codons | 2.64 | 3.34 | 3.56 | 18% |
| nsP4 | 25 codons | 2.51 | 3.32 | 3.57 | 13% |
| structural | 15 codons | 2.73 | 3.32 | 3.65 | 20% |
| structural | 25 codons | 2.62 | 3.33 | 3.70 | 14% |
| nsP123_strict | 15 codons | 3.05 | 3.65 | 3.73 | 57% |
| nsP123_strict | 25 codons | 2.95 | 3.70 | 3.97 | 43% |
| nsP4_strict | 15 codons | 2.61 | 3.35 | 3.45 | 16% |
| nsP4_strict | 25 codons | 2.46 | 3.18 | 3.55 | 10% |

## Power: planted 15-codon windows (5 per genome, 200 genomes per cell; CI = bootstrap over genomes)

| partition | synonymous substitutions removed | observed/expected | P(z >= 3) [95% CI] | P(z >= 2) | P(z >= genome-wide 95th pct of null max) |
|---|---|---|---|---|---|
| nsP123 | 0% | 0.997 | 0% [0%, 0%] | 2% | 0% |
| nsP123 | 20% | 0.910 | 0% [0%, 1%] | 8% | 0% |
| nsP123 | 35% | 0.836 | 2% [1%, 3%] | 16% | 0% |
| nsP123 | 50% | 0.742 | 7% [6%, 9%] | 39% | 1% |
| nsP123 | 65% | 0.621 | 28% [26%, 31%] | 76% | 6% |
| nsP123 | 80% | 0.458 | 81% [78%, 83%] | 99% | 43% |
| nsP123 | none; omega x0.5 | 1.007 | 0% [0%, 0%] | 1% | 0% |
| nsP123 | none; omega x0.2 | 1.011 | 0% [0%, 0%] | 2% | 0% |
| nsP4 | 0% | 1.009 | 0% [0%, 0%] | 3% | 0% |
| nsP4 | 20% | 0.931 | 0% [0%, 1%] | 6% | 0% |
| nsP4 | 35% | 0.868 | 1% [0%, 1%] | 12% | 0% |
| nsP4 | 50% | 0.786 | 5% [4%, 6%] | 30% | 2% |
| nsP4 | 65% | 0.694 | 17% [15%, 19%] | 60% | 7% |
| nsP4 | 80% | 0.540 | 63% [60%, 66%] | 96% | 47% |
| nsP4 | none; omega x0.5 | 1.006 | 0% [0%, 0%] | 1% | 0% |
| nsP4 | none; omega x0.2 | 1.012 | 0% [0%, 0%] | 2% | 0% |
| structural | 0% | 0.998 | 0% [0%, 0%] | 1% | 0% |
| structural | 20% | 0.916 | 0% [0%, 1%] | 5% | 0% |
| structural | 35% | 0.840 | 0% [0%, 1%] | 16% | 0% |
| structural | 50% | 0.749 | 4% [3%, 5%] | 33% | 1% |
| structural | 65% | 0.626 | 22% [20%, 25%] | 69% | 11% |
| structural | 80% | 0.458 | 71% [68%, 74%] | 97% | 55% |
| structural | none; omega x0.5 | 1.007 | 0% [0%, 0%] | 1% | 0% |
| structural | none; omega x0.2 | 1.005 | 0% [0%, 0%] | 2% | 0% |
| nsP123_strict | 0% | 1.001 | 0% [0%, 0%] | 2% | 0% |
| nsP123_strict | 20% | 0.895 | 0% [0%, 1%] | 10% | 0% |
| nsP123_strict | 35% | 0.797 | 2% [1%, 3%] | 22% | 0% |
| nsP123_strict | 50% | 0.693 | 9% [8%, 11%] | 44% | 2% |
| nsP123_strict | 65% | 0.564 | 32% [29%, 35%] | 78% | 9% |
| nsP123_strict | 80% | 0.392 | 80% [78%, 83%] | 99% | 49% |
| nsP123_strict | none; omega x0.5 | 1.011 | 0% [0%, 0%] | 2% | 0% |
| nsP123_strict | none; omega x0.2 | 1.014 | 0% [0%, 0%] | 3% | 0% |
| nsP4_strict | 0% | 1.011 | 0% [0%, 0%] | 2% | 0% |
| nsP4_strict | 20% | 0.921 | 0% [0%, 1%] | 5% | 0% |
| nsP4_strict | 35% | 0.833 | 1% [0%, 2%] | 15% | 0% |
| nsP4_strict | 50% | 0.738 | 4% [3%, 6%] | 35% | 2% |
| nsP4_strict | 65% | 0.622 | 20% [17%, 22%] | 69% | 9% |
| nsP4_strict | 80% | 0.453 | 69% [66%, 72%] | 97% | 51% |
| nsP4_strict | none; omega x0.5 | 1.008 | 0% [0%, 0%] | 2% | 0% |
| nsP4_strict | none; omega x0.2 | 1.002 | 0% [0%, 1%] | 2% | 0% |

Structural TF region (31 codons): 50% removed: P(z>=3) 25.0% (obs/exp 0.73); 65% removed: P(z>=3) 73.0% (obs/exp 0.62); 80% removed: P(z>=3) 99.5% (obs/exp 0.46); 0% removed: P(z>=3) 0.0% (obs/exp 1.00)

## PhiPack calibration: simulated genomes with NO recombination vs your real alignments

Same command as the real runs (`Phi -f aln -t D -p 1000 -o`); p = 0 means p < 0.001. Real values are from PHIPACK_RESULT_20261110.md.

| partition | null runs | NSS real p | null runs with NSS p <= real | Max Chi2 real p | null runs with Max Chi2 p <= real | PHI real p | null runs with PHI p <= real | null NSS p<=0.05 | null Max Chi2 p<=0.05 | null PHI p<=0.05 |
|---|---|---|---|---|---|---|---|---|---|---|
| nsP123 | 100 | 0.0 | 0% | 0.001 | 0% | 0.141 | 5% | 0% | 3% | 2% |
| nsP4 | 100 | 0.006 | 0% | 0.0 | 0% | 0.062 | 10% | 1% | 2% | 9% |
| structural | 100 | 0.004 | 0% | 0.0 | 0% | 0.619 | 67% | 0% | 3% | 7% |

**Stress test: a null with deliberately MORE rate heterogeneity than the data** (gamma shape halved, invariant fraction doubled; invariant codons then run 9-10% against 5-6% in the real alignments). 40 PhiPack runs per partition.

| partition | null NSS p<=0.05 | null Max Chi2 p<=0.05 | null PHI p<=0.05 | null runs with NSS p <= real | null runs with Max Chi2 p <= real |
|---|---|---|---|---|---|
| nsP123 | 0% | 2% | 5% | 0 of 40 | 0 of 40 |
| nsP4 | 0% | 5% | 5% | 0 of 40 | 0 of 40 |
| structural | 0% | 5% | 8% | 0 of 40 | 0 of 40 |

**Reading this.** NSS and Max Chi2 are not over-calling on clean simulated data with this tree, these rates and this heterogeneity: their null rejection rates are at or below about 5%, and no null run reaches your real NSS or Max Chi2 p-values, including in the stress null. So the earlier worry (that rate heterogeneity alone manufactures those hits) is not supported here. PHI tells a milder story once it is calibrated against the null: the fraction of null runs at least as extreme as the real PHI p is nsP123 5%, nsP4 10%, structural 67%. PHI is conservative in the null for nsP123 (median p 0.75), so a real p of 0.141 is more unusual than it looks. What the simulation establishes is that the real alignments depart from a no-recombination codon model on NSS and Max Chi2, and weakly on PHI for nsP123 and nsP4. It does not establish that the departure is recombination.

## What this does and does not show

- The null is a model fitted to each alignment (MGK+F3X4+I+G4, real tree topology, branch lengths re-estimated under the codon model). A result the null cannot reproduce means the data depart from that model. Recombination is one explanation; site-specific omega variation beyond gamma + invariant sites, alignment or tree error, and composition heterogeneity are others. GARD and an RDP-family run are still needed before any sentence about recombination goes in the paper (either way).
- The model has fewer invariant codons than the real data (table above) and its R is 0.4-4.1% low. The stress null above bounds the first problem for PhiPack. The second makes the power numbers slightly conservative.
- Power is for 15-codon windows (the project's primary window) and one planting mechanism (a uniform cut in the synonymous rate). z grows as the square root of the window width, so the 6-13 codon hairpins in script 15's notes have less power than shown; that is analytic, not simulated.
- The genome-wide thresholds describe scanning each partition with 15- or 25-codon windows over columns where at least 90% of taxa have sequence. ANALYSIS_PLAN_syn_vs_shape.md is unsigned, so no scan was run on the real observed column; if the signed plan defines a different scan, the null must be redone for that scan.
- The STRICT-like comparison prunes the two outgroups from the fitted tree; it is not an independent analysis of the real STRICT data. It is consistent with the real STRICT R values (table).
- The TF window was derived from the alignment: the TTTTTTA slippery site (one copy, alignment nt 2388) plus 90 nt gives codon columns 796-826 (1-based, 31 codons, all 62 taxa present). The project notes give 791-821 (ORF numbering, approximate) and an earlier note of mine said 793-823; use 796-826 for this alignment and check it before the TF gate in the paper.
- 100 null replicates per partition cannot resolve a rejection rate below about 3% (0 of 100 gives an upper 95% bound of 3.0%). PhiPack has no seed, so a rerun moves p-values by a few thousandths.
- Not done here and still needed: OpenRDP on the real nsP123 and structural alignments, and on simulated nsP4 nulls (your Terminal, command below); HyPhy GARD at full size (overnight, command below); RDP5 on Windows (you chose OpenRDP instead, with the deviation to be stated in the paper); B-STILL and FRESCo on the real data and the unblinded synplot2 scan (all gated on the unsigned plan).
- Nothing here tests a therapy. Per your decision it stays at most one sentence in Future Directions.

## Provenance

Seed 20261122. Python 3.11.18, numpy 2.4.6, scipy 1.17.1, IQ-TREE 3.1.4. Codon fits: nsP123 kappa 3.470 omega 0.0360 alpha 1.698 pinv 0.0180; nsP4 kappa 4.251 omega 0.0165 alpha 2.572 pinv 0.0314; structural kappa 4.125 omega 0.0321 alpha 2.576 pinv 0.0145.

The delivered code reproduces the study: alignment hash identical for 288 of 288 replicates in re-run 1 and 288 of 288 in re-run 2 (separate folders, delivered code).

| file | SHA-256 (first 16) |
|---|---|
| 01_scripts/41_sim_engine.py | fda2895d10e1acba |
| 01_scripts/42_sim_study.py | 0f45d3405baa23bf |
| 01_scripts/43_test_sim_engine.py | 8a958e94ee0a41a5 |
| 01_scripts/44_summarize_sim_study.py | db274bab05935cd2 |
| 01_scripts/45_prep_codon_fit.py | 0a8b5986595c6011 |
| 01_scripts/46_attenuation_diagnostic.py | d454cbe6285c5275 |
| FINAL_RUN/run_sim_study.sh | b81be84ec3ad78af |
| FINAL_RUN/openrdp/run_openrdp_final.sh | d88fd3c92c80abd7 |
| FINAL_RUN/openrdp/openrdp_one.sh | 635bcf481ca385fb |
| FINAL_RUN/run_gard_overnight.sh | 35d1fea9bdaef559 |
| 99_vendor_synplot2/synplot2_macos_arm64 | 810542adfa9849cf |
| 03_results/sim_study/20261122_final/study.jsonl | c3d3cca9ca018720 |

## Commands

Nothing is needed from you for the simulation, synplot2 or PhiPack results above; they are finished. Two things need your Terminal:

```
caffeinate -i bash "FINAL_RUN/openrdp/run_openrdp_final.sh"      # OpenRDP: real nsP123 + structural, and 10 simulated nsP4 nulls (hours; DRY=1 prints the plan only)
caffeinate -i bash "FINAL_RUN/run_gard_overnight.sh"                # HyPhy GARD on the three alignments (overnight; runtime unmeasured)
```

To reproduce the simulation study: `bash "FINAL_RUN/run_sim_study.sh" preflight`, then `study`, then `phipack` (same STAMP), which writes to `~/sindbis_sim_scratch` and copies to `03_results/sim_study/rerun_<stamp>/`.
