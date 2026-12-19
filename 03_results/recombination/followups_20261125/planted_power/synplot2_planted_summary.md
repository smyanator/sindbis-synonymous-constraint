# synplot2 on 240 Synthetic Recombinant and Matched Control Alignments

Evaluated `synplot2` (`99_vendor_synplot2/synplot2_macos_arm64`) on all 120 planted recombinant alignments in `aln/` alongside their 120 matched unmodified null background controls (10 replicates x 2 tract lengths [300, 600 nt] x 2 identity tiers [weak ~97%, strong ~93.5%] per partition). `planted_add` inserts the synthetic recombinant adjacent to its recipient in the closed tree tour (matching the 120 files evaluated by PhiPack); `planted_replace` replaces the recipient in-place on the original tree tour.

| Partition | Mode | n | Bg mean zmax15 | Planted mean zmax15 | Paired diff zmax15 [min, max] | 600-nt strong diff zmax15 [min, max] | Paired tract-local diff z15 | Bg >= q95_1000 | Planted >= q95_1000 |
|---|---|---:|---:|---:|---|---|---:|---:|---:|
| `nsP123` | add | 40 | 3.075 | 3.093 | +0.018 [-0.000, +0.048] | +0.032 [+0.010, +0.048] | -0.120 | 0/40 | 0/40 |
| `nsP4` | add | 40 | 2.704 | 2.730 | +0.026 [-0.256, +0.220] | +0.017 [-0.256, +0.220] | -0.050 | 4/40 | 8/40 |
| `structural` | add | 40 | 2.726 | 2.751 | +0.025 [-0.101, +0.098] | +0.056 [+0.008, +0.098] | -0.102 | 4/40 | 3/40 |
| `nsP123` | replace | 40 | 3.075 | 3.092 | +0.017 [-0.002, +0.048] | +0.030 [+0.006, +0.048] | -0.110 | 0/40 | 0/40 |
| `nsP4` | replace | 40 | 2.704 | 2.719 | +0.015 [-0.278, +0.112] | -0.008 [-0.278, +0.112] | -0.042 | 4/40 | 8/40 |
| `structural` | replace | 40 | 2.726 | 2.745 | +0.018 [-0.101, +0.072] | +0.037 [-0.014, +0.072] | -0.069 | 4/40 | 3/40 |
