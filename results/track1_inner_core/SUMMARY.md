# Phase 4 Track 1: inner-core test of the Paper 3 ~2x within-stretch diversity gap (untested hypotheses)

Download: 167,743,812 bytes (167.74 MB) tabix, 28 exact intervals, no flanks (cap 200 MB). Raw VCF never written to disk; only compact npz (3.8 MB). No scratch VCFs remain.
Round 4 reproduced exactly: full 5.879e-4, inner60 4.796e-4, inner40 3.874e-4.

## Inner-core curve, median pi_within/bp across 28 stretches (x1e-4)
| set | full | inner60 | inner40 | inner30 | inner20 | central20kb | central10kb |
|---|---|---|---|---|---|---|---|
| all 28 | 5.88 | 4.80 | 3.87 | 4.18 | 3.44 | 5.54 | 4.31 |
| 14 intact (>=90% of defining SNPs hom-deep in every hom carrier) | 3.14 | 2.33 | 2.12 | 2.09 | 2.26 | 2.84 | 2.12 |
| 14 with >=1 partial/mosaic hom carrier | 7.77 | 6.69 | 6.12 | 5.43 | 5.25 | 7.13 | 5.54 |

## Simulations, Mode H median pi_within/bp (x1e-4), 800 reps x 400 kb, 8 workers
| model | full | inner60 | inner40 | inner30 | inner20 | central10kb | cM median |
|---|---|---|---|---|---|---|---|
| M1 A_widePulse | 3.39 | 2.46 | 2.15 | 1.92 | 1.86 | 1.94 | 0.0228 |
| M2 +GC (init 1.97e-8, 300 bp) | 3.77 | 2.61 | 2.67 | 2.49 | 2.28 | 2.50 | 0.0265 |
| M3 2-deme ghost | 3.47 | 2.46 | 2.12 | 2.04 | 1.85 | 2.00 | 0.0216 |
| M4 two-wave 250/110 ka | 3.59 | 2.55 | 2.19 | 2.04 | 1.94 | 2.00 | 0.0172 |
| M4b protracted 80-250 ka | 3.28 | 2.45 | 2.22 | 2.11 | 1.95 | 2.00 | 0.0208 |
Real cM median (28) = 0.00809; all models differ from it (KS p < 1e-4).
