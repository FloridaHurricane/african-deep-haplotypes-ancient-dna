# Phase 4 Track 1 close-out

## Downloads / cleanliness
0 bytes downloaded. Inputs: saved compact npz (28 original + 20 held-out), local annotations (phase2 genomicSuperDups, refGene, 1kg_phase3_sv, masks). No VCF/scratch written.

## Simulation run notes
The first run (5 models x 800 reps, all 40 chunks submitted to one 8-worker pool) printed M1 and M2 and then produced nothing for 23 min. A 100-replicate benchmark of M3 with the same code took ~53 s, so M3 itself is not slow. The likely cause is CPU contention from other jobs on the shared box (load ~16) plus the pool scheduling, but that was not proven. M1/M2 were only held in memory and were lost when the run was killed. Rerun: models run one at a time, each saved to disk as it finishes. M1 and M2 at 800 replicates; M3, M4, M4b at 400 replicates (per the steering approval). M3 kept 113 blocks after the >=90% filter, M4 159, M4b 126.

## Step 1: apples-to-apples >=90% intact-carrier filter
Simulation intactness = fraction of the detected stretch's defining sites at which BOTH haplotypes of an individual carry the deep allele. A block is kept if >= 2 homozygous-carrier individuals have intactness >= 90%. This mirrors the real-data rule.

Inner-30% pi_within/bp (x1e-4): median / p75 / p90 / share > 4e-4

| set | median | p75 | p90 (boot 95%) | >4e-4 |
|---|---|---|---|---|
| REAL pooled 33 | 2.13 | 4.26 | 8.71 (4.26-13.68) | 11/33 |
| REAL orig 22 | 1.79 | 4.22 | 7.66 (3.98-18.79) | 7/22 |
| REAL held-out 11 | 2.88 | 4.26 | 9.80 (3.78-13.68) | 4/11 |
| M1 widePulse | 1.61 | 2.66 | 3.63 (3.44-4.07) | 7.3% |
| M2 GC | 1.91 | 3.29 | 4.80 (3.89-5.85) | 15.7% |
| M3 2-deme ghost | 1.53 | 2.47 | 3.28 (2.84-3.88) | 5.3% |
| M4 two-wave | 1.51 | 2.53 | 3.41 (3.07-3.69) | 3.1% |
| M4b protracted | 1.42 | 2.44 | 3.61 (2.97-3.90) | 4.8% |

Medians, pi_within/bp x1e-4 (full | inner60 | inner40 | inner30 | inner20 | central10kb), >=90% filter on both sides:
- REAL pooled 33: 3.48 | 2.22 | 2.40 | 2.13 | 2.21 | 2.18
- REAL orig 22: 3.14 | 2.12 | 1.85 | 1.79 | 2.21 | 1.82
- REAL held-out 11: 4.42 | 3.78 | 3.04 | 2.88 | 2.19 | 2.94
- M1: 2.04 | 1.79 | 1.68 | 1.61 | 1.50 | 1.50
- M2: 2.17 | 1.99 | 1.91 | 1.91 | 1.83 | 2.00
- M3: 1.78 | 1.47 | 1.48 | 1.53 | 1.42 | 1.50
- M4: 1.90 | 1.62 | 1.65 | 1.51 | 1.46 | 1.58
- M4b: 1.85 | 1.57 | 1.50 | 1.42 | 1.55 | 1.50

Pooled inner30 median ratios real/sim: M1 1.32 (MW p 0.018), M2 1.11 (p 0.29), M3 1.39 (p 0.018), M4 1.41 (p 0.017), M4b 1.50 (p 0.012).
Orig 22 inner30 ratios: 0.93-1.25, MW p 0.09-0.67 (not significant).
Held-out 11 inner30 ratios: 1.51-2.02, MW p 0.025-0.18.
Full-stretch window: pooled real 3.48 vs sims 1.78-2.17, ratios 1.61-1.96, MW p <= 0.004 for all models.

Why this differs from the earlier confirmation: the >=90% filter also lowers the SIMULATED diversity (M1 inner30 median 1.92 unfiltered -> 1.61 filtered; M4b 2.22 -> 1.42). The earlier comparison put >=90%-filtered real data against unfiltered simulations, which made them look matched.

PASS-only sensitivity (real side only): pooled inner30 median 1.96, 10/33 > 4e-4; MW vs M1 p 0.067. The upper tail stays (p90 8.03).

Upper tail: YES. After the symmetric filter, the real inner-30% p90 (8.71) is above every model's p90 (3.28-4.80), and its bootstrap lower bound (4.26) is at or above every model's upper bound except M2 (5.85). 11/33 real stretches exceed 4e-4, vs 3-16% of simulated blocks (Fisher p <= 0.025 for every model).

## Step 2: family trees on >=90% intact carriers
Inner-30% k=2 silhouette, simulation convention (singleton points skipped), median:
- REAL >=70% pooled: 0.42 (n=22 stretches with >=4 carriers)
- REAL >=90% pooled: 0.32 (n=14); orig 0.32 (n=6); held-out 0.32 (n=8)
- Sims >=90%: M1 0.69, M2 0.73, M3 0.70, M4 0.64, M4b 0.72 (MW real vs sim p < 0.001)
Real-data convention (NaN if a cluster is a singleton): REAL >=90% 0.32 (only 6 stretches defined) vs sims 0.63-0.77.
Between/within ratio median: real 1.55 vs sims 2.63-3.00. 8 of 14 real stretches have a singleton cluster.
HG-vs-Yoruba / within-group ratio median: real 1.18.
=> Filtering did NOT fix the tree-shape gap. Real carrier trees are looser and less cleanly split than every model. Caveat: n=14 stretches, only 6 with a defined real-convention silhouette.

## Step 3: outlier audit (11 pooled >=90% stretches with inner30 > 4e-4)
See outlier_audit.tsv / outlier_audit.json.
- Technical: chr8:101.69Mb (LOW_VQSLOD/ExcHet sites; PASS-only 6.90 -> 1.33).
- Edge/partial: Block D (one carrier 90.7% intact lost the deep allele at the right edge; central 6 kb 2.64).
- Coverage anomalies: chr14:41.6Mb (carrier DP drop and missingness inside the core), chr11:127.64Mb (carrier DP ~0 in left part; central 6 kb 1.76).
- One divergent carrier: chr9:2.72Mb.
- Modest, n=2: chr6:94.38Mb.
- Genuine-looking deep internal variety: chr2:129.33Mb (two deep sub-haplotypes A/B diverging ~6% in two internal patches, plus 6 carriers heterozygous for A+B), chr5:99.49Mb (all pairs 3-6%, uniform across the stretch, overlapping 1kG DUP/DEL calls), chr8:115.92Mb, chr11:0.57Mb (2 carriers), chr4:58.56Mb (mosaic carriers).
No outlier overlaps a segmental duplication.
