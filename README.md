[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25443955.svg)](https://doi.org/10.5281/zenodo.25443955)

# Intra-Haplotype Diversity, Sub-Structure, and Ancient Sub-Saharan African Persistence of Deeply Diverged Pan-African Haplotypes

**Author:** Ryan Taylor (Independent Researcher)  
**Date:** December 2026  
**Version:** v1.0 (manuscript v1.1, post-audit revision)  
**Repository:** https://github.com/FloridaHurricane/african-deep-haplotypes-ancient-dna

Fourth paper in a series on deeply diverged haplotype stretches in sub-Saharan African genomes. The manuscript, figures, analysis scripts, verified result tables, and an open ancient-DNA lab checklist are released here as open science files. A Zenodo archival DOI will be linked here once the record is published.

## Abstract summary
Paper 3 found that a simple pan-African ghost-population pulse model matched the genetic lengths and carrier-to-non-carrier divergence of deeply diverged sub-Saharan African haplotype stretches, but underpredicted inner-core within-carrier diversity by about two-fold. This paper examines that residual in two tracks, using HGDP whole-genome sequences (104 sub-Saharan Africans), matched coalescent simulations (`msprime 1.4.5`), and 94 published ancient sub-Saharan African genomes from the Allen Ancient DNA Resource (AADR v66.p1, 2M panel).

## Highlights
- **Track 1 (within-haplotype diversity and carrier genealogies).** Applying a symmetric ≥90% intact-carrier filter to both the real data (33 pooled stretches: 22 original + 11 held-out) and five simulated models lowers the simulated medians as well. After the symmetric filter, the pooled real inner-30% median is 2.13 × 10<sup>−4</sup> versus 1.42–1.91 × 10<sup>−4</sup> in simulation, with a heavy upper tail (11/33 stretches > 4 × 10<sup>−4</sup>) and looser carrier genealogies (inner-30% *k* = 2 silhouette 0.317 versus 0.642–0.727 simulated).
- **Symmetric QC audit.** Auditing all 33 stretches symmetrically for read-depth drops, variant-QC failures, and edge truncation flags four upper-tail artifacts and two lower/middle-tail depth-drop loci. Excluding the four upper-tail loci (*n* = 29) or all six flagged loci (*n* = 27, PASS-only) brings the real median to 1.60–1.61 × 10<sup>−4</sup>, matching the wide-pulse model M1 (1.61 × 10<sup>−4</sup>). The upper tail (about one quarter of stretches > 4 × 10<sup>−4</sup>) and the looser carrier trees persist.
- **`chr2:129.33Mb` sub-structure.** All 16 intact carriers split into Sub-types A and B (about 6% diverged in two internal patches), plus six A/B heterozygotes with normal diploid read depth and genotype quality. The locus shows no heterozygote excess (exact HWE *p* = 0.591, with low power and a possible Wahlund effect across six populations) and positive Tajima's *D*.
- **Track 2 (ancient sub-Saharan African DNA).** Across 94 published ancient sub-Saharan Africans (7,913–105 BP, 10 countries), a strict Africa-private marker panel yields 268 stretch hits in 78 individuals. Match rates are essentially identical on damage-safe transversions (0.1193) and on all sites (0.1176), and modern Eurasian controls show 0/12 hits. `chr2:129.33Mb` (transversion-confirmed by 7.9 kya at Shum Laka and 3.8 kya at Matjes River) and `chr10` Block D (confirmed on two deamination-immune A→G polarity markers in 10 ancient Africans versus 0/12 modern Eurasians) were already present in Holocene Africa.
- **Open lab checklist.** A 54-stretch ancient-DNA lab checklist (4,380 PASS core markers, 1,318 transversions) is released in `lab_checklist/`. Of these markers, 14 are missense variants across 7 genes, and none of the 54 stretches overlaps the 14 major tooth-enamel and bone-collagen paleoproteomics genes.
- All demographic interpretations are untested hypotheses.

## Contents
- `paper/paper4.pdf` — compiled manuscript (v1.1), 16 pages, US Letter, with four embedded figures and five tables.
- `paper/paper4.md` — manuscript source in Markdown.
- `paper/build_pdf.py` — builds `paper4.pdf` from `paper4.md` (Markdown to HTML to headless Chrome). The Markdown references figures as `figures/...` relative to `paper/`, so copy the repository `figures/` directory to `paper/figures/` before rebuilding.
- `paper/make_figures.py` — regenerates all four figures from the result files.
- `figures/` — four figures, each as a PNG and a vector PDF:
  - `fig1_track1_diversity_trees` — Track 1 within-stretch diversity under the symmetric ≥90% filter and carrier genealogy shape.
  - `fig2_outlier_audit_chr2` — outlier audit of the stretches with inner-30% diversity > 4 × 10<sup>−4</sup> and `chr2:129.33Mb` sub-structure.
  - `fig3_ancient_african_dna` — ancient sub-Saharan African DNA results across 94 published genomes.
  - `fig4_lab_checklist_proteomics` — open ancient-DNA lab checklist and gene/paleoproteomics audit.
- `lab_checklist/` — open ancient-DNA lab checklist from Track 2:
  - `ancient_dna_lab_checklist.tsv` — 54-stretch lab lookup table.
  - `ancient_dna_lab_checklist.json` — structured checklist with citations, DOIs, accessions, and the download ledger.
  - `SUMMARY.md` — Track 2 summary report.
- `scripts/` — Phase 4 analysis scripts, grouped by stage:
  - `scripts/track1_inner_core/` — HGDP slice retrieval (`fetch_28_exact.py`, `tbi_http.py`, `hgdp_common.py`), inner-core diversity curves (`inner_core_curve.py`), carrier genealogies (`inner_core_genealogy.py`), carrier-integrity diagnostics, and the initial Phase 4 simulation comparison.
  - `scripts/track1_confirmation/` — symmetric carrier refiltering (`carrier_refilter.py`), held-out stretch retrieval (`fetch_heldout.py`), and held-out replication (`heldout_replication.py`).
  - `scripts/track1_closeout/` — apples-to-apples ≥90% real-data analysis (`real_ge90.py`), PASS-only sensitivity (`passonly_sensitivity.py`), annotation overlap audit (`annot_audit.py`), outlier audit (`outlier_audit.py`), close-out simulations (`sim_showdown_closeout.py`, `sim_src.py`), and the close-out comparison with tail bootstrap (`compare_closeout.py`).
  - `scripts/hgdp_common.py`, `scripts/track_c_round4_sweep.py` — shared helpers from Paper 3 imported by the Phase 4 scripts.
  - Track 2 (ancient-DNA panel construction and AADR scoring) and the Paper 4 zero-download sensitivity checks were produced without saved standalone scripts; their outputs are included in full under `results/` and `lab_checklist/`.
- `results/` — verified Phase 4 JSON, TSV, and Markdown result tables:
  - `results/track1_inner_core/`, `results/track1_confirmation/`, `results/track1_closeout/` — Track 1 inner-core, held-out confirmation, and close-out results, including the outlier and annotation audits.
  - `results/track2_ancient_dna/` — frozen diagnostic core markers (GRCh38 and hg19), `chr2:129.33Mb` subtype markers, tested AADR individuals, ancient stretch hit tables, and gene/exon and paleoproteomics audits.
  - `results/paper4_checks/sensitivity_checks.json` — zero-download sensitivity checks for the manuscript: symmetric outlier-scrubbed diversity and genealogy statistics, and `chr2:129.33Mb` HWE, QC, and Tajima's *D*.

## Reproducing
The scripts were run from the original working layout and use absolute paths under `/workspace/ghost-dna/`. To rerun them, place each stage's `results/` files and scripts in the matching `/workspace/ghost-dna/phase4/<stage>/` directory, or edit the path constants at the top of each script. `paper/make_figures.py` reads from `/workspace/ghost-dna/phase4/track1_closeout/`, `/workspace/ghost-dna/phase4/track2_ancient_dna/`, and `/workspace/ghost-dna/phase4/paper4/sensitivity_checks.json`, and writes figures to `/workspace/ghost-dna/phase4/paper4/figures/`.

Some scripts read upstream inputs from the Paper 2 and Paper 3 working trees (stretch catalogs, annotations, masks, and Paper 3 result tables). Primary genotype data are public: the HGDP high-coverage call set, the Allen Ancient DNA Resource (AADR v66.p1), Max Planck high-coverage archaic genomes, and UCSC RefSeq and liftover annotations. Intermediate genotype slices (`.npz`) and simulation caches (`.pkl`) are regenerated by the scripts and are not included here. Simulations require `msprime 1.4.5`; analyses use `numpy`, `scipy`, and `pandas`; figures and the PDF build use `matplotlib` and `markdown`.

## Related work
- Paper 1: Taylor, R. (2026). *Deeply Diverged African Haplotypes Challenge Models of Ancestral Structure and Ghost Admixture* (v4.3). Zenodo. https://doi.org/10.5281/zenodo.25414502. GitHub: https://github.com/FloridaHurricane/denisovan-west-african-ghost-dna
- Paper 2: Taylor, R. (2026). *Archaic Demography and Pan-African Structure Shape Deeply Diverged African Haplotypes*. Zenodo. https://doi.org/10.5281/zenodo.25437678. GitHub: https://github.com/FloridaHurricane/pan-african-deep-haplotypes
- Paper 3: Taylor, R. (2026). *Testing African Ghost-Population Introgression Against Weakly Structured Stems and Deep Mergers*. Zenodo. https://doi.org/10.5281/zenodo.25440377. GitHub: https://github.com/FloridaHurricane/african-ghost-introgression-tests

## License
Code is released under the MIT License. The manuscript, figures, and result tables are licensed under Creative Commons Attribution 4.0 International (CC BY 4.0). See `LICENSE`.
