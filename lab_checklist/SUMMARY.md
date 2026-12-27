# Phase 4 Track 2: Ancient African DNA Verification & Open Lab Checklist

## Overview
We froze an ancient-DNA-safe diagnostic marker panel across all **54 unique target stretches** (the union of the **34 verified Denisovan-looking stretches**, including **chr10 Block D**, and the **33 pooled >=90% intact stretches** from Phase 4 Track 1, including `chr2:129.33Mb`; 13 stretches overlap), tested **94 published ancient sub-Saharan African genomes** (7,913 BP – 150 BP across 10 countries) plus **36 modern African/Eurasian** and **5 archaic** controls from the openly licensed **Allen Ancient DNA Resource (AADR v66.p1, 2M panel, `doi:10.7910/DVN/FFIDCW`)**, and completed a RefSeq gene/exon and paleoproteomics protein audit.

- **Exact Track 2 downloads:** **390,746,174 bytes (390.75 MB)** — strictly under the 500 MB cap. All temporary raw scratch files have been deleted.

---

## 1. Frozen Ancient-DNA-Safe Diagnostic Core Markers
- **Target stretches covered:** 54/54 (every stretch has >=10 PASS-only diagnostic core markers).
- **Total PASS-only diagnostic core SNPs:** **4,380** (100.0% cleanly lifted GRCh38 -> GRCh37/hg19 via UCSC `hg38ToHg19.over.chain.gz`).
  - **Damage-safe transversions (TV):** **1,318** (30.1%).
  - **Damage-prone transitions (TI, C<->T / G<->A):** **3,062** (69.9%).
- **Special deep-structure panel (`chr2:129.33Mb`):** 156 core deep markers (38 TV) plus **43 sub-type A vs sub-type B diagnostic markers** (14 TV) separating 3 modern Sub-type A homozygotes, 7 Sub-type B homozygotes, and 6 A/B heterozygotes.
- **chr10 Block D (`chr10:66.43Mb`):** 79 core markers (29 TV), 41 matching Altai Denisova.

---

## 2. Published Ancient Sub-Saharan African Genome Results (AADR v66.p1 2M)
- **Cohort tested:** **94** published ancient sub-Saharan African individuals (92 unique PASS individuals with >=500k 2M SNPs + Ballito Bay `baa001.SG` [AADR QC: `Questionable`] and `bab001.SG` [AADR QC: `PROVISIONAL_CRITICAL`], reported transparently), spanning Cameroon, Ethiopia, South Africa, Tanzania, Kenya, Malawi, DRC, Botswana, Uganda, and Sudan (7,913–150 BP).
- **Controls:** 24 modern African `.DG` genomes (Yoruba, Mbuti, Biaka, Ju'hoan North, Mandenka, BantuKenya), 12 modern Eurasian `.DG` genomes (French, Han, Papuan), and 5 archaic `.DG` genomes.
- **Matched AADR 2M markers:** **392** core markers (**88** TV) across **54/54** stretches.
- **Strict Africa-private subset** (`af_noncarrier_deep <= 0.10`, `delta_af >= 0.80`, `eur_af <= 0.05` — **zero Eurasian background**): **240** core markers (**55** TV) across **47** stretches.

### Cohort Hit Summary (Strict Africa-Private Panel: >=3 called sites & >=40% deep; TV-strict: >=2 called TV sites & >=40% deep)
| Cohort | n | Overall deep rate (All / TV) | Stretch hits (All) | Hom/deep >=80% (All) | Stretch hits (TV-strict) | Hits in 34 Den-looking |
|---|---:|---:|---:|---:|---:|---:|
| **Ancient sub-Saharan African** | 94 | 0.1176 / **0.1193** | **268** (2.85/ind; 31 stretches, 78 inds) | 62 | **130** (1.38/ind; 15 stretches, 48 hom) | **109** |
| **Modern African `.DG` controls** | 24 | 0.1956 / 0.1822 | 225 (9.38/ind; 33 stretches) | 37 | 99 (4.12/ind; 16 stretches) | 125 |
| **Modern Eurasian `.DG` controls** | 12 | 0.0002 / **0.0000** | **0** (0.00/ind) | 0 | **0** (0.00/ind) | 0 |

- **Zero ancient-DNA damage inflation:** Overall deep-allele match rate in ancient sub-Saharan Africans is **0.1193** on strictly damage-safe transversions vs **0.1176** on all sites.
- *(Full 392-marker panel without Eurasian filter: 664 ancient African hits across 44 stretches [362 TV-strict across 27 stretches], vs 359 in modern Africans and 71 in modern Eurasians driven by 4 stretches with non-zero Eurasian allele frequencies.)*

### Standout Ancient African Genomes & Key Loci
- **Shum Laka (Cameroon, Lipson et al. 2020 Nature, `PRJEB32086`, `10.1038/s41586-020-1929-1`):**
  - `I10871.DG` (7,913 BP, 19.7x diploid): **8** strict Africa-private hits (**5** in 34 Denisovan-looking, **3** TV-strict), including `chr7:50.49Mb` (9/9 sites, 5/5 TVs at 0.50 het) and **`chr2:129.33Mb`** (8/8 core sites = 0.50, 2/2 TVs = 0.50).
  - `I10873.SG` (3,097 BP, 4.4x): **8** strict hits (4 hom/deep>=80%, **5** TV-strict), including **`chr2:129.33Mb` Sub-type B** (`2/2` sub-type B markers).
  - `I10872.AG` (7,771 BP): **6** strict hits (**2** TV-strict), including **`chr2:129.33Mb` Sub-type A** (`1/2`).
  - `I10874.AG` (3,135 BP, 29.9x): **5** strict hits (4 in 34 Denisovan-looking, **2** TV-strict).
- **Matjes River (South Africa, Jakobsson & Schlebusch Nature 2025):**
  - `flo011.SG` (5,540 BP, 21.1x): **11** strict hits (4 hom, **8** TV-strict with 4 hom), including `chr8:122.19Mb` (10/10 = 0.80, **3/3 TV = 1.00**) and **chr10 Block D** (`3/4 = 0.75`).
  - `flo001.SG` (7,768 BP, 11.0x): **8** strict hits (**3** TV-strict).
  - `flo003.SG` (3,812 BP, 11.2x): **6** strict hits (**3** TV-strict), including **`chr2:129.33Mb`** (8/8 = 0.50, 2/2 TV = 0.50).
- **Ballito Bay (South Africa, Schlebusch et al. 2017 Science, `PRJEB22660`, `10.1126/science.aao6266`):**
  - `baa001.SG` (1,888 BP, 14.5x; AADR QC=`Questionable`): **6** strict hits (**3** TV-strict), including **chr10 Block D at 4/4 (100% deep)**.
- **Kisese II (Tanzania, 7,070 BP, Lipson et al. 2022 Nature, `PRJEB49291`):**
  - `I8821.AG` (3.6x): **6** strict hits (**5** TV-strict), including **chr10 Block D (`3/4 = 0.75`)** and `chr8:101.69Mb` (**2/2 TV = 1.00**).
- **Fingira Rockshelter (Malawi, 2,408 BP, Lipson et al. 2022 Nature):**
  - `I4426.AG` (8.7x): **6** strict hits (**4** TV-strict), including **chr10 Block D at 3/3 (100% deep)**.
- **Mota (Ethiopia, 4,470 BP, 27.2x diploid, Gallego Llorente et al. 2015 Science / Lipson et al. 2022 Nature):**
  - `mota.DG`: **1** strict hit (**1** TV-strict) — sparse relative to West/Central/Southern African foragers.
- **chr10 Block D caveat:** All 4 AADR 2M markers on Block D (`rs12262919`, `rs73312772`, `rs7904026`, `rs2394114`, all 0.0% in Eurasians and homozygously shared with Altai Denisova) are transitions; targeted WGS/capture verification of Block D's **29 damage-safe transversions** in our checklist is recommended for ancient labs.
- **`chr2:129.33Mb`:** Carried by **16/94 ancient Africans** (including Shum Laka 7.9 kya & 3.1 kya, Matjes River 3.8 kya, Cole's Burial 3.2 kya, Kuumbi Cave 1.3 kya, Kulubnarti 1.2 kya), confirmed on **damage-safe transversions (`rs2443759`, `rs73956790`)**, with **both Sub-type A and Sub-type B** already present in ancient Africa by ~3–8 kya.

---

## 3. Honest Gene/Exon & Fossil-Protein Audit
- **Paleoproteomics tooth-enamel / bone-collagen / dentin-matrix genes:** **ZERO overlap** across all 54 stretches with all 14 major paleoproteomics genes (`AMELX`, `AMELY`, `ENAM`, `AMBN`, `MMP20`, `COL1A1`, `COL1A2`, `DSPP`, `DMP1`, `IBSP`, `SPP1`, `AMTN`, `ODAM`, `KLK4`; closest is `KLK4` at 0.89 Mb on chr19). Fossil enamel/collagen proteomics will not directly assay these deep stretches.
- **RefSeq gene/exon audit (hg19):**
  - **28/54** stretches are strictly intergenic (including **chr10 Block D** and **`chr2:129.33Mb`**).
  - **26/54** overlap >=1 RefSeq gene; **24/54** overlap protein-coding genes; **19/54** overlap protein-coding CDS exons.
  - **24** of 4,380 diagnostic core markers fall inside protein-coding CDS exons: **14 nonsynonymous (missense)** across 7 genes (`VRK3` [7], `KCNV2` [2], `IDO2` [1], `MS4A8` [1 TV, in 34-Den], `SI` [1 TV, in 34-Den], `ERBIN` [1], `ZNF425` [1]) and **10 synonymous** (0 nonsense).

---

## 4. Output Files
All deliverables live in `/workspace/ghost-dna/phase4/track2_ancient_dna/`:
- `ancient_dna_lab_checklist.tsv` — Publication-ready 54-stretch lab lookup table
- `ancient_dna_lab_checklist.json` — Structured lab checklist with full citations, DOIs, accessions, and download ledger
- `SUMMARY.md` — Concise Track 2 summary report
- `diagnostic_core_markers.tsv` — All 4,380 PASS-only diagnostic core SNPs (GRCh38 + hg19, TV/TI flags, chimp ancestral, archaic genotypes, modern AFs)
- `chr2_129mb_subtypes.tsv` — 43 sub-type A vs B diagnostic markers on `chr2:129.33Mb`
- `aadr_tested_individuals.tsv` & `aadr_extracted_genotypes.npz` — 94 ancient African + 41 control individuals tested
- `ancient_stretch_hits.tsv` & `ancient_stretch_hits_strict_afr_private.tsv` — Per-(individual, stretch) hit tables
- `refseq_gene_exon_audit.tsv`, `cds_diagnostic_variants.tsv`, `paleoproteomics_gene_audit.tsv` — Gene/exon & protein audit tables
- `download_ledger.json` — Exact byte-level download audit
