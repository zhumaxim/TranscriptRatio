# Data sources

This document records the provenance of every external dataset used in
the `TranscriptRatio` development, benchmarking, and pan-cancer
application. No raw data is shipped with the package; all inputs are
publicly downloadable from the sources below.

## Primary expression matrix

| Item | Value |
|---|---|
| Dataset | Xena Browser `TcgaTargetGtex_rsem_isoform_tpm` |
| Content | RSEM isoform-level TPM, TCGA + GTEx, GENCODE v23 |
| Dimensions | 198,619 transcripts × 10,535 samples (9,913 used in Phase 3) |
| Format | Tab-separated, first column = sample ID, remaining columns = sample barcodes |
| Scale | Linear TPM (values may be log2-transformed by some Xena exports; check the floor value) |
| Download | https://xenabrowser.net/datapages/ (search "TcgaTargetGtex_rsem_isoform_tpm") |
| Local size | ~16 GB uncompressed, ~4.5 GB gzipped |

**Handling note:** this matrix is too large to load whole. The package
provides `extract_gene_block()` for chunked, memory-safe row extraction
(data.table `fread` with `skip`/`nrow`), which was used for all Phase 3
analyses.

## Annotation and mapping

| Item | Source |
|---|---|
| Gene annotation | GENCODE v23 GTF (`gencode.v23.annotation.gtf`) |
| Transcript→gene map | `tx2gene_gencode_v23.tsv` / `tx2gene_gencode_v26.tsv` (Xena / Bioconductor) |

## Clinical and survival tables

| Item | Source |
|---|---|
| Phenotype (cancer type, sample type) | Xena `TCGA_phenotype_denseDataOnlyDownload.tsv` (columns: `sample`, `sample_type_id`, `sample_type`, `_primary_disease`) |
| Survival (OS/DSS/DFI/PFI) | Xena `Survival_SupplementalTable_S1_20171025_xena_sp` (34 columns incl. `OS`, `OS.time`, `DSS`, `DSS.time`, `_PATIENT`, `cancer type abbreviation`) |
| Category lookup | Xena `TCGA_GTEX_category.txt` |

## KAZN case-study inputs

| Item | Source |
|---|---|
| KAZN transcript list (7 ENST IDs) | Derived from GENCODE v23 (ENSG00000189337) |
| LUAD isoform matrix | Xena `TcgaTargetGtex_rsem_isoform_tpm`, LUAD rows (log2 scale, floor −9.9658 = log2(0.001)); back-transform with `2^x` before proportion analysis |
| Published KAZN biology | iScience (methylation in NSCLC, doi 10.1016/j.isci.); KAZN in ovarian epithelial tumours (2022) |

## Benchmark simulation

Phase 2 benchmark data are **simulated** (not real): 40 genes × 6
transcripts × 50 samples per scenario, with three truth classes
(active / passive / null). Generation script:
`benchmarks/sim_benchmark_v4.R`. No external data required.

## Single-cell (optional, not used in main figures)

| Item | Source |
|---|---|
| KIRC single-cell | 7 samples (SI_18854 … SI_23843) from published KIRC scRNA-seq; KAZN signal weak (89.5% zeros) — set aside |

## Reproducibility

All Phase 3 scripts (`phase3/p3_step*.R`) read from the paths above and
write results to `phase3/*.tsv`. The intermediate 149 × 9,913 target
matrix (`phase3/phase3_target_matrix.rds`, ~2.8 GB) is **not** shipped;
regenerate it with `phase3/p3_step2_extract.R`.
