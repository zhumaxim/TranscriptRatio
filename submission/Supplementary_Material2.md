# Supplementary Material

**TranscriptRatio: compositional differential transcript usage analysis
with design-driven empirical-null calibration**

Contents: Supplementary Methods SM1–SM4; Supplementary Tables S1–S21; Supplementary Notes N1–N2.

Tables S1–S2 and S12–S21 are carried over from the earlier validation record; the internal record identifiers have been removed for readability.

---

## Supplementary Methods

### SM1. Analysis pipeline

All experiments use the same testing pipeline; the test, null-construction, calibration and diagnostic components are defined below.

| Component | Definition |
|---|---|
| Test | `ratio_diff_test(mat, groups, gene_of_tx, trend = FALSE)`: within-gene proportions → CLR → per-transcript limma `lmFit` + `eBayes` (trend off; see Note N2) → per-gene-block BH (descriptive output only) |
| Null construction | `split_half_null(samples, nsplit, fun, seed)`: random within-group split-half; `fun(idx_a, idx_b)` wraps `ratio_diff_test` |
| Calibration | `calibrate_null(p_obs, p_null)`: `p_cal = F_null(p_obs)` (pooled empirical CDF) → global pooled BH |
| Diagnostic | `null_uniformity(p, alpha = 0.05)`: frac(p < 0.05); verdict rule frac > 0.06 = inflated |

FDR aggregation granularity: the calibration layer always uses
**global pooled BH**; the per-gene-block BH inside `ratio_diff_test` is
retained as descriptive output only. Every reported number is labelled
with the granularity used.

### SM2. Simulation design and ground-truth definition (main simulation, sample-size gradient, and head-to-head benchmark)

**Main simulation design (sim_dataset).**

- G = 2,000 genes, 2–6 isoforms per gene (`sample(2:6)`).
- n = 50 samples (25 case / 25 control; `floor/remainder` grouping so
  odd n is supported).
- Base proportions: per gene Dirichlet (gamma shape = 2, rate = 1,
  normalised).
- Biological noise: lognormal(0, 0.4) per gene × isoform × sample.
- Counts: multinomial draw; library sizes lognormal(log 2e7, 0.3).
- TPM = counts / colSums × 1e6 (input to `ratio_diff_test`).
- Arms: **clean** (design as above) and **mis-spec** (additional
  lognormal(0, 1.2) noise multiplied onto case-sample TPMs of shift
  genes — unmodelled variance heterogeneity). 10 seeds each.
- Null arms: within case and within control, 3 splits each; null seed =
  `seed*1000+1` (case), `seed*1000+2` (control).

**Ground truth (three classes; fixed).**

- 10% of genes are *shift genes*: one isoform is randomly chosen and
  multiplied by 2^lfc in case samples (lfc ∈ {0.6, 1.0, 1.5}), followed
  by within-gene re-normalisation.
- `primary` = the shifted isoform (true target).
- `mate` = other isoforms of the same gene: after re-normalisation their
  proportions genuinely change; detecting them is correct behaviour and
  they must **not** be counted as false positives.
- `other` = transcripts of non-shift genes (true nulls).

**Lesson (recorded).** Naive two-class labelling (primary only) counts
mates as false positives and produces a spurious "calibration failure"
(naive FDR ≈ 0.27). Two independent analyses confirm this (the main simulation and Supplementary Table S15, I1 arm, where 15 of 18 removed significant transcripts were mates). All FDR evaluation must decompose
by the three classes before any verdict.

**Metrics.** mate-aware empirical FDR = fraction of FDR < 0.05 discoveries
that are `other` class; primary power = fraction of all `primary`
transcripts recovered among discoveries.

**Sample-size gradient design.** Same `sim_dataset` (seeds 1–5, 5 seeds per
cell); group-size gradient n/group ∈ {10, 15, 25, 50} (odd n allowed;
floor/remainder grouping).

- **shared** arm: observed contrast uses all samples; null = within-case
  and within-control split-half, 3 splits each (current practice).
- **crossfit** arm: K = 2 folds; observed contrast uses 75% of samples,
  null from the disjoint 25% holdout with two-sided split-half
  (`nsplit = 2` inside the holdout because it is small). Fold split
  seed = `seed*7919`; null seeds = `seed*1000+10+k` /
  `seed*1000+20+k`. When pooling p_obs across folds, truth labels must
  be aligned element-wise per fold before concatenation (see Note N2).

**Head-to-head benchmark design (per-gene multinomial splitting).**
G = 2,000 genes × 2–6 isoforms, n = 50 (25 vs 25
balanced). Per gene, gene total ~ lognormal(log(2e7/G), 0.5); within-gene
proportions Dirichlet(shape 2, rate 1) plus per-sample rlnorm(0, 0.25)
noise, re-normalised; counts drawn by multinomial split of the gene
total. 10% of genes are shift genes: one isoform × 2^lfc
(lfc ∈ {0.6, 1.0, 1.5}, uniform) in cases, then within-gene
re-sampling and count re-draw. Seeds 1–5.

> **The earlier global construction was discarded for the benchmark
> only**: a single global multinomial + global TPM normalisation leaks
> shift signal into cross-gene differences (non-zero other-gene CLR
> logFC). The per-gene construction makes gene totals independent of
> usage shifts, and other-gene mean CLR logFC is exactly 0 (verified).
> The main simulation retained the old construction; an audit of all 10 seeds confirmed robustness (other-gene mean CLR logFC
> = 0.0000, |mean| < 5e-5; max |CLR logFC| ≤ 0.53, sampling-noise
> level; other-gene significant 0–4 of ~7,200, ≤0.06%, far below the
> nominal 5%; primary power 0.465–0.575 consistent with the main run).
> Leakage is undetectable through the CLR pipeline because a single
> shift gene (200 of 2,000) perturbs global normalisation approximately
> uniformly across the remaining genes, absorbed by the CLR's
> within-sample geometric-mean normalisation. The difference between §5.1 and §5.4 numbers reflects simulation-design differences (global-proportion design: bio variance rlnorm(0, 0.4) + single global multinomial, power ~0.53; per-gene benchmark design: per-gene gene totals + rlnorm(0, 0.25) + count re-draw after shift, power ~0.985), not a construction failure.

**Ground truth for the head-to-head benchmark** is identical to the main simulation (three classes). Metrics:
primary power = primary sig / total primary; naive FDR =
(mate + other) / total sig; mate-aware FDR = other sig / total sig.

### SM3. Real-data analyses: pilot, genome-wide, quantification sensitivity, and external replication

**Real-data pilot.** SRP229747 (51 tumor / 49 normal), TPM =
counts / effective length; subset = 3,000 multi-isoform genes
(22,324 transcripts). Null design: within-tumor split-half, nsplit = 3,
seed = 20261226. Verdict on null uniformity only; observed arm is a
real contrast and its p < 0.05 fraction is not evidence of inflation.

**Genome-wide compositional DTU (SRP229747).** Same pipeline
(trend = FALSE, global pooled BH, within-tumor split-half 3 splits,
seed 20261226); scope = all expressed multi-isoform genes after
expression filtering.

**Quantification-method sensitivity (Salmon vs RSEM, SRP229747).**
Positioned as a quantification-method sensitivity analysis (same
pipeline, same samples, same annotation, different quantification
frontend), **not** an independent external validation. Controlled
conditions (all satisfied): same 100 samples and grouping; same GENCODE
v36 TxDb annotation; **common transcript universe** (intersection after
each arm's expression filter: salmon-pass 170,447 / rsem-pass 163,950 /
common 159,723; multi-isoform subset 143,542 tx / 19,729 genes, median
5 isoforms per gene, range 2–145); same pseudocount / CLR / limma
(trend = FALSE) / empirical-null design; same seed 20261226 and
bit-identical split-half partition (`split_half_null` is
set.seed-deterministic); TPMs of the two frontends never mixed; RSEM
TPM fed directly to TranscriptRatio. 829 RSEM-only transcripts are
dropped at matrix construction (not in the common universe).

**External replication (SRP432629).** Independent cohort
(PRJNA955664, different patients / laboratory / sequencing batch) to
test transferability of the split-half empirical-null calibration.
246 bulk RNA-seq samples = 123 LUAD tumors + 123 lung-adjacent normals
from 123 paired patients. Quantification: Salmon 2.14.0, v36 index,
231,288 canonical transcripts. Pipeline identical to SM1: expression filter counts ≥ 1 in ≥ 5 samples → expressed tx
195,533 → multi-isoform subset 168,006 tx / 21,658 genes (median 6
isoforms, range 2–146) → `ratio_diff_test(trend = FALSE)` → within-tumor
split-half null (nsplit = 3, seed 20261226) → global pooled BH + ECDF
calibration → verdict rule frac > 0.06 = inflated.

Two observed-arm routes were run:

- **route 1**: `~ tissue` (unpaired; model-choice reference).
- **route 2**: `~ patient + tissue` (paired design; 124-column design =
  intercept + 122 patient + GroupB; rank = ncol = 124, residual df =
  122 = number of pairs − 1; 123/123 pairs retained, one tumor + one
  normal per patient). **The null arm is identical in both routes**
  (bit-identical, frac 0.0503): within-tumor split-half + `~ groups`,
  so the calibration-transferability claim is strictly comparable
  across routes. The main analysis reports route 2; route 1 is
  retained as a model-choice sensitivity analysis.

### SM4. Reproduction map

| Analysis | Script | Seeds | Products |
|---|---|---|---|
| Real-data pilot (SRP229747) | `pilot.R` | 20261226 | `planC_audit_clr_null.tsv/.rds` |
| Main simulation (clean + mis-spec) | `main_simulation.R`; `main_simulation_decompose.R`; `main_simulation_audit.R` | seeds 1–10; null seed×1000+{1,2} | `planB_sim_fdr.tsv`; audit outputs |
| Sample-size gradient (shared + crossfit) | `sample_size_gradient.R`; `sample_size_gradient_crossfit.R` | seeds 1–5; fold seed×7919 | `planC_sim_nxfit.tsv`; `planC_sim_crossfit_fixed.tsv` |
| Genome-wide DTU (SRP229747) | `genome_wide_dtu.R` | 20261226 | `planE_full_clr_null.tsv`, `planE_full_dtu_results.tsv.gz`, `planE_full_dtu.rds` |
| Quantification sensitivity (Salmon vs RSEM) | `quantification_sensitivity.R`; `quantification_sensitivity_metrics.R` | 20261226 | `rsem_sens_summary.tsv`, `rsem_sens_per_tx.tsv.gz`, `rsem_sens.rds`, `rsem_sens_arm_*.rds` |
| External replication (SRP432629) | `external_replication.R`; `external_replication_paired.R`; `external_replication_paired_verify.R`; `external_replication_paired_compare.R` | 20261226 | `planD_summary.tsv`, `planD_per_tx.tsv.gz`, `planD_arm.rds`; `planD_paired_summary.tsv`, `planD_paired_per_tx.tsv.gz`, `planD_paired_arm.rds`, `planD_paired_vs_unpaired.tsv` |
| Head-to-head benchmark | `benchmark.R`; `benchmark_improvements.R` | seeds 1–5 | `planG_h2h_arm.rds`; `planG_null_uniform.tsv`, `planG_ds_realod.rds` |

Scripts are available in the Zenodo archive under `scripts/validation/`; each script name corresponds to the analysis label in the first column.

Environment: R 4.6.1; limma 3.68.5; edgeR 4.10.7; DEXSeq 1.58.0;
DRIMSeq 1.40.0; Salmon 2.14.0; 64 GB workstation. Validation-machine
timings are reported where measured; the "approximately
16 min" figure in the main text refers to the pilot analysis
(≈3,000 multi-isoform genes, 66,966 null p-values), not the
genome-wide run.

---

## Supplementary Tables

**Table S1. Benchmarking against abundance-based and usage-based methods. (a) Type-I error under the strict null (FDR at α = 0.05). (b) Ratio-shift scenario with matched gene totals and library sizes.**

*(a) Strict null.*

| Method | FDR |
|---|---|
| TranscriptRatio | 0.059 |
| edgeR QLF | 0.052 |
| DESeq2 | 0.058 |
| DRIMSeq | 0.065 |
| DEXSeq FLX | 0.057 |

*(b) Ratio shift.*

| Method | fdr_null | power_active |
|---|---|---|
| **TranscriptRatio** | **0.051** | **1.000** |
| edgeR QLF | 0.252 | 0.945 |
| DESeq2 | 0.363 | 0.942 |
| DRIMSeq | 0.058 | 0.424 |
| DEXSeq FLX | 0.049 | 0.954 |

**Table S2. Head-to-head with the count-based diffSplice pipeline (corrected contrast column; FDR at α = 0.05). (a) Simulated (v5 simulator, independent negative-binomial counts, K = 6 transcripts/gene): the two methods are statistically comparable; no calibration or detection advantage is claimed. (b) Real data on Xena TCGA/GTEx expected counts (RSEM EM fractional counts; TCGA tumour −01 vs normal −11; 9,908 samples, 10 genes, 148 transcripts; frac = fraction of transcripts significant at FDR < 0.05; max|t| = maximum absolute moderated *t* across the gene's transcripts). Descriptive only — no ground-truth usage labels exist on real data.**

*(a) Simulation.*

| Scenario | Method | fdr_null | power_active |
|---|---|---|---|
| Strict null | TranscriptRatio | 0.056 | — |
| Strict null | diffSplice | 0.053 | — |
| Ratio shift | TranscriptRatio | 0.048 | 1.000 |
| Ratio shift | diffSplice | 0.051 | 0.975 |

*(b) Real data.*

| Gene | n_tx | TR frac | TR max\|t\| | diffSplice frac | diffSplice max\|t\| |
|---|---|---|---|---|---|
| BCL2L1 | 9 | 0.56 | 5.0 | 0.78 | 8.8 |
| BCL2L11 | 23 | 0.48 | 6.7 | 0.43 | 8.6 |
| CD44 | 38 | 0.55 | 7.5 | 0.50 | 8.3 |
| GATA2 | 6 | 0.67 | 4.5 | 0.50 | 12.1 |
| KAZN | 7 | 0.71 | 7.0 | 0.57 | 12.7 |
| MCL1 | 4 | 0.75 | 9.6 | 0.75 | 17.7 |
| MYC | 7 | 1.00 | 3.7 | 0.43 | 8.1 |
| RUNX1 | 17 | 0.88 | 9.5 | 0.82 | 12.3 |
| SPI1 | 4 | 0.75 | 5.1 | 0.50 | 4.9 |
| TPM1 | 33 | 0.73 | 13.3 | 0.61 | 18.7 |

TR = TranscriptRatio. `catchRSEM` (Baldoni et al. 2025) was not applied
(availability caveat in the main text).

**Table S3. Main simulation, clean arm: per-seed results (mate-aware FDR; seeds 1–10).**

| seed | null_frac | raw FDR | cal FDR | raw n_sig | cal n_sig | other (raw / cal) |
|---|---|---|---|---|---|---|
| 1 | 0.0426 | 0.025 | 0.025 | 161 | 163 | 4 / 4 |
| 2 | 0.0701 | 0.025 | 0.007 | 159 | 140 | 4 / 1 |
| 3 | 0.0438 | 0.020 | 0.046 | 147 | 175 | 3 / 8 |
| 4 | 0.0575 | 0.014 | 0.014 | 146 | 148 | 2 / 2 |
| 5 | 0.0669 | 0.000 | 0.000 | 154 | 121 | 0 / 0 |
| 6 | 0.0371 | 0.028 | **0.071** | 143 | 169 | 4 / 12 |
| 7 | 0.0393 | 0.019 | 0.025 | 155 | 160 | 3 / 4 |
| 8 | 0.0601 | 0.008 | 0.015 | 129 | 132 | 1 / 2 |
| 9 | 0.0477 | 0.014 | 0.026 | 143 | 156 | 2 / 4 |
| 10 | 0.0465 | 0.016 | 0.015 | 128 | 132 | 2 / 2 |

Summary (clean arm): mate-aware FDR median 0.020 (raw) / 0.020
(calibrated); range 0.000–0.028 (raw) / 0.000–0.071 (calibrated, seed
6, see Note N2); seeds with FDR ≤ 0.046: 10/10 (raw), 9/10
(calibrated); power median 0.52 (raw) / 0.535 (calibrated, slightly
higher). Mis-spec arm: null frac median 0.0475 (range 0.0395–0.0695) —
the injected variance heterogeneity is absorbed by limma empirical
Bayes shrinkage and the null does not inflate; naive FDR 0.246 (raw) /
0.236 (calibrated) is arm-relative only (mate-labelling caveat); power
0.1375 (raw) / 0.130 (calibrated) — variance injection genuinely
reduces power and the calibration layer does not manufacture spurious
power.

**Table S4. Sample-size gradient and null-strategy comparison (5 seeds per cell; mate-aware FDR).**

| arm | n/group | null_frac median (max) | FDR raw→cal median (cal max) | power |
|---|---|---|---|---|
| shared | 10 | 0.061 (0.079) | 0 → 0 (0) | 0.005 |
| shared | 15 | 0.066 (**0.130**) | 0.053 → 0 (0.077) | 0.050 |
| shared | 25 | 0.053 (0.062) | 0 → 0 (0.077) | 0.165 |
| shared | 50 | 0.058 (0.070) | 0.020 → 0.014 (0.046) | 0.545 |
| crossfit | 10 / 15 | **infeasible** (holdout < 4 samples/group) | — | — |
| crossfit | 25 | 0.063 (**0.090**) | 0 → 0 (0) | 0.005 |
| crossfit | 50 | 0.059 (0.073) | 0.030 → 0.014 (0.038) | 0.270 |

The shared-arm n = 15/25 calibrated-max 0.077 values come from single
small discovery sets (see Note N2).

**Table S5. Real-data pilot: split-half null × CLR pipeline (SRP229747, 3,000 multi-isoform genes, 22,324 transcripts; seed 20261226).**

| Quantity | Value |
|---|---|
| Null (n = 66,966) | median p = 0.5031; frac(p < 0.05) = **0.0462** → calibrated |
| Observed tumor-vs-normal | p < 0.05 = 10,705 / 22,324 (real contrast; not inflation evidence) |
| Calibrated sig (global BH @ 5%) | 9,427 |
| Raw global BH sig | 9,124 (+3.3% after calibration) |

**Table S6. Genome-wide compositional DTU, SRP229747.**

| Quantity | Value |
|---|---|
| Scope | 152,956 tx / 20,392 genes (median 6 isoforms per gene, range 2–173) |
| Observed tumor-vs-normal | p < 0.05 = 73,760 (48.2%); NA p = 2 (degenerate blocks, Note N2) |
| Raw global BH sig | 62,893 tx / 15,861 genes |
| Null (n = 458,844) | median 0.5031; frac < 0.05 = **0.0456** → calibrated |
| Calibrated global BH sig | **64,836 tx / 16,035 genes** (+3.1% tx / +1.1% genes) |

Per-transcript table: `planE_full_dtu_results.tsv.gz` (8.1 MB).

**Table S7. Quantification-method sensitivity, Salmon vs RSEM (SRP229747; common universe 143,542 tx / 19,729 multi-isoform genes; seed 20261226).**

| Metric | Salmon | RSEM |
|---|---|---|
| Null median p | 0.5035 | 0.5058 |
| Null frac (p < 0.05) | **0.0458 → calibrated** | **0.0447 → calibrated** |
| Observed p < 0.05 | 49.1% | 48.7% |
| Raw BH sig tx / genes | 60,676 / 15,490 | 59,833 / 15,491 |
| Calibrated BH sig tx / genes | 62,373 / 15,633 | 61,820 / 15,662 |
| Calibration-associated increase | +1,697 tx (+2.8%) | +1,987 tx (+3.3%) |

Cross-method comparison (paired metrics):

| Comparison | Result |
|---|---|
| Transcript Jaccard index (raw / calibrated) | 0.588 / 0.593 |
| CLR logFC Pearson (all transcripts) | 0.806 |
| CLR logFC Pearson (calibrated-significant subset) | 0.907 |
| CLR logFC Spearman (all transcripts) | 0.815 |
| Directional concordance (calibrated-significant subset) | 98.6% |
| AmeanCLR Pearson | 0.954 |
| Gene Jaccard index (raw / calibrated) | 0.874 / 0.877 |

**Table S8. External replication on SRP432629 (route 2, paired `~ patient + tissue`; primary analysis).** Null rows are bit-identical to route 1.

| Metric | SRP432629 (external) | SRP229747 (primary, genome-wide DTU) |
|---|---|---|
| Null median p-value | 0.4922 | 0.5031 |
| Null fraction (p < 0.05) | **0.0503 → calibrated** | 0.0456 → calibrated |
| Null verdict | calibrated | calibrated |
| Null n | 504,006 | 458,844 |
| Observed p < 0.05 | 31.6% | 48.2% |
| Raw BH-significant transcripts | 32,893 (12,431 genes) | 62,893 (15,861 genes) |
| Calibrated BH-significant transcripts | 33,326 (12,510 genes) | 64,836 (16,035 genes) |
| Calibration-associated increase (tx) | +0.8% | +3.1% |
| Genes with ≥ 1 calibrated DTU transcript | 57.8% | 78.6% |

Route 1 (`~ tissue`, unpaired) reference values: raw 32,649 tx /
12,341 genes; calibrated 33,074 tx / 12,431 genes (+1.3% / +0.7%);
57.4% of genes with ≥ 1 calibrated DTU transcript; observed p < 0.05 =
31.4%. Route 2 vs route 1: calibrated transcript Jaccard 0.9308, gene
Jaccard 0.9622; logFC Pearson = 1.0000 exactly (max |logFC difference|
= 1.24e-14, floating-point noise) — in a fully balanced per-cell paired
design the OLS tissue-effect point estimate is mathematically identical
under paired and unpaired models; blocking changes only residual
variance and degrees of freedom. Blocking gained/lost transcripts
(raw): +1,286 / −1,042 (symmetric; noise re-arrangement, not a
one-way shift). Design-matrix check: 246 × 124 full rank (rank = ncol =
124), residual df = 122 (= number of pairs − 1), 123/123 patient pairs
retained.

**Table S9. Cross-cohort discovery overlap (descriptive; genome-wide DTU × external replication, route 2; common universe 146,866 transcripts, 20,101 genes).**

| Metric | Value |
|---|---|
| Calibrated transcript Jaccard | **0.1994** (∩ 15,468; SRP229747 62,989 / SRP432629 30,053 within common) |
| Raw transcript Jaccard | 0.2218 (∩ 17,557) |
| CLR logFC Pearson (all common transcripts) | **0.0060** |
| CLR logFC Pearson (calibrated-significant common subset, n = 15,468) | **0.0263** |
| Directional concordance (calibrated-significant common subset) | **0.5551** (≈ random) |
| Gene-level calibrated DTU Jaccard | **0.6332** (∩ 11,067; SRP229747 16,035 / SRP432629 12,510) |
| Genes with ≥ 1 calibrated DTU transcript | SRP229747 78.6% (16,035/20,392) / SRP432629 57.8% (12,510/21,658) |

logFC-column validity checks (ruling out alignment artefacts):
cor(logFC, t) = 0.9099 (SRP229747) / 0.9244 (SRP432629); |logFC| > 0.5 counts
58,900 / 28,494; calibrated-significant mean |logFC| 0.9559 / 0.6711 —
logFC in both cohorts is a genuine effect size, and the near-zero
cross-cohort correlation is a real signal, not a bug.

**Table S10. Head-to-head benchmark against established DTU methods (seeds 1–5; median across seeds).**

| Method | power | naive FDR | mate-aware FDR | nsig (med) | ntest (med) |
|---|---|---|---|---|---|
| TranscriptRatio raw | 0.985 | 0.552 | 0.054 | 440 | 8,016 |
| TranscriptRatio calibrated | 0.985 | 0.550 | **0.043** | 438 | 8,016 |
| limma diffSplice (real dispersion) | 0.995 | 0.605 | 0.097 | 504 | 8,016 |
| DEXSeq | 0.985 | 0.624 | 0.068 | 523 | 8,016 |
| DRIMSeq | 0.975 | 0.637 | 0.121 | 537 | 7,973 |

TranscriptRatio split-half null frac < 0.05: median 0.0513 (range
0.0501–0.0533, 5/5 seeds). All five methods show comparable primary
power (0.975–0.995); the calibrated framework has the lowest
true-null (other-gene) contribution, followed by raw TranscriptRatio
(0.054), DEXSeq (0.068), diffSplice (0.097), DRIMSeq (0.121).
Calibration lowers mate-aware FDR with essentially no power loss
(440 → 438 significant transcripts). The high naive-FDR values
(0.55–0.64) reflect the ground-truth definition (mates are genuine
compositional changes) plus real shift signal, not test
mis-calibration; the discriminating metric is the other-class
contribution. diffSplice overdispersion uses the real quasi-Poisson
estimate `od_real = pmax(var/mean − 1, 0)` (`mu = rowMeans(cnt)`,
`var = rowVars(cnt)`), not a `rowVars(logCPM)` proxy; the proxy
introduces a slight bias (mate-aware FDR 0.100 → 0.097, power
unchanged, Table S11b).

**Table S11. Benchmark improvements (seeds 1–5; G = 2,000).** *(a) Null uniformity under pure-null simulation (shift_frac = 0; all transcripts are true nulls).*

| Method | null frac (median) | range | vs nominal 5% |
|---|---|---|---|
| TranscriptRatio (split-half) | 0.0513 | 0.0501–0.0533 | +2.6% |
| DEXSeq | 0.0537 | 0.0528–0.0549 | +7.4% |
| DRIMSeq | 0.0612 | 0.0607–0.0646 | +22% |
| limma diffSplice (real dispersion) | 0.0732 | 0.0727–0.0758 | +46% |

The null-uniformity comparison uses pure-null simulation, which differs
from the TranscriptRatio split-half construction but is comparable:
both report frac(p < 0.05).

*(b) Real-dispersion vs proxy (shift_frac = 0.10; 5-seed median).*

| Configuration | power | mate-aware FDR | naive FDR | nsig |
|---|---|---|---|---|
| diffSplice proxy `rowVars(logCPM)` | 0.995 | 0.100 | 0.609 | 510 |
| diffSplice real quasi-Poisson od | 0.995 | **0.097** | 0.605 | 504 |

**Table S12. Head-to-head summary on SRP229747 (51 tumor vs 49 normal; Salmon 2.14 Gibbs 20; GENCODE v36).**

| Method | Level | Tested | Significant (5% FDR) | Sig % |
|---|---|---|---|---|
| swish (uncertainty-aware, permutation) | transcript | 111,959 | 69,852 | 62.4 |
| swish | gene | 37,370 | 24,410 | 65.3 |
| satuRn (empirical locfdr FDR) | transcript | 168,141 | 630 | 0.37 |
| satuRn (regular BH FDR) | transcript | 168,141 | 81,625 | 48.5 |

**Table S13. Overlap structure on SRP229747 (94,583 transcripts tested by both swish and satuRn).**

| Set | n |
|---|---|
| swish q < 0.05 ∩ satuRn empirical FDR < 0.05 | 530 |
| swish q < 0.05 ∩ satuRn regular FDR < 0.05 | 38,422 |
| satuRn empirical-only | 100 |
| swish-only (vs empirical) | 69,322 |
| Sign concordance, double-significant | 96.0% |
| Sign concordance, all jointly tested | 74.3% |
| Pearson r (swish log2FC vs satuRn estimate, double-sig) | −0.02 |

**Table S14. InfRV quartile stratification (tested transcripts with InfRV and swish results; 111,959 total).**

| InfRV quartile | n | median InfRV | swish sig % | satuRn emp FDR sig % | satuRn reg FDR sig % |
|---|---|---|---|---|---|
| Q1 | 27,990 | 0.103 | 63.4 | 0.39 | 57.0 |
| Q2 | 27,990 | 0.356 | 60.4 | 0.70 | 54.5 |
| Q3 | 27,989 | 1.249 | 62.5 | 0.71 | 55.8 |
| Q4 | 27,990 | 5.295 | 63.3 | 0.68 | 55.1 |

**Table S15. Injection evaluation.** Part (a): real-data arms. Part (b): cross-framework InfRV-quartile detection on 128,956 commonly tested transcripts.

*(a) Arm-level results.*

| Arm | Framework | Injection | Sig @5% FDR (real) | Top-InfRV detection (real) | Simulation verdict |
|---|---|---|---|---|---|
| A | limma | divided counts | 77,517 | — | indistinguishable from B/C |
| B | limma | observation weights 1/(1+od) | 77,003 | — | indistinguishable from A/C |
| C | limma | prior-variance covariate log(od) | 77,145 | — | indistinguishable from A/B; cor(s2.prior, od) = 0.9994 |
| I0 | satuRn | baseline varPosterior | 81,625 | Q3 0.519 | reference |
| I1 | satuRn | varPosterior × od | 58,683 | Q3 0.175 | removes 15 real gene-mates, 3 null FPs |
| I2 | satuRn | varPosterior × (1+od)/(1+median od) | 71,917 | Q3 0.301 | increases null FPs 4 → 10 |
| I3 | satuRn | squeezeVar covariate log(od) | 82,472 | Q3 0.516 | indistinguishable from I0 |

*(b) InfRV-quartile detection.*

| InfRV quartile | limma A | limma B | limma C | satuRn I0 | satuRn I1 | satuRn I3 | swish |
|---|---|---|---|---|---|---|---|
| Q1 | 41.8% | 41.1% | 41.8% | 47.9% | 45.6% | 48.8% | 67.0% |
| Q4 | 58.0% | 57.5% | 57.4% | 54.9% | 16.7% | 54.6% | 62.5% |
| Overall | 50.6% | 50.3% | 50.4% | 51.4% | 35.5% | 51.6% | — |

swish detection is flat and high across quartiles (permutation null
absorbs RTA uncertainty); limma arms are flat and overlapping; only
satuRn I1 collapses in the high-uncertainty quartile — and simulation
shows what it removes is mostly real signal.

**Table S16. Empirical-null calibration across frameworks.** Null sizes: limma 764,460; satuRn 836,383; swish
547,660 (DTU mode 394,820); diffSplice (divided counts,
moderated-*t*) 688,535. Robustness across split seeds 101/202/303 plus
the original seed 20261223. The Jaccard block is a descriptive overlap
diagnostic, not a convergence claim: rows mixing DTU and DTE tests are
cross-question comparisons.

| Quantity | limma | satuRn | swish | diffSplice |
|---|---|---|---|---|
| frac(null p < 0.05) | 0.0461 | **0.0767** | 0.0536 | 0.0424 |
| Calibrated sig @5% | 78,972 / 152,892 | 72,186 / 168,141 | 69,231 / 111,959 | n/a (null diagnostic only) |

External check (satuRn bundled Tasic example, mouse L5_IT, 1,286 tx,
3 groups × 20 cells, 5 splits per group): per-group frac(null p < 0.05)
= 0.053 / 0.043 / 0.066; pooled n = 19,290, frac = **0.0539**. The
satuRn null inflation does not reproduce off-dataset.

| Pair | Jaccard (seed 20261223) | 101 | 202 | 303 |
|---|---|---|---|---|
| limma–swish (DTE; cross-question) | 0.759 | 0.758 | 0.760 | 0.762 |
| limma–swish, age-stratified | 0.764 | 0.760 | — | — |
| limma–swishDTU (like-for-like DTU) | 0.431 | — | — | — |
| satuRn–swishDTU (like-for-like DTU) | 0.550 | — | — | — |
| limma–satuRn | 0.528 | — | — | — |
| satuRn–swish | 0.501 | — | — | — |
| Triple intersection | 32,027 tx | — | — | — |

**Table S17. Pan-cancer transcript ratio reprogramming (tumour vs normal, FDR < 0.05).**

| Gene | n_tx | frac_sig | max abs logFC |
|---|---|---|---|
| MCL1 | 4 | 1.00 | 0.58 |
| GATA2 | 6 | 1.00 | 0.40 |
| BCL2L1 | 9 | 0.89 | 0.59 |
| MYC | 7 | 0.86 | 0.37 |
| TPM1 | 33 | 0.79 | 0.95 |
| RUNX1 | 17 | 0.76 | 0.66 |
| SPI1 | 4 | 0.75 | 0.15 |
| KAZN | 7 | 0.71 | 0.48 |
| CD44 | 38 | 0.53 | 0.65 |
| BCL2L11 | 23 | 0.43 | 0.43 |

**Table S18. Incremental prognostic value of the switching-direction score (nested Cox, overall survival; direction-based features).**

| Cohort | n | LRT P | ΔAIC | ΔC-index |
|---|---|---|---|---|
| LUAD | 500 | 0.026 | +2.98 | +0.028 |
| STAD | 388 | 0.074 | +1.19 | +0.030 |
| BRCA | 1077 | 0.081 | +1.04 | +0.015 |
| KIRC | 528 | 0.269 | −0.78 | +0.007 |
| KIRP | 285 | 0.482 | −1.50 | +0.026 |
| LUSC | 491 | 0.894 | −1.98 | −0.000 |

**Table S19. Pre-specified survival feature rules (nested Cox; direction-independent selection).**

| Cohort | n | var_top2 LRT P | ΔC | pc1 LRT P | ΔC |
|---|---|---|---|---|---|
| KIRC | 526 | 0.779 | −0.001 | **0.010** | −0.001 |
| LUAD | 498 | **0.028** | +0.021 | 0.710 | −0.000 |
| KIRP | 284 | **0.007** | +0.019 | **0.034** | +0.008 |
| LUSC | 489 | 0.105 | +0.006 | **0.012** | +0.048 |
| STAD | 387 | 0.353 | −0.008 | 0.089 | +0.065 |
| BRCA | 1072 | 0.437 | +0.037 | 0.932 | +0.008 |

**Table S20. Leave-one-cohort-out validation of the switching feature (all hold-outs negative).**

| Held out | n_train | n_test | LRT P | ΔAIC | ΔC-index |
|---|---|---|---|---|---|
| KIRC | 2805 | 526 | 1.000 | −2 | 0 |
| LUAD | 2822 | 498 | 1.000 | −2 | 0 |
| KIRP | 3047 | 284 | 1.000 | −2 | 0 |
| LUSC | 2837 | 489 | 1.000 | −2 | 0 |
| STAD | 2921 | 387 | 1.000 | −2 | 0 |
| BRCA | 2243 | 1072 | 1.000 | −2 | 0 |

**Table S21. Pseudocount / floor sensitivity on a sparse zero-inflated simulation matrix (15% exact zeros).**

| Pseudocount | Floor | n_sig | frac_sig | median abs logFC |
|---|---|---|---|---|
| 1e-4 | 1e-8 / 1e-6 / 1e-4 | 11 | 0.061 | 0.58 / 0.58 / 0.50 |
| 0.01 | 1e-8 / 1e-6 / 1e-4 | 12 | 0.067 | 0.25 (floor-invariant) |
| 0.1 | 1e-8 / 1e-6 / 1e-4 | 13 | 0.072 | 0.12 (floor-invariant) |
| 1 | 1e-8 / 1e-6 / 1e-4 | 17 | 0.094 | 0.04 (floor-invariant) |

---

## Supplementary Notes

**N1. Shared / crossfit decision rules (sample-size gradient).**

1. **Default: shared arm.** Within-group split-half does not sacrifice
   observed samples; calibration is stable at n ≥ 25 (calibrated FDR
   ≤ 0.046).
2. **Crossfit has a minimum sample-size threshold.** With K = 2, the
   holdout contributes floor(n/4) samples per group and `split_half_null`
   requires ≥ 4 → **crossfit is infeasible for n/group < 16**.
3. **Crossfit can be harmful at small n.** At n = 25 the holdout
   split-half degenerates to 3v3, variance estimation degrades, and the
   null inflates (0.063–0.090 vs shared 0.053–0.062), while the 25%
   loss of observed samples reduces power (0.270 vs 0.545 at n = 50).
4. **Crossfit only as a sensitivity analysis.** Use it at n/group ≥ 50
   and only when strictly excluding any p_obs/p_null sample-reuse
   dependence is required; in the paper it is a robustness check, not
   the default path.
5. **Operational boundary.** The calibration layer is recommended for
   **n/group ≥ 25**; below that, null Monte Carlo variability increases
   (N2) and one should either enlarge the sample or report the
   diagnostic (null frac) without FDR remapping.

**N2. Anomalies and boundary cases (from the validation record).**

- **Main simulation, seed 6: calibrated mate-aware FDR = 0.071** (the only
  seed above nominal). 12 `other`-class transcripts among 169
  discoveries; that seed's null_frac = 0.0371 is the lowest of the
  group. Mechanism hypothesis: low null_frac → ECDF under-samples the
  low-p region → calibrated p-values shift → discovery composition
  changes (small denominator amplifies fluctuation). Monte Carlo
  fluctuation; did not recur in the other 9 seeds. Reported honestly;
  if the recurrence rate exceeded 10% in the external replication or genome-wide DTU it would have
  been escalated to a methodological problem (ECDF smoothing or a
  minimum null sample size). It did not (external replication null frac 0.0503, genome-wide DTU 0.0456).
- **Sample-size gradient, shared arm, n = 15: null_frac outlier 0.130; n = 15/25
  calibrated-max 0.077.** At small n (7–12 samples per group available
  for split-half) empirical Bayes shrinkage and null estimation
  degrade; single small discovery sets amplify FDR fluctuation.
  Operational boundary n ≥ 25 (N1 rule 5); the n = 15 outlier is
  reported as a limitation.
- **Degenerate gene blocks / NA p-values.** A small number of
  gene blocks produce degenerate CLR variance and NA p-values
  (real-data pilot / genome-wide DTU: 2 blocks; quantification sensitivity Salmon arm: 2 blocks; external replication: 2 blocks). NA
  p-values propagate through `p.adjust`; summaries use `na.rm = TRUE`.
  The formal package implementation should filter blocks with < 2
  isoforms or degenerate CLR variance.
- **`var.prior` fallback warnings.** limma `eBayes` occasionally emits
  "Estimation of var.prior failed - set to default value" on individual
  gene blocks (3 occurrences in the pilot; 1 observed + 12 null arms in
  genome-wide DTU; 34 across both quantification-sensitivity arms; 7 in route 1 of external replication). All are
  fallback-to-default and do not affect p-value validity; simulations
  are fixed to `trend = FALSE` to avoid the trend-related path.

---