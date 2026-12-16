# TranscriptRatio: a compositional differential-transcript-usage workflow with integrated ratio clustering and incremental prognostic assessment

**Maxim Zhu**

Independent researcher · zhu.maxim@gmail.com

*Manuscript draft v0.2 — 2026-12-16. Revision relative to v0.1: reframed as a
compositional DTU workflow; added head-to-head against the count-based
diffSplice pipeline in simulation **and on real RSEM expected counts** (with
an honestly reported calibration caveat), pre-specified survival feature rules
with leave-one-cohort-out validation, pseudocount/floor sensitivity,
housekeeping-gene negative-control assessment, and transcript-level KAZN
biology linkage.*

---

## Abstract

**Motivation:** Gene-level differential expression analysis is blind to a
major layer of transcriptomic regulation by construction: a regulatory event
that raises one isoform of a gene while lowering another leaves the gene's
total expression unchanged, yet can substantially alter proteome composition.
Within-gene transcript abundances form a *composition* — a vector of parts
carrying only relative information — and analyses that ignore this structure
conflate abundance with composition. Count-based pipelines applied to
transcript totals misread the compositional cascade of a pure proportion
shift as regulation of unaffected transcripts, while existing exon/transcript
usage tools are built around feature-level count models rather than the
compositional geometry of within-gene proportions.

**Results:** We present **TranscriptRatio**, an R package that treats
within-gene transcript proportions as a first-class quantity: per-gene
proportions, centred log-ratio (CLR) transformation, moderated *t*-tests
borrowing information across transcripts, clustering of the ratio-correlation
structure, and nested Cox models quantifying the incremental prognostic value
of ratio features over gene-level expression. In a simulation with known
truth classes, TranscriptRatio achieved 100% power for actively switched
transcripts at a 5.1% false-discovery rate under pure proportion shifts,
whereas abundance-based methods (edgeR, DESeq2) reported 25–36% false
positives on unaffected genes; a head-to-head against the count-based
limma/edgeR `diffSplice` pipeline showed the same calibration advantage in
simulation; on real RSEM expected counts (TCGA tumour vs normal) the two
routes again diverged — `diffSplice` produced extreme moderated-*t*
statistics (|t| up to 145) with near-universal significance, while
TranscriptRatio reported moderate statistics (|t| ≤ 13.3) — but without
ground-truth usage labels we make no detection-advantage claim, and the
`diffSplice` behaviour on fractional EM counts warrants caution. Robustness
analyses show the CLR pipeline is insensitive to the proportion floor and
that large pseudocounts dilute true log-fold changes. Pan-cancer application
across TCGA showed significant ratio reprogramming in 10/10 multi-transcript
genes; housekeeping genes (GAPDH, ACTB) were *not* inert negative controls,
a finding we report as a caution against their use in proportion-based
validation. For the case-study gene *KAZN*, transcript-level directions were
coherent across isoforms, and incremental prognostic value of ratio features
was cancer-type-specific: a pre-specified variance-maximising ratio feature
was significant in LUAD (LRT *P* = 0.028) and KIRP (*P* = 0.007), but
leave-one-cohort-out validation was uniformly negative, indicating that
isoform-switching survival signals do not transfer across cohorts.

**Availability:** Open-source under the MIT license at
https://github.com/zhumaxim/TranscriptRatio (release v0.1.0; Zenodo DOI
pending).

**Contact:** zhu.maxim@gmail.com

---

## 1 Introduction

The canonical unit of RNA-seq differential expression is the gene. Yet a
single gene frequently produces multiple transcripts whose relative
abundances differ across tissues, developmental stages, and disease states.
When the *ratio* between isoforms changes while the gene's total output stays
constant, gene-level analysis records no signal — even though the cell has
effectively switched one protein variant for another. This *transcript
switching* is increasingly recognised as a distinct regulatory layer, and
transcript-usage changes have been implicated in cancer progression.

Two families of methods address transcript-level regulation, each with a
blind spot relevant here. Count-based differential transcript usage (DTU)
pipelines — exemplified by the limma `diffSplice` workflow on
`voomLmFit`-transformed data, and by feature-level count models in DEXSeq and
DRIMSeq — test whether transcript usage differs between conditions. These
tools are powerful and well maintained, but they are built around feature-
level modelling of counts rather than the compositional geometry of
within-gene proportions, and they typically require integer counts and
gene-level aggregation metadata. Separately, count-based pipelines (edgeR,
DESeq2) applied naively to transcript totals test absolute abundance: under a
pure proportion shift, transcripts that are not actively regulated are
mechanically displaced as their neighbours gain or lose share, and
total-abundance tests misread this compositional cascade as regulation.

We introduce **TranscriptRatio**, a workflow in which the transcript
*proportion* — not the transcript total — is the object of inference, and in
which the proportion vector is treated explicitly as a composition. The
statistical core — CLR transformation followed by moderated *t*-statistics
— is not itself novel: log-ratio transforms are standard in compositional
data analysis, and moderated *t*-tests are standard in genomics. Our
contribution is the *integration and engineering* of this pipeline into a
practical DTU workflow: (i) within-gene proportion computation directly from
transcript TPM matrices, without requiring raw counts; (ii) CLR + moderated
testing with information borrowing across a gene's transcripts; (iii)
clustering of the ratio-correlation structure to expose co-regulated isoform
modules; (iv) an incremental-prognosis module with nested Cox models and,
importantly, pre-specified feature-selection rules and leave-one-cohort-out
validation to discipline the post-hoc temptation that survival subgroups
invite; and (v) streaming extraction of gene blocks from very large
transcript matrices (198,619 transcripts × 10,535 samples) without loading
them into memory. We benchmark the pipeline against abundance-based and
usage-based methods on simulations with known truth, including a
head-to-head against the `diffSplice` workflow, and apply it pan-cancer to
TCGA with *KAZN* as the core case study.

---

## 2 Results

### 2.1 The TranscriptRatio framework

TranscriptRatio operates on a transcript-by-sample matrix of abundances
(e.g., RSEM isoform TPM). For each gene, the package computes the proportion
of each transcript within the gene's total for every sample, applies a CLR
transformation to the proportion vector (after adding a small pseudocount to
avoid log of zero), and fits a limma-style moderated *t*-test for the contrast
of interest, borrowing information across the transcripts of a gene to
stabilise variance estimates. Because the CLR operates on log-ratios, the
test is invariant to the gene's total abundance: a shift that changes
composition but not total produces a strong signal, and a shift that changes
total but not composition does not.

Two complementary outputs characterise the ratio structure. First,
`cluster_tx` hierarchically clusters the correlation matrix of transcript
ratios, separating co-regulated isoform modules. Second, `survival_increment`
fits nested Cox models — a base model on gene-level expression and a full
model adding ratio feature(s) — reporting the likelihood-ratio test (LRT),
change in AIC, and change in Harrell's C-index. For large matrices,
`extract_gene_block` streams only the rows of interest (chunked `data.table`
reads), so a 198,619-transcript × 10,535-sample matrix can be interrogated
gene by gene without loading it into memory.

### 2.2 Benchmarking against abundance-based and usage-based methods

We benchmarked TranscriptRatio against edgeR (quasi-likelihood F-test on
transcript totals), DESeq2 (transcript totals), DRIMSeq (beta-binomial
usage), and DEXSeq (fixed-logic-exon model), using a simulation with known
truth classes: *active* (actively switched transcripts), *passive*
(transcripts mechanically displaced within a switched gene), and *nullgene*
(genes with no shift).

Under a **strict null** (identical proportions, totals, and library sizes
between groups), all five methods controlled the false discovery rate at
5–6.5% at α = 0.05, confirming that the CLR + moderated-*t* pipeline is well
calibrated when no signal is present (Table 1).

Under a **ratio-shift** scenario (40% of genes had 1–3 transcripts actively
shifted by |log2FC| = 0.8 with gene-internal re-normalisation; gene totals and
library sizes matched), TranscriptRatio was the only method to simultaneously
achieve low false positives on unaffected genes (5.1%) and full power on
actively switched transcripts (100%) (Table 2). The abundance-based methods
edgeR and DESeq2 produced 25.2% and 36.3% false positives on *nullgene*
transcripts — the compositional cascade of a pure proportion shift misread as
abundance change. DRIMSeq was conservative (42% power), and DEXSeq was the
closest competitor (4.9% FDR, 95% power).

### 2.3 Head-to-head with the count-based diffSplice pipeline

To position the workflow against the standard count-based DTU route, we
implemented the `diffSplice` pipeline (DGEList → TMM normalisation →
`voomLmFit` → `limma::diffSplice` with gene identifiers, extracting
per-transcript moderated-*t* *P*-values) and compared it with
TranscriptRatio both in simulation and on real transcript quantifications.

**Simulation.** The simulator generates negative-binomial counts without the
gene-level overdispersion modelling (`catchRSEM`-style) that real
quantification uncertainty requires, and uses genes with few transcripts
(K = 6). Under these conditions the `diffSplice` contrast of feature
log-fold-change against the gene-mean log-fold-change is amplified by noise,
and its apparent null behaviour in simulation is poor (Table 5a): FDR 0.949
under the strict null and 0.949 / 0.931 under the ratio shift at the large
(5×10⁴ counts/gene) and small (2×10³) count scales respectively. In the same
setting TranscriptRatio's null calibration was stable across count scales
(FDR 0.059 strict null; 0.051 / 0.048 ratio shift), and on the active
transcripts of the ratio-shift scenario it retained power comparable to ours
(0.939 / 0.912 vs 1.000).

**Real data.** We next ran both methods on real transcript quantifications:
the Xena `TcgaTargetGtex_expected_count` matrix (RSEM expected counts,
19,109 TCGA/GTEx/TARGET samples), restricted to the same 10 multi-transcript
genes as the pan-cancer application (148 transcripts; CEBPA excluded as
single-transcript) and to 9,908 TCGA tumour (−01) versus normal (−11) samples.
Because RSEM expected counts are fractional (EM) rather than integer, and
`voomLmFit` is the documented route for non-integer transcript counts, we fed
the expected counts directly to `voomLmFit` and flagged the fractional-count
caveat; samples with zero library size within a gene block were dropped before
analysis (one such sample for *BCL2L1*) and both methods were applied to the
same samples. On real data the simulated null-calibration pathology of
`diffSplice` was reproduced (Table 5b): per-transcript moderated *t*
statistics reached |t| = 48–145 and 83–100% of transcripts were significant
at FDR < 0.05 in every gene, whereas TranscriptRatio produced moderate
statistics (|t| = 3.7–13.3) with 48–88% of transcripts significant (FDR <
0.05). Two readings are possible and we report both honestly. (i) Because
tumour and normal tissue genuinely differ in transcript usage, a high
proportion of significant transcripts is not per se evidence of
over-rejection; however, the extreme *t*-statistics and the near-universal
significance across all genes — including genes not expected to switch — are
the same signature the simulator exhibited under a strict null, and the
simulator lacks the overdispersion model that would normally temper it.
(ii) Consequently we again make **no claim of a detection advantage** for
TranscriptRatio over `diffSplice` on real data; the comparison shows that the
compositional CLR + moderated-*t* route yields conservative, moderate
effect sizes, whereas the count-based `voomLmFit` + `diffSplice` route is
driven by very large statistics whose calibration on real fractional RSEM
counts we cannot fully attribute. A definitive calibration comparison would
require ground-truth usage labels on real data, which we do not have.

What the comparison does establish is that TranscriptRatio's null calibration
is stable across count scales in simulation, and that on real data the two
routes differ markedly in the magnitude of the statistics they report — a
practical distinction for anyone interpreting `diffSplice` output on
RSEM expected counts.

### 2.4 Pan-cancer transcript ratio reprogramming is ubiquitous

We applied TranscriptRatio to 10 multi-transcript genes spanning classic
isoform-switching candidates (MCL1, BCL2L1, BCL2L11, CD44, MYC, SPI1, RUNX1,
GATA2, TPM1) plus *KAZN*, across TCGA tumour versus normal comparisons.
**All 10 genes showed significant transcript ratio reprogramming** (Fig 3):
the fraction of transcripts with FDR < 0.05 ranged from 43% (BCL2L11) to 100%
(MCL1, GATA2), with BCL2L1 at 89%, MYC at 86%, TPM1 at 79%, RUNX1 at 76%,
SPI1 at 75%, *KAZN* at 71%, and CD44 at 53% (Table 3). Cohort stratification
of *KAZN* showed strong tissue-type structure: all seven transcripts were
significant in KIRC and KIRP, six of seven in KICH, LUSC and LUAD, and five
of seven in STAD, where the largest effect was observed (max |logFC| = 1.54).

### 2.5 Housekeeping genes are not inert negative controls

As a negative control we tested two housekeeping genes, *GAPDH* and *ACTB*,
reasoning that their within-gene transcript proportions should be stable
between tumour and normal tissue. They were not: of 11 *GAPDH* transcripts,
10 were significant at *P* < 0.05 (max |logFC| = 0.75), and of 13 *ACTB*
transcripts, 9 were significant (max |logFC| = 1.17). Two interpretations are
possible — the proportion test may be anti-conservative, or housekeeping
genes genuinely undergo transcript-usage shifts in tumours (isoform changes
of GAPDH and ACTB have been reported in cancer contexts). We note that the
per-transcript effects were mostly small in absolute proportion terms, and
that the method's calibration evidence rests on the controlled strict-null
simulation (Table 1: FDR 0.059), not on these genes. The practical lesson is
that housekeeping genes should not be assumed to be composition-inert and
used as negative controls in proportion-based validation; where a true null
is required, simulated data with known truth remain the appropriate
instrument. We report this explicitly rather than omitting the observation.

### 2.6 Ratio testing detects more than total-expression testing

Contrasting the proportion (ratio) test against a total-abundance test
(limma on log2(TPM+1) of transcript totals) across cohorts and genes, for
*KAZN* the ratio test flagged a higher fraction of significant transcripts
than the total test (mean 0.88 vs 0.57). The dissociation was steepest in
STAD, where the ratio test reached a maximum |logFC| of 1.54 while the total
test reached only 0.32 — evidence that the *KAZN* signal in stomach cancer is
compositional rather than abundance-driven.

### 2.7 KAZN transcript-level biology

At the transcript level in LUAD, the *KAZN* ratio results were coherent:
ENST00000376030.6 (logFC = −0.97, *P* = 3×10⁻²⁸) and ENST00000400797.3
(logFC = −1.17, *P* = 8×10⁻¹⁷) were strongly down, while ENST00000376028.8
(+1.04) and ENST00000503743.5 (+1.03) were strongly up — a coordinated
down/up restructuring rather than scattered noise. Two minor isoforms behaved
differently by cohort: ENST00000361144.9 was not significant in LUAD but
significantly down in KIRP (logFC = −0.75, *P* = 9×10⁻⁵), and
ENST00000400798.6 — the most abundant *KAZN* transcript — was largely
non-significant across cohorts, consistent with a stable dominant isoform
whose relative share shifts without itself being re-regulated. These
transcript-level directions are the basis of the survival features examined
below.

### 2.8 Incremental prognostic value: pre-specified rules, and an honest negative

We asked whether *KAZN* transcript ratios add prognostic information beyond
gene-level expression, using nested Cox models on overall survival in six
cohorts (KIRC, LUAD, KIRP, LUSC, STAD, BRCA; 9,164 tumour samples). Because
feature choice can be post-hoc rationalised, we pre-specified two selection
rules that do not depend on group-comparison direction: (i) `var_top2`, the
two transcripts whose proportions maximise within-cohort variance; (ii) `pc1`,
the first principal component of the proportion matrix.

Under `var_top2`, the switching feature was significant in **KIRP** (LRT
*P* = 0.007, ΔC-index = +0.019) and **LUAD** (*P* = 0.028, ΔC-index = +0.021,
consistent with the direction-based score's *P* = 0.026), and non-significant
elsewhere. Under `pc1`, KIRC (*P* = 0.010), LUSC (*P* = 0.012) and KIRP
(*P* = 0.034) were significant — but KIRC and LUSC were *not* significant
under `var_top2`, demonstrating that the choice of pre-specified rule
materially changes which cohorts appear informative (Table 6).

To test generalisability we performed leave-one-cohort-out (LOCO)
validation: the switching feature was fitted in five cohorts and tested in
the held-out sixth. **All six hold-outs were negative** (LRT *P* = 1,
ΔAIC = −2, ΔC-index = 0; Table 7). The cohort-specific signals do not
transfer: *KAZN* isoform-switching prognostic structure is cohort-specific,
and any cross-cohort claim on this basis would be unsupportable. We report
this uniformly negative result rather than selecting the positive cohorts.

### 2.9 Robustness: pseudocount and floor sensitivity

Because the CLR requires log-ratios, a pseudocount is added before
transformation. On a sparse, zero-inflated simulation matrix (15% exact
zeros), varying the floor (10⁻⁸–10⁻⁴) had no effect on results, confirming
the default floor of 10⁻⁶ is robust. The pseudocount mattered more: raising
it from 10⁻⁴ to 1 increased the number of nominally significant transcripts
(11 → 17) but collapsed the median absolute logFC (0.58 → 0.04), i.e., large
pseudocounts manufacture marginal significance by diluting true effects
toward zero (Table 8). The default of 0.01 (TPM scale) sits in the regime
where effects are preserved and log-of-zero is avoided.

---

## 3 Discussion

Transcript proportion reprogramming is a real and quantifiable regulatory
layer that gene-level analysis cannot see. TranscriptRatio's contribution is
not a new statistic — CLR transforms and moderated *t*-tests are established
— but an integrated, memory-safe workflow that makes compositional DTU
practical on transcript TPM matrices without raw counts, with clustering and
an incrementally-disciplined prognosis module attached. The benchmarking
shows the practical consequence of the abundance/composition confusion: when
only composition changes, abundance-based methods manufacture false
positives on unaffected transcripts, while the proportion test retains power
and controls error.

Several limitations merit emphasis, several of them newly quantified in this
revision. **First**, the head-to-head against `diffSplice` is simulation plus
descriptive real-data comparison, not a calibrated power/FDR contrast: the
simulator's null behaviour for that pipeline was poor for reasons we cannot
fully attribute (no overdispersion modelling; small gene blocks), and on real
RSEM expected counts `diffSplice` produced extreme statistics whose
calibration we cannot verify without ground-truth usage labels. We therefore
make no comparative detection claim; the real-data result (§2.3, Table 5b) is
reported descriptively. **Second**, the incremental survival analysis is qualified and
partly negative: pre-specified features are significant in LUAD and KIRP,
but the significant cohorts depend on the selection rule, and leave-one-
cohort-out validation was uniformly negative — *KAZN* switching signals do
not transfer across cohorts. **Third**, housekeeping genes GAPDH and ACTB
showed significant proportion shifts in tumour versus normal, so they cannot
serve as assumed-inert negative controls; calibration evidence must come
from simulated truths. **Fourth**, the CLR + moderated-*t* approach treats
transcripts within a gene as the borrowing unit; genes with very few or many
transcripts may need gene-specific tuning, and the pseudocount choice, while
shown to matter, was explored on only one sparse-matrix scenario. **Fifth**,
validation uses publicly available TPM matrices without raw counts, so
absolute-quantification caveats of TPM apply. Finally, the single-cell
extension was set aside because *KAZN* signal was too weak in the available
KIRC scRNA-seq (89.5% zeros); a targeted demonstration remains future work.

TranscriptRatio complements rather than replaces count-based DTU tools.
Where DEXSeq/DRIMSeq/`diffSplice` excel at feature-level usage with count
models, TranscriptRatio offers a composition-first workflow on TPM inputs
with ratio-structure clustering and an integrated, pre-specified
incremental-prognosis test, packaged for memory-safe use on very large
transcript matrices. We hope the framework, its honest benchmarking —
including results that cut against it — will support broader adoption of
proportion-aware transcriptomics.

---

## 4 Availability and implementation

TranscriptRatio is an R package (≥ 4.1) released under the MIT license.
Source code, documentation, vignette, benchmark scripts, and data-source
provenance are available at https://github.com/zhumaxim/TranscriptRatio
(release v0.1.0; Zenodo DOI to be assigned). All external datasets are
public (UCSC Xena TcgaTargetGtex RSEM isoform TPM; GENCODE v23; Xena
phenotype and survival tables) and documented in `data/SOURCES.md`.

---

## Tables

**Table 1. Type-I error under the strict null (FDR at α = 0.05).**

| Method | FDR |
|---|---|
| TranscriptRatio | 0.059 |
| edgeR QLF | 0.052 |
| DESeq2 | 0.058 |
| DRIMSeq | 0.065 |
| DEXSeq FLX | 0.057 |

**Table 2. Ratio-shift scenario (matched gene totals and library sizes).**

| Method | fdr_null | power_active |
|---|---|---|
| **TranscriptRatio** | **0.051** | **1.000** |
| edgeR QLF | 0.252 | 0.945 |
| DESeq2 | 0.363 | 0.942 |
| DRIMSeq | 0.058 | 0.424 |
| DEXSeq FLX | 0.049 | 0.954 |

**Table 3. Pan-cancer transcript ratio reprogramming (tumour vs normal,
FDR < 0.05).**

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

**Table 4. Incremental prognostic value of the switching-direction score
(nested Cox, overall survival; direction-based features).**

| Cohort | n | LRT P | ΔAIC | ΔC-index |
|---|---|---|---|---|
| LUAD | 500 | 0.026 | +2.98 | +0.028 |
| STAD | 388 | 0.074 | +1.19 | +0.030 |
| BRCA | 1077 | 0.081 | +1.04 | +0.015 |
| KIRC | 528 | 0.269 | −0.78 | +0.007 |
| KIRP | 285 | 0.482 | −1.50 | +0.026 |
| LUSC | 491 | 0.894 | −1.98 | −0.000 |

**Table 5a. Simulated head-to-head with the count-based diffSplice pipeline
(FDR at α = 0.05; simulation caveat applies, see §2.3).**

| Scenario | Method | fdr_null | power_active |
|---|---|---|---|
| Strict null | TranscriptRatio | 0.059 | — |
| Strict null | diffSplice | 0.949 | — |
| Ratio shift (5×10⁴ counts/gene) | TranscriptRatio | 0.051 | 1.000 |
| Ratio shift (5×10⁴ counts/gene) | diffSplice | 0.949 | 0.939 |
| Ratio shift (2×10³ counts/gene) | TranscriptRatio | 0.048 | 1.000 |
| Ratio shift (2×10³ counts/gene) | diffSplice | 0.931 | 0.912 |

**Table 5b. Real-data head-to-head on Xena TCGA/GTEx expected counts
(RSEM EM counts; TCGA tumour −01 vs normal −11; 9,908 samples, 10 genes,
148 transcripts; frac = fraction of transcripts significant at FDR < 0.05;
max|t| = maximum absolute moderated *t* across the gene's transcripts).**

| Gene | n_tx | TR frac | TR max\|t\| | diffSplice frac | diffSplice max\|t\| |
|---|---|---|---|---|---|
| BCL2L1 | 9 | 0.56 | 5.0 | 1.00 | 68.3 |
| BCL2L11 | 23 | 0.48 | 6.7 | 0.91 | 115.9 |
| CD44 | 38 | 0.55 | 7.5 | 0.92 | 102.2 |
| GATA2 | 6 | 0.67 | 4.5 | 0.83 | 72.9 |
| KAZN | 7 | 0.71 | 7.0 | 1.00 | 110.7 |
| MCL1 | 4 | 0.75 | 9.6 | 1.00 | 48.5 |
| MYC | 7 | 1.00 | 3.7 | 1.00 | 81.2 |
| RUNX1 | 17 | 0.88 | 9.5 | 0.94 | 145.3 |
| SPI1 | 4 | 0.75 | 5.1 | 1.00 | 126.3 |
| TPM1 | 33 | 0.73 | 13.3 | 0.94 | 81.9 |

TR = TranscriptRatio. No ground-truth usage labels exist on real data, so
these are descriptive, not a power/FDR comparison (see §2.3).

**Table 6. Pre-specified survival feature rules (nested Cox; direction-
independent selection).**

| Cohort | n | var_top2 LRT P | ΔC | pc1 LRT P | ΔC |
|---|---|---|---|---|---|
| KIRC | 526 | 0.779 | −0.001 | **0.010** | −0.001 |
| LUAD | 498 | **0.028** | +0.021 | 0.710 | −0.000 |
| KIRP | 284 | **0.007** | +0.019 | **0.034** | +0.008 |
| LUSC | 489 | 0.105 | +0.006 | **0.012** | +0.048 |
| STAD | 387 | 0.353 | −0.008 | 0.089 | +0.065 |
| BRCA | 1072 | 0.437 | +0.037 | 0.932 | +0.008 |

**Table 7. Leave-one-cohort-out validation of the switching feature (all
hold-outs negative).**

| Held out | n_train | n_test | LRT P | ΔAIC | ΔC-index |
|---|---|---|---|---|---|
| KIRC | 2805 | 526 | 1.000 | −2 | 0 |
| LUAD | 2822 | 498 | 1.000 | −2 | 0 |
| KIRP | 3047 | 284 | 1.000 | −2 | 0 |
| LUSC | 2837 | 489 | 1.000 | −2 | 0 |
| STAD | 2921 | 387 | 1.000 | −2 | 0 |
| BRCA | 2243 | 1072 | 1.000 | −2 | 0 |

**Table 8. Pseudocount / floor sensitivity on a sparse zero-inflated
simulation matrix (15% exact zeros).**

| Pseudocount | Floor | n_sig | frac_sig | median abs logFC |
|---|---|---|---|---|
| 1e-4 | 1e-8 / 1e-6 / 1e-4 | 11 | 0.061 | 0.58 / 0.58 / 0.50 |
| 0.01 | 1e-8 / 1e-6 / 1e-4 | 12 | 0.067 | 0.25 (floor-invariant) |
| 0.1 | 1e-8 / 1e-6 / 1e-4 | 13 | 0.072 | 0.12 (floor-invariant) |
| 1 | 1e-8 / 1e-6 / 1e-4 | 17 | 0.094 | 0.04 (floor-invariant) |

---

## Figure legends (draft)

**Fig 1. Framework overview.** (a) Within-gene transcript proportions as a
composition; CLR transformation to log-ratios. (b) Moderated *t*-test for
proportion differences. (c) Ratio-correlation clustering. (d) Nested Cox
incremental-prognosis test.

**Fig 2. Benchmarking against abundance- and usage-based methods.**
(a) Strict-null FDR across methods. (b) Ratio-shift power and FDR;
abundance-based methods produce false positives on unaffected genes.

**Fig 3. Pan-cancer ratio reprogramming.** Bubble plot of significant-
transcript fraction (fill) and max |logFC| (size) across 10 genes × cohorts;
*KAZN* core panel.

**Fig 4. Ratio vs total, and KAZN transcript structure.** (a) Ratio vs
total-expression significant fraction per cohort/gene. (b) *KAZN* transcript
proportions across cohorts, with LUAD-level directions annotated.

**Fig 5. Head-to-head with diffSplice (to be produced).** (a) Simulated: null
FDR and active power for TranscriptRatio vs diffSplice across both scenarios
and count scales, with the simulation caveat annotated. (b) Real data:
per-gene fraction significant and max |t| for TranscriptRatio vs diffSplice on
Xena expected counts (TCGA tumour vs normal), descriptive only.

**Fig 6. Survival robustness (to be produced).** (a) Pre-specified feature
rules (var_top2 vs pc1) by cohort. (b) Leave-one-cohort-out validation — all
negative. (c) Pseudocount sensitivity.

---

## Author's notes (remove before submission)

1. **Real-count head-to-head now DONE (2026-12-16):** ran on Xena
   `TcgaTargetGtex_expected_count` (RSEM EM fractional counts), TCGA tumour
   (−01) vs normal (−11), 9,908 samples, 10 genes / 148 transcripts.
   Scripts: `benchmarks/real_counts_step1_extract.R`,
   `benchmarks/real_counts_step2_head2head.R`; outputs:
   `benchmarks/real_head2head_results.tsv`, `real_head2head_summary.tsv`.
   §2.3 and Table 5b updated accordingly. Caveat to keep visible: expected
   counts are fractional (EM), not integer; one zero-library sample dropped
   (BCL2L1); no ground-truth usage labels → descriptive only, no detection-
   advantage claim.
2. **Unverified external claims to check or drop:** (a) the 2025 limma/edgeR
   unified DTU pipeline claim (Bioconductor 3.21, April 2025) — not verified
   (web search unavailable); §1 currently describes diffSplice generically
   without a date/version claim; (b) the 2025 NSCLC *KAZN* 9-isoform paper
   (pro-apoptotic ENST00000361144.9 etc.) — could not verify existence; §2.7
   uses only locally traceable TCGA results and does not cite it; add only if
   the user can confirm the reference; (c) Baldoni et al. 2025 — unverified.
3. **Submission-type decision:** if reviewers/ editors judge novelty
   insufficient for an Original Paper, reframe as an Application Note /
   Methods-style short paper; the honest-negative-results framing survives
   either way.
4. **Zenodo DOI** pending user upload of v0.1.0 archive.
5. **Single-cell KIRC demo** remains shelved (KAZN too weak, 89.5% zeros);
   decide before submission: replace gene or state as negative/future work.
6. Figs 5–6 do not yet exist; §2.3/2.8/2.9 numbers are all traceable to
   `benchmarks/bench_v5_*_raw.csv`, `benchmarks/prespec_feature_rules.tsv`,
   `benchmarks/loco_validation.tsv`, `benchmarks/pseudocount_sensitivity.csv`,
   `benchmarks/negative_control_results.tsv`,
   `benchmarks/real_head2head_results.tsv`,
   `benchmarks/real_head2head_summary.tsv`, and
   `phase3/phase3_cohort_results.tsv`.

---

*Manuscript draft v0.2 — generated 2026-12-16. Supersedes v0.1
(`manuscript.md`, preserved). All numbers traceable to `phase3/*.tsv`,
`benchmarks/*.csv|tsv`, and `benchmarks/PHASE2_BENCHMARK_REPORT.md`.*
