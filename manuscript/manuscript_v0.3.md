# TranscriptRatio: a compositional differential-transcript-usage workflow with integrated ratio clustering and incremental prognostic assessment

**Maxim Zhu**

Independent researcher 路 zhu.maxim@gmail.com

*Manuscript draft v0.3 鈥?2026-12-16. Revision relative to v0.2: corrected a
column-selection error in the diffSplice head-to-head (we had extracted the
intercept column instead of the group contrast, which had produced a spurious
"calibration advantage" for TranscriptRatio); with the corrected contrast both
methods are statistically comparable in simulation and on real data, and we
retract any comparative-advantage claim. Reframed toward an Application-Note
positioning (practical compositional DTU workflow) rather than a methodological
novelty claim. Softened the prognostic-value wording to reflect uniformly
negative leave-one-cohort-out validation. Added an empirical random-gene
negative control. Retains v0.2's honest-negative-results framing.*

---

## Abstract

**Motivation:** Gene-level differential expression analysis is blind to a
major layer of transcriptomic regulation by construction: a regulatory event
that raises one isoform of a gene while lowering another leaves the gene's
total expression unchanged, yet can substantially alter proteome composition.
Within-gene transcript abundances form a *composition* 鈥?a vector of parts
carrying only relative information 鈥?and analyses that ignore this structure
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
transcripts at a 4.8% false-discovery rate under pure proportion shifts,
whereas abundance-based methods (edgeR, DESeq2) reported 25鈥?6% false
positives on unaffected genes. A corrected head-to-head against the count-based
limma/edgeR `diffSplice` pipeline shows the two methods are statistically
comparable 鈥?similar null calibration in simulation (FDR 鈮?0.05 for both) and
overlapping, moderate effect sizes on real RSEM expected counts 鈥?and we make
no comparative-advantage claim; an earlier draft's apparent calibration
advantage was an artefact of our own misuse of `diffSplice` (intercept vs
group-contrast column), which we document and retract. Robustness analyses
show the CLR pipeline is insensitive to the proportion floor and that large
pseudocounts dilute true log-fold changes. Pan-cancer application across TCGA
showed significant ratio reprogramming in 10/10 multi-transcript genes;
housekeeping genes (GAPDH, ACTB) were *not* inert negative controls, a finding
we report as a caution against their use in proportion-based validation; a
within-tumour split-half control (4,593 vs 4,593 random halves) confirmed
calibration at the nominal level (4.25% significant at *P* < 0.05). For
the case-study gene *KAZN*, transcript-level directions were coherent across
isoforms. Cohort-specific associations between *KAZN* ratio features and
survival were observed (LUAD, KIRP) but did **not** generalise in
leave-one-cohort-out validation (all hold-outs negative); we therefore make no
claim of generalisable incremental prognostic value.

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
constant, gene-level analysis records no signal 鈥?even though the cell has
effectively switched one protein variant for another. This *transcript
switching* is increasingly recognised as a distinct regulatory layer, and
transcript-usage changes have been implicated in cancer progression.

Two families of methods address transcript-level regulation, each with a
blind spot relevant here. Count-based differential transcript usage (DTU)
pipelines 鈥?exemplified by the limma `diffSplice` workflow on
`voomLmFit`-transformed data, and by feature-level count models in DEXSeq and
DRIMSeq 鈥?test whether transcript usage differs between conditions. These
tools are powerful and well maintained, but they are built around feature-
level modelling of counts rather than the compositional geometry of
within-gene proportions, and they typically require integer counts and
gene-level aggregation metadata. Separately, count-based pipelines (edgeR,
DESeq2) applied naively to transcript totals test absolute abundance: under a
pure proportion shift, transcripts that are not actively regulated are
mechanically displaced as their neighbours gain or lose share, and
total-abundance tests misread this compositional cascade as regulation.

We introduce **TranscriptRatio**, a workflow in which the transcript
*proportion* 鈥?not the transcript total 鈥?is the object of inference, and in
which the proportion vector is treated explicitly as a composition. The
statistical core 鈥?CLR transformation followed by moderated *t*-statistics
鈥?is not itself novel: log-ratio transforms are standard in compositional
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
transcript matrices (198,619 transcripts 脳 10,535 samples) without loading
them into memory. We benchmark the pipeline against abundance-based and
usage-based methods on simulations with known truth, including a corrected
head-to-head against the `diffSplice` workflow, and apply it pan-cancer to
TCGA with *KAZN* as the core case study.

We position TranscriptRatio as a practical *application* contribution rather
than a methodological one: the statistical core is assembled from established
compositional and moderated-*t* machinery, and a corrected head-to-head (搂2.3)
shows it is statistically comparable to the established `diffSplice` route
rather than superior to it. Its value proposition is workflow-level 鈥?TPM-style
input without integer counts or `catchRSEM`, within-gene proportion geometry,
ratio-structure clustering, memory-safe streaming on very large matrices, and
a pre-specified, leave-one-cohort-out-disciplined prognosis module 鈥?and we
report the negative and correction-laden results (LOCO uniformly negative;
retracted calibration-advantage claim; housekeeping genes not inert) with the
same prominence as the positive ones.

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
fits nested Cox models 鈥?a base model on gene-level expression and a full
model adding ratio feature(s) 鈥?reporting the likelihood-ratio test (LRT),
change in AIC, and change in Harrell's C-index. For large matrices,
`extract_gene_block` streams only the rows of interest (chunked `data.table`
reads), so a 198,619-transcript 脳 10,535-sample matrix can be interrogated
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
5鈥?.5% at 伪 = 0.05, confirming that the CLR + moderated-*t* pipeline is well
calibrated when no signal is present (Table 1).

Under a **ratio-shift** scenario (40% of genes had 1鈥? transcripts actively
shifted by |log2FC| = 0.8 with gene-internal re-normalisation; gene totals and
library sizes matched), TranscriptRatio was the only method to simultaneously
achieve low false positives on unaffected genes (5.1%) and full power on
actively switched transcripts (100%) (Table 2). The abundance-based methods
edgeR and DESeq2 produced 25.2% and 36.3% false positives on *nullgene*
transcripts 鈥?the compositional cascade of a pure proportion shift misread as
abundance change. DRIMSeq was conservative (42% power), and DEXSeq was the
closest competitor (4.9% FDR, 95% power).

### 2.3 Head-to-head with the count-based diffSplice pipeline

To position the workflow against the standard count-based DTU route, we
implemented the `diffSplice` pipeline (DGEList 鈫?TMM normalisation 鈫?`voomLmFit` 鈫?`limma::diffSplice` with gene identifiers) and compared it with
TranscriptRatio both in simulation and on real transcript quantifications.
This comparison went through an important correction that we document here
because it changes the interpretation materially.

**A column-selection error and its correction.** In our first implementation
we extracted the per-transcript moderated *t* *P*-values as the first column
of `diffSplice`'s output matrix. `diffSplice` returns a two-column matrix:
the first column is the *intercept* (a test that a transcript's usage differs
from the gene average across all samples) and the second is the *group
contrast* (feature log-fold-change versus the gene-mean log-fold-change) 鈥?the quantity that answers the DTU question. Using the intercept column
produced a spurious signature of null over-rejection: under a strict null
the apparent false-discovery rate was 鈮?.95 and moderated *t* statistics
reached |t| 鈮?85鈥?45, in both our simulator and on real RSEM expected counts.
We diagnosed this as a bug in our invocation, not a property of `diffSplice`
(`benchmarks/diag_diffsplice_coef2.R`). With the correct contrast column, the
same strict-null simulation is well calibrated (per-transcript FDR 鈮?0.05,
max |t| 鈮?3.6), matching TranscriptRatio's calibration. All `diffSplice`
numbers reported below use the corrected contrast column.

**Simulation (corrected).** On the v5 simulator (independent negative-binomial
counts, K = 6 transcripts/gene), the two methods are comparably calibrated
and similarly powerful (Table 5a): under the strict null, FDR 0.056
(TranscriptRatio) vs 0.053 (`diffSplice`); under the ratio shift, FDR 0.048 vs
0.051, with active-transcript power 1.000 vs 0.975. We therefore make **no
claim of a calibration or detection advantage** for TranscriptRatio over
`diffSplice` in this setting; the two routes are statistically equivalent on
simulated data with known truth.

**Real data (corrected).** We ran both methods on the Xena
`TcgaTargetGtex_expected_count` matrix (RSEM expected counts, fractional EM
values), restricted to the same 10 multi-transcript genes (148 transcripts;
CEBPA excluded as single-transcript) and 9,908 TCGA tumour (鈭?1) versus
normal (鈭?1) samples. Because expected counts are fractional, `voomLmFit` is
the documented non-integer route; we note that the Baldoni et al. (2025)
workflow additionally recommends `catchRSEM` to divide out quantification
uncertainty, which was not available for our R version and is therefore not
applied 鈥?a caveat that cuts against `diffSplice`'s calibration on these
inputs, not ours. Samples with zero library size within a gene block were
dropped (one, for *BCL2L1*) and both methods were applied to the same
samples. On real data the two methods are again broadly consistent
(Table 5b): `diffSplice` produced moderated *t* statistics of |t| = 4.9鈥?8.7
with 43鈥?2% of transcripts significant at FDR < 0.05, and TranscriptRatio
produced |t| = 3.7鈥?3.3 with 43鈥?00% significant. TranscriptRatio flagged a
somewhat higher fraction of significant transcripts in most genes, but with
smaller effect sizes; without ground-truth usage labels on real data we
cannot determine which is more accurate, and we make no comparative claim.

**What the comparison establishes.** After correction, the honest summary is
that TranscriptRatio and `diffSplice` are statistically comparable: similar
null calibration in simulation, similar moderate effect sizes and overlapping
detections on real data. TranscriptRatio's distinguishing features are not
statistical superiority but workflow convenience 鈥?TPM-style abundance input
without integer counts or `catchRSEM`, within-gene proportion computation,
ratio-structure clustering, and an integrated (pre-specified, LOCO-validated)
incremental-prognosis module. We present the corrected comparison precisely
because our earlier draft's apparent "calibration advantage" was an artefact
of our own misuse of `diffSplice`, and we would rather report that than
rely on it.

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
possible 鈥?the proportion test may be anti-conservative, or housekeeping
genes genuinely undergo transcript-usage shifts in tumours (isoform changes
of GAPDH and ACTB have been reported in cancer contexts). We note that the
per-transcript effects were mostly small in absolute proportion terms, and
that the method's calibration evidence rests on the controlled strict-null
simulation (Table 1: FDR 0.059), not on these genes. The practical lesson is
that housekeeping genes should not be assumed to be composition-inert and
used as negative controls in proportion-based validation; where a true null
is required, simulated data with known truth remain the appropriate
instrument. We report this explicitly rather than omitting the observation.

To extend this beyond two genes we sampled 30 random multi-transcript genes
(seed 20261216; 212 transcripts in total) from the 15 GB TPM matrix and ran
the same tumour-vs-normal test. The significant fraction was far above the
nominal 5%: 79% of transcripts at *P* < 0.05 and 78% at BH-FDR < 0.05, with
26/30 genes showing at least one FDR-significant transcript. This is not a
calibration failure. The effects were real but small (median |logFC| = 0.16;
only 1.9% of transcripts exceeded |logFC| = 1), and the tumour arm is large
(9,186 samples), so the moderated *t* test has ample power to detect genuine
but modest tumour-associated isoform-usage shifts. Random genes are therefore
not a valid null for a tumour-vs-normal comparison. To obtain a proper
empirical null we split the tumour samples randomly in half (4,593 vs 4,593;
seed 20261216) and re-ran the test: the significant fraction returned to the
nominal level (4.25% at *P* < 0.05, 0.94% at BH-FDR < 0.05; median |logFC|
= 0.014; only 2/30 genes with any FDR-significant transcript). This
within-tumour split-half control, together with the strict-null simulation
(Table 1), is the calibration evidence; the random-gene tumour-vs-normal
result is reported as a caution that "random genes" are not composition-
inert contrasts in tumour tissue.

### 2.6 Ratio testing detects more than total-expression testing

Contrasting the proportion (ratio) test against a total-abundance test
(limma on log2(TPM+1) of transcript totals) across cohorts and genes, for
*KAZN* the ratio test flagged a higher fraction of significant transcripts
than the total test (mean 0.88 vs 0.57). The dissociation was steepest in
STAD, where the ratio test reached a maximum |logFC| of 1.54 while the total
test reached only 0.32 鈥?evidence that the *KAZN* signal in stomach cancer is
compositional rather than abundance-driven.

### 2.7 KAZN transcript-level biology

At the transcript level in LUAD, the *KAZN* ratio results were coherent:
ENST00000376030.6 (logFC = 鈭?.97, *P* = 3脳10鈦宦测伕) and ENST00000400797.3
(logFC = 鈭?.17, *P* = 8脳10鈦宦光伔) were strongly down, while ENST00000376028.8
(+1.04) and ENST00000503743.5 (+1.03) were strongly up 鈥?a coordinated
down/up restructuring rather than scattered noise. Two minor isoforms behaved
differently by cohort: ENST00000361144.9 was not significant in LUAD but
significantly down in KIRP (logFC = 鈭?.75, *P* = 9脳10鈦烩伒), and
ENST00000400798.6 鈥?the most abundant *KAZN* transcript 鈥?was largely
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
*P* = 0.007, 螖C-index = +0.019) and **LUAD** (*P* = 0.028, 螖C-index = +0.021,
consistent with the direction-based score's *P* = 0.026), and non-significant
elsewhere. Under `pc1`, KIRC (*P* = 0.010), LUSC (*P* = 0.012) and KIRP
(*P* = 0.034) were significant 鈥?but KIRC and LUSC were *not* significant
under `var_top2`, demonstrating that the choice of pre-specified rule
materially changes which cohorts appear informative (Table 6).

To test generalisability we performed leave-one-cohort-out (LOCO)
validation: the switching feature was fitted in five cohorts and tested in
the held-out sixth. **All six hold-outs were negative** (LRT *P* = 1,
螖AIC = 鈭?, 螖C-index = 0; Table 7). The cohort-specific signals do not
transfer. We read this uniformly negative result strictly: if the switching
survival association were a generalisable biological signal it should show at
least partial transferability across cohorts; its complete absence here is
more consistent with cohort-specific confounding or noise than with a robust
prognostic effect. We therefore do **not** claim that the `survival_increment`
module has demonstrated practical, cross-cohort utility on these data, and we
report the negative result rather than selecting the positive cohorts.

### 2.9 Robustness: pseudocount and floor sensitivity

Because the CLR requires log-ratios, a pseudocount is added before
transformation. On a sparse, zero-inflated simulation matrix (15% exact
zeros), varying the floor (10鈦烩伕鈥?0鈦烩伌) had no effect on results, confirming
the default floor of 10鈦烩伓 is robust. The pseudocount mattered more: raising
it from 10鈦烩伌 to 1 increased the number of nominally significant transcripts
(11 鈫?17) but collapsed the median absolute logFC (0.58 鈫?0.04), i.e., large
pseudocounts manufacture marginal significance by diluting true effects
toward zero (Table 8). The default of 0.01 (TPM scale) sits in the regime
where effects are preserved and log-of-zero is avoided.

---

## 3 Discussion

Transcript proportion reprogramming is a real and quantifiable regulatory
layer that gene-level analysis cannot see. TranscriptRatio's contribution is
not a new statistic 鈥?CLR transforms and moderated *t*-tests are established
鈥?but an integrated, memory-safe workflow that makes compositional DTU
practical on transcript TPM matrices without raw counts, with clustering and
an incrementally-disciplined prognosis module attached. The benchmarking
shows the practical consequence of the abundance/composition confusion: when
only composition changes, abundance-based methods manufacture false
positives on unaffected transcripts, while the proportion test retains power
and controls error.

Several limitations merit emphasis, several of them newly quantified in this
revision. **First**, the head-to-head against `diffSplice` is a corrected,
comparative benchmark, not an advantage claim: after fixing a column-selection
error in our invocation (intercept vs group-contrast column; 搂2.3), the two
methods show comparable null calibration in simulation and overlapping,
moderate effect sizes on real data. An earlier draft's apparent calibration
advantage was an artefact of our misuse and has been retracted. Two residual
caveats remain: `catchRSEM` (Baldoni et al. 2025), which the `diffSplice`
workflow recommends for RSEM inputs to divide out quantification uncertainty,
was not available for our R version and is not applied; and the real-data
comparison lacks ground-truth usage labels, so it is descriptive only.
**Second**, the incremental survival analysis is qualified and largely
negative: pre-specified features are significant in LUAD and KIRP under one
rule, but the significant cohorts depend on the selection rule, and
leave-one-cohort-out validation was uniformly negative 鈥?*KAZN* switching
survival signals do not transfer across cohorts, and we do not claim a
generalisable prognostic utility for the `survival_increment` module.
**Third**, housekeeping genes GAPDH and ACTB
showed significant proportion shifts in tumour versus normal, and 30 random
multi-transcript genes were likewise mostly significant in the same contrast
(79% at *P* < 0.05, small effect sizes) 鈥?so neither housekeeping nor random
genes can serve as assumed-inert negative controls for tumour-vs-normal;
calibration evidence comes from simulated truths and a within-tumour
split-half control (4.25% significant, nominal level). **Fourth**, the CLR + moderated-*t* approach treats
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
transcript matrices. We hope the framework, its honest benchmarking 鈥?including results that cut against it 鈥?will support broader adoption of
proportion-aware transcriptomics.

---

## 4 Availability and implementation

TranscriptRatio is an R package (鈮?4.1) released under the MIT license.
Source code, documentation, vignette, benchmark scripts, and data-source
provenance are available at https://github.com/zhumaxim/TranscriptRatio
(release v0.1.0; Zenodo DOI to be assigned). All external datasets are
public (UCSC Xena TcgaTargetGtex RSEM isoform TPM; GENCODE v23; Xena
phenotype and survival tables) and documented in `data/SOURCES.md`.

---

## Tables

**Table 1. Type-I error under the strict null (FDR at 伪 = 0.05).**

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

| Cohort | n | LRT P | 螖AIC | 螖C-index |
|---|---|---|---|---|
| LUAD | 500 | 0.026 | +2.98 | +0.028 |
| STAD | 388 | 0.074 | +1.19 | +0.030 |
| BRCA | 1077 | 0.081 | +1.04 | +0.015 |
| KIRC | 528 | 0.269 | 鈭?.78 | +0.007 |
| KIRP | 285 | 0.482 | 鈭?.50 | +0.026 |
| LUSC | 491 | 0.894 | 鈭?.98 | 鈭?.000 |

**Table 5a. Simulated head-to-head with the count-based diffSplice pipeline
(corrected contrast column; FDR at 伪 = 0.05). The two methods are statistically
comparable; see 搂2.3 for the column-selection correction.**

| Scenario | Method | fdr_null | power_active |
|---|---|---|---|
| Strict null | TranscriptRatio | 0.056 | 鈥?|
| Strict null | diffSplice | 0.053 | 鈥?|
| Ratio shift | TranscriptRatio | 0.048 | 1.000 |
| Ratio shift | diffSplice | 0.051 | 0.975 |

**Table 5b. Real-data head-to-head on Xena TCGA/GTEx expected counts
(corrected contrast column; RSEM EM fractional counts; TCGA tumour 鈭?1 vs
normal 鈭?1; 9,908 samples, 10 genes, 148 transcripts; frac = fraction of
transcripts significant at FDR < 0.05; max|t| = maximum absolute moderated
*t* across the gene's transcripts). Descriptive only 鈥?no ground-truth usage
labels exist, so this is not a power/FDR comparison (搂2.3).**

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
(availability caveat, 搂2.3).

**Table 6. Pre-specified survival feature rules (nested Cox; direction-
independent selection).**

| Cohort | n | var_top2 LRT P | 螖C | pc1 LRT P | 螖C |
|---|---|---|---|---|---|
| KIRC | 526 | 0.779 | 鈭?.001 | **0.010** | 鈭?.001 |
| LUAD | 498 | **0.028** | +0.021 | 0.710 | 鈭?.000 |
| KIRP | 284 | **0.007** | +0.019 | **0.034** | +0.008 |
| LUSC | 489 | 0.105 | +0.006 | **0.012** | +0.048 |
| STAD | 387 | 0.353 | 鈭?.008 | 0.089 | +0.065 |
| BRCA | 1072 | 0.437 | +0.037 | 0.932 | +0.008 |

**Table 7. Leave-one-cohort-out validation of the switching feature (all
hold-outs negative).**

| Held out | n_train | n_test | LRT P | 螖AIC | 螖C-index |
|---|---|---|---|---|---|
| KIRC | 2805 | 526 | 1.000 | 鈭? | 0 |
| LUAD | 2822 | 498 | 1.000 | 鈭? | 0 |
| KIRP | 3047 | 284 | 1.000 | 鈭? | 0 |
| LUSC | 2837 | 489 | 1.000 | 鈭? | 0 |
| STAD | 2921 | 387 | 1.000 | 鈭? | 0 |
| BRCA | 2243 | 1072 | 1.000 | 鈭? | 0 |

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
transcript fraction (fill) and max |logFC| (size) across 10 genes 脳 cohorts;
*KAZN* core panel.

**Fig 4. Ratio vs total, and KAZN transcript structure.** (a) Ratio vs
total-expression significant fraction per cohort/gene. (b) *KAZN* transcript
proportions across cohorts, with LUAD-level directions annotated.

**Fig 5. Head-to-head with diffSplice (to be produced; corrected contrast
column).** (a) Simulated: null FDR and active power for TranscriptRatio vs
`diffSplice` 鈥?the two are comparable (no advantage claim; see 搂2.3). (b) Real
data: per-gene fraction significant and max |t| for TranscriptRatio vs
`diffSplice` on Xena expected counts (TCGA tumour vs normal), descriptive only.

**Fig 6. Survival robustness (to be produced).** (a) Pre-specified feature
rules (var_top2 vs pc1) by cohort. (b) Leave-one-cohort-out validation 鈥?all
negative. (c) Pseudocount sensitivity.

---

## Author's notes (remove before submission)

1. **CRITICAL CORRECTION (v0.3, 2026-12-16): diffSplice column-selection
   bug.** `limma::diffSplice` returns a 2-column matrix `[(Intercept),
   <group-contrast>]`. All v0.2 benchmarks extracted `[,1]` (the intercept /
   average-usage test) instead of `[,2]` (the DTU group contrast), which
   produced a spurious "diffSplice over-rejects under the null" signature
   (null FDR 鈮?0.95, |t| up to 145) in both simulation and real data. With
   `[,2]` the null is well calibrated (FDR 鈮?0.05, |t| 鈮?3.6) and the two
   methods are statistically comparable. Diagnosis:
   `benchmarks/diag_diffsplice_coef2.R`, `diag_diffsplice_null_cause.R`,
   `diag_diffsplice_robust.R`. v5 sim + real-data head-to-head re-run with the
   fix (`sim_benchmark_v5_diffsplice.R`, `real_counts_step2_head2head.R`).
   **The v0.2 "calibration advantage" narrative is RETRACTED.** Do not restore
   it. 搂2.3, Table 5a/5b, Abstract, and limitations updated accordingly.
2. **catchRSEM not applied.** The Baldoni et al. (2025) `diffSplice` workflow
   recommends `catchRSEM` on RSEM inputs to divide out quantification
   uncertainty; `catchRSEM` is not installable for R 4.6.1 here (no matching
   build). This caveat cuts against `diffSplice`'s calibration on our real
   inputs, not ours; stated in 搂2.3. If a reviewer demands it, note the
   availability blocker rather than faking it.
3. **Empirical negative control (v0.3, COMPLETE):** `benchmarks/negctl_random_extract.R`
   samples 30 random multi-transcript genes (seed 20261216; 212 transcripts)
   from the 15 GB TPM matrix. Two analyses: (a) tumour-vs-normal
   (`benchmarks/negctl_calibration_test.R` -> `negctl_calibration_results.tsv`):
   79% significant at *P* < 0.05, 78% at BH-FDR < 0.05, 26/30 genes with >=1
   FDR-significant transcript, but effects small (median |logFC| = 0.16) 鈥?   random genes are NOT a valid null for tumour-vs-normal (real isoform
   switching is ubiquitous). (b) within-tumour split-half constructive null
   (`benchmarks/negctl_splithalf_test.R` -> `negctl_splithalf_results.tsv`):
   4,593 vs 4,593 random tumour halves give 4.25% at *P* < 0.05 and 0.94% at
   BH-FDR < 0.05 (median |logFC| = 0.014; 2/30 genes) 鈥?calibration confirmed
   at nominal level. Reported in 搂2.5. Note: the extraction script had to be
   fixed twice (version-stripping match bug; header read via `fread(skip=1)`
   returned the first data row as column names 鈥?replaced with `readLines`).
   The matrix is only ~198,620 rows x 10,535 samples, so a full scan takes
   ~10 min, not hours.
4. **Unverified external claims to check or drop:** (a) the 2025 limma/edgeR
   unified DTU pipeline claim (Bioconductor 3.21, April 2025) 鈥?not verified
   (web search unavailable); 搂1 currently describes diffSplice generically
   without a date/version claim; (b) the 2025 NSCLC *KAZN* 9-isoform paper
   (pro-apoptotic ENST00000361144.9 etc.) 鈥?could not verify existence; 搂2.7
   uses only locally traceable TCGA results and does not cite it; add only if
   the user can confirm the reference; (c) Baldoni et al. 2025 (NAR 53(22),
   gkaf1305) 鈥?now cited in 搂2.3 for the catchRSEM recommendation; verify the
   DOI before submission.
5. **Submission-type decision (v0.3 leaning):** reframe as an Application Note
   / Methods-style short paper. The statistical core (CLR + moderated *t*) is
   not novel, the corrected head-to-head shows no advantage over `diffSplice`,
   and LOCO is uniformly negative; the honest contribution is a practical
   compositional DTU *workflow* (TPM input, clustering, streaming extraction,
   pre-specified + LOCO-disciplined prognosis module), not a new statistic.
6. **Zenodo DOI** pending user upload of v0.1.0 archive.
7. **Single-cell KIRC demo** remains shelved (KAZN too weak, 89.5% zeros);
   decide before submission: replace gene or state as negative/future work.
8. Figs 5鈥? do not yet exist; 搂2.3/2.8/2.9 numbers are all traceable to
   `benchmarks/bench_v5_*_raw.csv`, `benchmarks/prespec_feature_rules.tsv`,
   `benchmarks/loco_validation.tsv`, `benchmarks/pseudocount_sensitivity.csv`,
   `benchmarks/negative_control_results.tsv`,
   `benchmarks/real_head2head_results.tsv`,
   `benchmarks/real_head2head_summary.tsv`,
   `benchmarks/diag_diffsplice_coef2.R`, and
   `phase3/phase3_cohort_results.tsv`.

---

*Manuscript draft v0.3 鈥?generated 2026-12-16. Supersedes v0.2
(`manuscript_v0.2.md`, preserved) and v0.1 (`manuscript.md`, preserved). All
numbers traceable to `phase3/*.tsv`, `benchmarks/*.csv|tsv`, and
`benchmarks/PHASE2_BENCHMARK_REPORT.md`.*
