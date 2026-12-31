# TranscriptRatio: uncertainty-aware differential transcript usage from inferential replicates — a repositioned workflow

**Maxim Zhu**

Independent researcher · zhu.maxim@gmail.com

*Manuscript draft v0.4 — 2026-12-22. Revision relative to v0.3: full
repositioning from an Application Note (practical compositional DTU workflow)
to an original methodological contribution — uncertainty-aware DTU, modelling
transcript-quantification inferential uncertainty as a first-class input to
moderated-t inference. Structure: Part I (Sections 1–4, Tables 1–8) preserves
the v0.3 compositional-workflow record verbatim, including its
honest-negative-results framing; Part II (P2.1–P2.6, Tables 9–11, Figs 7–8,
placed after Part I's Discussion) adds the new SRP229747 empirical work:
Salmon 2.14 Gibbs re-quantification of 100 LUAD/normal samples,
hand-constructed inferential-replicate SummarizedExperiment, and a verified
head-to-head of swish (DTE) vs satuRn (DTU) that motivates the
uncertainty-informed moderated-t design. Note: an earlier version of Part I
carried encoding artefacts from a PowerShell-pipe conversion; these have been
fully repaired in v0.4 (Part I restored from the clean pre-corruption text,
byte-verified against the corrupted backup).*

---

# PART I — The compositional TranscriptRatio workflow (v0.3 record)

# TranscriptRatio: a compositional differential-transcript-usage workflow with integrated ratio clustering and incremental prognostic assessment

**Maxim Zhu**

Independent researcher · zhu.maxim@gmail.com

*Manuscript draft v0.3 — 2026-12-16. Revision relative to v0.2: corrected a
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
transcripts at a 4.8% false-discovery rate under pure proportion shifts,
whereas abundance-based methods (edgeR, DESeq2) reported 25–36% false
positives on unaffected genes. A corrected head-to-head against the count-based
limma/edgeR `diffSplice` pipeline shows the two methods are statistically
comparable — similar null calibration in simulation (FDR ≈ 0.05 for both) and
overlapping, moderate effect sizes on real RSEM expected counts — and we make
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
usage-based methods on simulations with known truth, including a corrected
head-to-head against the `diffSplice` workflow, and apply it pan-cancer to
TCGA with *KAZN* as the core case study.

We position TranscriptRatio as a practical *application* contribution rather
than a methodological one: the statistical core is assembled from established
compositional and moderated-*t* machinery, and a corrected head-to-head (§2.3)
shows it is statistically comparable to the established `diffSplice` route
rather than superior to it. Its value proposition is workflow-level — TPM-style
input without integer counts or `catchRSEM`, within-gene proportion geometry,
ratio-structure clustering, memory-safe streaming on very large matrices, and
a pre-specified, leave-one-cohort-out-disciplined prognosis module — and we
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
`voomLmFit` → `limma::diffSplice` with gene identifiers) and compared it with
TranscriptRatio both in simulation and on real transcript quantifications.
This comparison went through an important correction that we document here
because it changes the interpretation materially.

**A column-selection error and its correction.** In our first implementation
we extracted the per-transcript moderated *t* *P*-values as the first column
of `diffSplice`'s output matrix. `diffSplice` returns a two-column matrix:
the first column is the *intercept* (a test that a transcript's usage differs
from the gene average across all samples) and the second is the *group
contrast* (feature log-fold-change versus the gene-mean log-fold-change) —
the quantity that answers the DTU question. Using the intercept column
produced a spurious signature of null over-rejection: under a strict null
the apparent false-discovery rate was ≈0.95 and moderated *t* statistics
reached |t| ≈ 85–145, in both our simulator and on real RSEM expected counts.
We diagnosed this as a bug in our invocation, not a property of `diffSplice`
(`benchmarks/diag_diffsplice_coef2.R`). With the correct contrast column, the
same strict-null simulation is well calibrated (per-transcript FDR ≈ 0.05,
max |t| ≈ 3.6), matching TranscriptRatio's calibration. All `diffSplice`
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
CEBPA excluded as single-transcript) and 9,908 TCGA tumour (−01) versus
normal (−11) samples. Because expected counts are fractional, `voomLmFit` is
the documented non-integer route; we note that the Baldoni et al. (2025)
workflow additionally recommends `catchRSEM` to divide out quantification
uncertainty, which was not available for our R version and is therefore not
applied — a caveat that cuts against `diffSplice`'s calibration on these
inputs, not ours. Samples with zero library size within a gene block were
dropped (one, for *BCL2L1*) and both methods were applied to the same
samples. On real data the two methods are again broadly consistent
(Table 5b): `diffSplice` produced moderated *t* statistics of |t| = 4.9–18.7
with 43–82% of transcripts significant at FDR < 0.05, and TranscriptRatio
produced |t| = 3.7–13.3 with 43–100% significant. TranscriptRatio flagged a
somewhat higher fraction of significant transcripts in most genes, but with
smaller effect sizes; without ground-truth usage labels on real data we
cannot determine which is more accurate, and we make no comparative claim.

**What the comparison establishes.** After correction, the honest summary is
that TranscriptRatio and `diffSplice` are statistically comparable: similar
null calibration in simulation, similar moderate effect sizes and overlapping
detections on real data. TranscriptRatio's distinguishing features are not
statistical superiority but workflow convenience — TPM-style abundance input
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
revision. **First**, the head-to-head against `diffSplice` is a corrected,
comparative benchmark, not an advantage claim: after fixing a column-selection
error in our invocation (intercept vs group-contrast column; §2.3), the two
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
leave-one-cohort-out validation was uniformly negative — *KAZN* switching
survival signals do not transfer across cohorts, and we do not claim a
generalisable prognostic utility for the `survival_increment` module.
**Third**, housekeeping genes GAPDH and ACTB
showed significant proportion shifts in tumour versus normal, and 30 random
multi-transcript genes were likewise mostly significant in the same contrast
(79% at *P* < 0.05, small effect sizes) — so neither housekeeping nor random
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

# PART II — Uncertainty-aware differential transcript usage: repositioning TranscriptRatio

*Location note: Part II is placed here, after Part I's Discussion, so that
Part I reads as a self-contained historical record. Part II contains the
repositioned Abstract, the new SRP229747 empirical work (P2.1–P2.7),
Part II Tables 9–11 and 13b, Supplementary Table S1, Figure legends
7–9, and Part II author's notes.
This part supersedes the Application-Note positioning of v0.1–v0.3.*

---

## Abstract (Part II)

**Motivation:** Transcript quantifiers such as Salmon and RSEM resolve
read-to-transcript ambiguity by generating inferential replicates (Gibbs
samples or bootstrap resamples), but existing downstream methods use this
uncertainty only to *remove* it — `catchRSEM`/`catchSalmon` divide out
quantification overdispersion before testing, and `diffSplice` operates on
point estimates. Methods that *do* use inferential replicates for inference
(`swish`, `satuRn`) target differential expression or differential transcript
usage with either a permutation framework (`swish`) or a quasi-binomial GLM
with post-hoc empirical-null correction (`satuRn`). Nobody has placed
inferential uncertainty *inside* the variance structure of a moderated *t*
test, the workhorse of small-sample genomics.

**Results:** We reposition TranscriptRatio as an **uncertainty-aware DTU**
method in which the inferential variance of transcript abundance is a
first-class input to moderated *t* shrinkage. On SRP229747 (GSE140343; 51
LUAD tumours, 49 paired-context clinical normal lungs; PE300), we quantified
with Salmon 2.14 (selective alignment, GENCODE v36, `--numGibbsSamples 20`)
and built a hand-constructed SummarizedExperiment carrying counts, effective
lengths, and 20 inferential replicates per transcript (231,288 transcripts ×
100 samples). A head-to-head of `swish` (fishpond 2.18.0, transcript level;
gene-level aggregation via local TxDb v36) against `satuRn` 1.20.0
(quasi-binomial DTU with locfdr empirical correction) shows: (i) `swish`
flags 69,852 of 111,959 tested transcripts at q < 0.05 (62.4%); (ii)
`satuRn`'s unadjusted BH FDR flags 81,625 of 168,141 transcripts (48.5%) but
its empirical locfdr correction collapses this to 630 transcripts (0.37%,
395 genes) — a ~130-fold compression indicating severe mis-calibration of
the quasi-binomial variance on this dataset; (iii) the two methods' effect
estimates measure different quantities (expression change vs usage change)
and are near-uncorrelated overall (r = −0.005) but 96% sign-concordant among
double-significant transcripts; (iv) `swish` detection rate is flat across
InfRV quartiles (60–63%), evidence that its permutation null already
absorbs RTA uncertainty.

We then executed the uncertainty-injection evaluation that this repositioning
implies. We report it as mechanism groundwork for the calibration layer
(P2.7): within limma's moderated-*t* framework, divided counts, observation
weights, and a prior-variance covariate are indistinguishable
(empirical-Bayes shrinkage absorbs per-transcript variance information at
every injection point); within satuRn, φ-injection arms *are*
distinguishable, but a simulation with known truth shows they remove
gene-mates carrying real composition changes rather than false positives.
The failure of every injection route localises the problem: it lies not in
the test statistic but in the calibration of the null distribution.

The positive contribution replaces injection with **calibration**: a
method-agnostic empirical-null layer built from random within-tumour
split-half pseudo-contrasts. Null-uniformity diagnostics reveal the
mechanism of the 130-fold compression — satuRn's null p-values are
inflated (7.7% vs nominal 5%) by quasi-binomial variance misspecification,
which breaks regular BH-FDR. Calibrating observed p-values against the
empirical null restores nominal behaviour and leaves already-calibrated
frameworks (limma) essentially unchanged. The inflation is
**dataset-dependent, not universal**: on an independent dataset (satuRn's
bundled Tasic example) the same diagnostic returns 0.0539 against 0.0767
here, and a fourth framework (the divided-counts diffSplice route) returns
0.0424 — near nominal — which is the strongest argument for shipping the
diagnostic itself
(implemented as `null_uniformity()` / `split_half_null()` /
`calibrate_null()` / `diagnose_and_repair()`). Cross-framework
significant-set convergence is reported as a secondary observation: the
DTU-vs-DTE Jaccard is 0.759 (stable across four split seeds and age
stratification), but the like-for-like DTU-vs-DTU Jaccard is 0.431 — a
power asymmetry, not directional conflict. DTU FDR can therefore be
repaired after the fact, without touching the test statistic. A fourth
framework — the divided-counts diffSplice route — returns the same
near-nominal null (frac < 0.05 = 0.0424), confirming the calibration is
not an artefact of the test family.

**Availability:** Open-source under the MIT license at
https://github.com/zhumaxim/TranscriptRatio (Zenodo DOI pending).

---

## P2.1 Motivation: the uncertainty gap in DTU methodology

RNA-seq transcript quantification is intrinsically uncertain: a read can
align to multiple transcripts (read-to-transcript ambiguity, RTA), and
point estimates (EM/VBEM means) carry no record of how much ambiguity
remained. Salmon and RSEM address this by generating *inferential
replicates* — Gibbs posterior samples or bootstrap resamples of the
assignment — which make the uncertainty explicit and per-transcript.

Three downstream strategies exist for this uncertainty, and none occupies
the space we propose:

1. **Removal before testing.** `catchRSEM`/`catchSalmon` (Baldoni et al.
   2025) estimate RTA overdispersion from inferential replicates and divide
   it out, so that subsequent count models (`diffSplice`, edgeR, DESeq2)
   see "clean" counts. The uncertainty is consumed, not modelled.
2. **Permutation inference.** `swish` (Van Buren et al. 2021) builds a
   null distribution from the inferential replicates themselves, so
   quantification uncertainty is absorbed into the test statistic's
   reference distribution. Powerful, but the permutation framework is
   computationally heavy and does not borrow information across features
   the way empirical-Bayes shrinkage does.
3. **Post-hoc empirical correction.** `satuRn` (Gilis et al. 2021) fits a
   quasi-binomial GLM per gene and corrects the resulting *P*-values with a
   locfdr empirical null. The correction is a patch applied after a
   variance model that, as we show below (P2.4), can be badly miscalibrated.

**The gap:** no existing method places inferential variance *inside* the
variance structure of a moderated *t* test — the empirical-Bayes framework
that dominates small-sample genomics (limma). Moderated *t* stabilises
per-feature variance by borrowing across features; inferential variance is
exactly the per-feature quantity that borrowing should account for. This is
the methodological space TranscriptRatio v0.4 targets.

---

## P2.2 Data and quantification (SRP229747)

SRP229747 (GSE140343, PRJNA589320) contains 100 paired-end (2 × 150 bp,
HiSeq X Ten) RNA-seq libraries: 51 LUAD tumours and 49 clinical normal lung
tissues. Group assignment was resolved from `SraRunTable.txt` via
`source_name` (51 `LUAD` / 49 `Clinical normal lung tissue`), which we
verified is fully consistent with `disease_state` (49 `normal tissue` / 51
NA) by cross-tabulation.

Quantification was performed with Salmon 2.14.0 in selective-alignment
mode against a GENCODE v36 (GRCh38.p13 / Ensembl 100) index, with
`--numGibbsSamples 20` to generate 20 Gibbs posterior inferential
replicates per sample (Baldoni et al. 2025 recommend Gibbs over bootstrap
for efficiency and low-expression stability). Mapping rates ranged from
86.8% to 93.5%. All 100 samples produced complete quantification output
(`quant.sf` + `aux_info/bootstrap/bootstraps.gz` + `aux_info/meta_info.json`).

**Technical note (Salmon 2.x binary inferential replicates).** In Salmon
2.x, `bootstraps.gz` is *not* a TSV: decompressed, it is a raw float64
column-major binary of dimension 231,288 transcripts × 20 replicates
(4,625,760 doubles = 37,006,080 bytes). The transcript order is given by
`names.tsv.gz` (a single tab-delimited row), which we verified matches
`quant.sf` row order exactly (231,288/231,288; first-row spot checks across
four samples). We reconstructed the inferential-replicate matrix as
`matrix(readBin(gz, double, n = 231288*20), nrow = 231288)`; column *k* is
inferential replicate *k*. Validation: the column means correlate *r* = 1
with the `quant.sf` point estimates, and zero-count transcripts have
zero-valued replicate columns.

---

## P2.3 Hand-constructed SummarizedExperiment and gene-level aggregation

Because `tximeta` 1.30.1 cannot parse Salmon 2.x `meta_info.json` (its
`reshapeMetaInfo()` fails with "subscript out of bounds"; no fix exists in
Bioc 3.24 NEWS), we constructed the SummarizedExperiment manually:

- **assays:** `counts` (NumReads), `length` (EffectiveLength), and
  `infRep1`…`infRep20` (the decoded Gibbs matrix), for 231,288 transcripts
  × 100 samples.
- **colData:** `Run`, `condition` (factor, levels `normal`/`tumor`), `Age`.
- **Gene annotation:** local TxDb built from `gencode.v36.annotation.gtf.gz`
  (232,117 transcripts / 60,660 genes); all 231,288 quantified transcripts
  mapped to 60,040 genes by version-stripped ID match (100% coverage).
- **Gene-level aggregation** (tximport convention): counts and each
  inferential replicate summed across a gene's transcripts; gene effective
  length = transcript-abundance-weighted mean of transcript effective
  lengths. Zero-weight genes (all transcripts zero-count in every sample;
  5,524) were assigned a placeholder length and are filtered by `labelKeep`
  anyway.

The transcript-level SE (2.78 GB) and gene-level SE (60,040 × 100) were
saved as RDS objects for reproducibility.

---

## P2.4 Head-to-head: swish (DTE) vs satuRn (DTU)

We ran both installed uncertainty-aware methods on the same quantification,
with the same group factor, as the empirical justification for our
repositioning.

**swish** (fishpond 2.18.0, built-in; the standalone `swish` package is no
longer in the Bioc 3.23 repository): `scaleInfReps` → `labelKeep` (111,959
of 231,288 transcripts retained) → `swish(x = "condition")`. Results:
**69,852 transcripts significant at q < 0.05 (62.4% of tested)**, 76,109 at
q < 0.10. Gene-level swish (37,370 genes kept): **24,410 genes at q < 0.05**.

**satuRn** 1.20.0: transcripts from single-isoform genes removed (168,141
retained), `fitDTU` (quasi-binomial GLM, ~238 s) → `testDTU` with contrast
tumor − normal. Results show a stark internal contrast:
- **regular BH FDR < 0.05: 81,625 transcripts (48.5%)**;
- **empirical locfdr FDR < 0.05: 630 transcripts (0.37%), 395 genes.**

The ~130-fold compression between the two FDR regimes is the central
empirical observation of this comparison: `satuRn`'s quasi-binomial variance
model is severely over-dispersed on this dataset, and only the post-hoc
empirical-null correction rescues calibration. This is direct evidence that
variance *mis*-specification in DTU is large in real data — and that methods
which model it *a priori* (our target) have something to offer.

**Overlap and effect sizes.** 94,583 transcripts were tested by both
methods. Intersection: swish ∩ satuRn-empirical = 530; swish ∩
satuRn-regular = 38,422; satuRn-empirical-only = 100. The effect estimates
of the two methods are near-uncorrelated overall (Pearson *r* = −0.005
between swish log2FC and satuRn usage estimate) — expected, because they
measure different quantities (absolute expression change vs within-gene
usage change) — but **96.0% sign-concordant** among the 530
double-significant transcripts (74.3% across all jointly-tested),
confirming the two methods agree on direction where both detect signal.

**InfRV stratification.** We computed per-transcript inferential relative
variance (InfRV; `computeInfRV`) and split tested transcripts into quartiles
(median InfRV 0.10 / 0.36 / 1.25 / 5.30). `swish` detection rate is flat
across quartiles (63.4% / 60.4% / 62.5% / 63.3%), i.e. its permutation null
already absorbs RTA uncertainty uniformly. We report this as a *negative*
result for stratification-based claims: InfRV quartile is not a discriminating
axis between these two methods. The discriminating evidence is the FDR
regime compression above.

**Honest positioning.** This head-to-head does not show that TranscriptRatio
outperforms either method — neither method has been replaced yet. It shows
that (i) uncertainty-aware inference is materially different from
uncertainty-removing inference on real data (the 130× FDR compression), and
(ii) the two existing uncertainty-aware frameworks each handle uncertainty
in a way that leaves the moderated-*t* + empirical-Bayes space unexploited.
A `diffSplice` baseline (uncertainty-removing route) and simulation-based
power/FDR comparison are planned next steps (P2.6).

---

## P2.5 Repositioned method: uncertainty-aware moderated-t DTU (design and executed evaluation)

**Status update (P2.5 executed; see P2.5b for results).** The originally
proposed design has three components:

1. **Proportion geometry (from Part I).** Within-gene CLR of transcript
   proportions, so the test targets composition, not abundance.
2. **Inferential-variance-aware shrinkage.** The limma moderated-*t*
   variance prior is augmented with a per-transcript quantification-variance
   term estimated from the 20 Gibbs replicates (e.g. InfRV or the
   replicate-level variance of scaled counts). Transcripts with high RTA
   uncertainty receive stronger shrinkage toward the gene-level prior,
   preventing ambiguous low-count transcripts from driving false positives;
   low-uncertainty transcripts keep their individual variance.
3. **Empirical-Bayes borrowing across transcripts** within a gene, as in
   Part I, now stabilising both biological and quantification variance.

**Planned contrasts (the comparison that matters).** The head-to-head that
tests the core claim is *not* RSEM vs Salmon — the two quantifiers are
interchangeable uncertainty *front-ends* under the catchRSEM/catchSalmon
framing (Baldoni et al. 2025; edgeR v4), not two methods to be compared.
The contrasts are:

1. **Divided counts (Baldoni route).** Estimate per-transcript RTA
   overdispersion from inferential replicates, divide it out, then run the
   standard limma/edgeR DTU pipeline. This is the current recommended
   practice.
2. **Uncertainty-informed weighting/shrinkage (ours).** Do *not* divide the
   overdispersion out; instead use the per-transcript inferential variance
   (Salmon Gibbs replicates; RSEM posterior SD as an alternative input)
   as a weight/shrinkage target inside the moderated-*t*, so high-RTA
   transcripts are automatically down-weighted.

The strength of the claim "RTA overdispersion must be modelled, not merely
removed" rests on route 2 beating route 1 on the Salmon primary data
(higher power, better FDR control, or detection of signal divided counts
miss) — not on cross-quantifier agreement.

**Role of RSEM.** Robustness check only: re-quantify a small gene subset
(e.g. KAZN plus pan-cancer candidates) with RSEM `--calc-ci` and verify the
weighted scheme gives direction-consistent results when the uncertainty
input is `posterior_standard_deviation_of_count` instead of Gibbs
replicates. No full 100-sample parallel DTU analysis is planned or needed.

The claim we intended to test in simulation and on SRP229747: this design
recovers `swish`-level detection with moderated-*t` small-sample stability,
without `satuRn`-style post-hoc correction, and with calibrated FDR under
both strict-null and ratio-shift simulations. **This claim was tested and
not supported; see P2.5b.**

---

## P2.5b Mechanism groundwork: where RTA uncertainty can and cannot enter

We tested three limma injection routes (divided counts, observation
weights, prior-variance covariate) and four satuRn φ-injection arms on
SRP229747, with simulation ground truth for the satuRn arms. The result
in one sentence: the three limma routes are indistinguishable, and
satuRn's φ-injection removes gene-mates carrying real composition changes
rather than false positives (all per-arm numbers and InfRV-quartile
detection rates: Supplementary Table S1).

Neither failure is a bug to be fixed; together they localise the problem.
If uncertainty cannot be injected into the test statistic without harm,
the remaining lever is the null distribution itself: a framework whose
null p-values are mis-calibrated can be repaired after the fact, without
touching the test statistic. P2.7 pursues exactly this.

---

## P2.6 Status and next steps (honest inventory)

**Completed and verified:**
- Salmon 2.14 re-quantification of all 100 samples (v36, Gibbs 20).
- Binary inferential-replicate decoding and SE construction (transcript and
  gene level), 100% transcript-ID mapping.
- swish DTE (transcript + gene level) and satuRn DTU runs; head-to-head
  tables (Tables 9–11 below).
- P2.5 executed evaluation: limma three-arm equivalence (divided counts /
  observation weights / prior covariate), satuRn four-arm φ-injection,
  clean single-shift simulation, and simulation ground truth for the
- P2.5b mechanism groundwork: limma three-arm equivalence (divided counts /
  observation weights / prior covariate), satuRn four-arm φ-injection,
  clean single-shift simulation, and simulation ground truth for the
  injection arms (P2.5b; Supplementary Table S1).
- P2.6 cross-framework unified table (limma 3-arm + satuRn 4-arm + swish DTE
  on 128,956 commonly tested transcripts; Supplementary Table S1b).
- P2.7 empirical-null calibration layer: tumor split-half nulls for all
  four diagnostic frameworks (limma, satuRn, swish, diffSplice),
  null-uniformity diagnostics, calibrated significance and
  null-uniformity restoration (Table 13b; robustness across split seeds;
  age-stratified sensitivity; swish in DTU proportion mode; external
  Tasic-dataset check; R implementation `diagnose_and_repair()`).

**Not yet done (do not cite as results):**
- RSEM subset robustness check (KAZN + candidate genes; user-run, not a
  full parallel analysis).
- Figure production for Part II (Fig 9 drafted in legend form only).

---

## P2.7 DTU FDR anti-calibration: diagnosis and a method-agnostic empirical-null repair

The P2.5b mechanism analysis localises the problem: RTA uncertainty cannot
be injected into a DTU test statistic without either being absorbed
(limma) or destroying real signal (satuRn φ-injection). The satuRn
observation (130-fold FDR-regime compression) points at the remaining
lever: **calibrate the null distribution rather than inject uncertainty
into the test statistic.** This section is the narrative centre of Part II.

**Split-half empirical nulls.** The 51 tumours contain no true group
contrast, so random within-tumour splits are empirical null samples. For
each of five random 26/25 splits of the tumour samples, the full three-arm
limma pipeline, the satuRn DTU fit, and the swish run were re-executed on
two pseudo-groups of tumour samples; all resulting p-values (limma
764,460; satuRn 836,383; swish 547,660) form an empirical null per
framework.

**Null-uniformity diagnostic.** Under a correctly specified model, null
p-values are uniform and `frac(p < 0.05)` should be ≈ 0.05. Observed:

| Framework | frac(null p < 0.05) | Verdict |
|---|---|---|
| limma (divided counts) | 0.0461 | calibrated |
| swish (non-parametric) | 0.0536 | calibrated |
| diffSplice (moderated-*t*, divided counts) | 0.0424 | calibrated |
| satuRn (quasi-binomial) | **0.0767** | **inflated 54%** |

**This is the mechanism behind the 130-fold compression.** Regular BH-FDR
assumes null p-values are uniform. satuRn's quasi-binomial variance is
misspecified on this dataset, so its null p-distribution is inflated
(7.7% vs the nominal 5%); BH therefore fails badly, and satuRn's own
locfdr correction is a post-hoc patch for exactly this miscalibration.

**Methodological positioning: a design-driven null, not another data-driven
null estimator.** The calibration layer's contribution is not the invention
of empirical-null FDR estimation — `fdrtool`/`locfdr` have done this for
statistical quantities for two decades. The difference is the *source* of
the null. `fdrtool`-style estimators infer the null from the observed
statistic distribution under the assumption that most features are null;
they need a method-specific test statistic (z/t) and an estimate of the
null proportion, and their null is only as clean as that assumption. The
split-half null instead exploits an *experimental-design* fact: within a
group that carries no true contrast, random partitions define genuine null
samples. No "most features are null" assumption is needed, no null
proportion is estimated, and the null is reproducible by re-running the
same pipeline on the same splits. This is why the layer is
method-agnostic — any framework that can be wrapped as
"give me p-values for pseudo-group A vs B" can be calibrated — and why the
verdict is interpretable: an inflated split-half null means the framework
mis-specifies its variance model on this dataset, full stop. It also makes
the diagnostic *pre-emptive*: `frac(null p < 0.05)` can be computed before
any biological claim is made, catching a framework that would otherwise
fail silently (as satuRn's regular BH-FDR does here) rather than auditing
it after the fact.

**Calibration.** Observed p-values are re-mapped through the framework's
null empirical CDF, `p_cal = F_null(p_obs)`, then BH-adjusted. Calibrated
significance at 5%: limma 78,972/152,892; satuRn 72,186/168,141; swish
69,231/111,959. (Calibration leaves limma essentially unchanged — 77,517 →
78,972 — consistent with limma already being well calibrated; its value
here is diagnostic and cross-framework comparability.)

**Cross-framework overlap (secondary observation).** On the 92,557
transcripts tested by all three calibrated analyses: limma–swish Jaccard
**0.759**, limma–satuRn 0.528, satuRn–swish 0.501; triple intersection
32,027 transcripts. We do **not** claim this as cross-framework
convergence: the 0.759 pair compares a DTU test (limma) with a DTE test
(swish on absolute expression), so it is cross-question agreement. The
DTU-vs-DTU check below shows the like-for-like figure is far lower.

**DTU-vs-DTU test (swish in proportion mode).** To make the
comparison like-for-like, we converted swish to
genuine DTU mode: `scaleInfReps` → `isoformProportions` (within-gene
isoform proportions; 126,832 transcripts across 21,454 multi-isoform
genes) → `swish`. This mode is more conservative (observed p < 0.05:
41,938 vs 69,852 in DTE mode), consistent with testing composition rather
than abundance. Its split-half null was near-uniform (frac < 0.05 =
0.0424, n = 394,820), and calibrated significance is 37,680/126,832.
On the 91,451 transcripts common to all four calibrated analyses, the
DTU-vs-DTU Jaccard is **0.431** (limma–swishDTU) and 0.550
(satuRn–swishDTU), versus 0.759 for the DTU-vs-DTE pair. The disagreement
is largely a power asymmetry rather than directional conflict: 74.4% of
swish-DTU's significant set lies within limma's, but swish-DTU detects
roughly two-thirds as many transcripts. **The claim of this paper is
therefore restricted to null-uniformity restoration and FDR repair:**
calibration makes each framework's null p-values behave as the model
assumes, and repairs a mis-calibrated framework (satuRn); it does not
make frameworks that test different quantities agree with each other.
We report the Jaccard matrix (Table 13b) as a descriptive diagnostic of
framework overlap, not as a convergence claim.

**Why swish-DTU at all, given lower power?** We position swish-DTU here as
a *diagnostic reference*, not a recommended method: its value is not power
but *where its null comes from*. The power asymmetry above is
real and we do not argue around it. swish's permutation null absorbs
RTA uncertainty natively, which is why its detection rate is flat across
InfRV quartiles (67.0% in Q1 vs 62.5% in Q4; Supplementary Table S1b),
whereas limma's well-calibrated null here is partly a property of the
pipeline — divided counts happen to be compatible with the diffSplice
contrast structure, and empirical-Bayes shrinkage suppresses whatever
residual per-transcript variance signal survives. On a dataset where high-
RTA transcripts dominate, or where the divided-counts step is unavailable
(no length-corrected replicates), that structural difference could matter
even at lower raw power. We flag this as a hypothesis for future work,
not a result: we did not test swish-DTU on RTA-enriched data, and we do
not recommend swish-DTU over limma on the present evidence.

**Robustness.** The split-half null and the limma–swish Jaccard were
recomputed with three additional random seeds (101/202/303, five fresh
26/25 splits each). Jaccard: 0.758 / 0.760 / 0.762 (original seed
20261223: 0.759). Null uniformity remained near-nominal for limma
(0.039–0.048) and swish (0.041–0.059) across seeds. Neither the null
shapes nor the overlap figure is an artefact of a single split.

**Sensitivity to within-tumour heterogeneity (age-stratified splits).**
The split-half null assumes the tumour samples are exchangeable, i.e. no
strong within-tumour heterogeneity drives the pseudo-contrasts. SRP229747
carries no tumour-purity or batch column, so the only available
stratifier is age (tumour range 26–76, median 61; ≤60: n=27, >60: n=24).
We rebuilt the limma and swish nulls from age-stratified splits (random
halves within each age stratum, so every pseudo-contrast is age-balanced)
and re-ran the calibration. Null uniformity stayed near nominal (limma
frac<0.05 = 0.036 / 0.044; swish 0.037 / 0.052 for seeds 20261223 / 101),
and the limma–swish Jaccard was essentially unchanged: 0.764 / 0.760
(vs 0.759 / 0.758 unstratified). The calibration layer is therefore
robust to the only within-tumour covariate this dataset records; a
purity- or batch-stratified null would require covariates SRP229747 does
not provide.

**External check: is the null inflation general? (negative result).** We
asked whether satuRn's inflated null is a property of the framework or of
SRP229747. On an independent dataset — satuRn's own bundled Tasic example
(mouse L5_IT cells; 3 cell types × 20 cells; 1,286 transcripts) — we ran
the same split-half null through satuRn's `fitDTU`/`testDTU` pipeline
(5 splits per group, per group). The inflation **did not reproduce**:
per-group `frac(null p < 0.05)` was 0.053 / 0.043 / 0.066 and the pooled
null (n = 19,290) gave **0.0539**, against 0.0767 on SRP229747. Two
caveats bound this result: the Tasic data are single-cell with a much
smaller transcript set and no read-to-transcript-ambiguity structure of
the same kind, and one group does sit above nominal (0.066). We therefore
report the inflation as **dataset- and design-dependent, not a universal
property of satuRn**, and the null-uniformity diagnostic as a per-dataset
check rather than a framework-level verdict. This is the strongest argument
for shipping the diagnostic itself: a framework that mis-calibrates on one
dataset may be well calibrated on the next, and only the diagnostic tells
you which.

**Fourth framework: the divided-counts diffSplice route.** The calibration
layer's method-agnostic claim deserves a direct test on a framework built
deliberately to *remove* RTA uncertainty before testing. We therefore ran
the split-half diagnostic through the divided-counts diffSplice pipeline —
counts divided by per-transcript catchSalmon overdispersion, log2-CPM
transform, moderated-*t* fit with gene-level empirical-Bayes shrinkage via
`limma::diffSplice`, per-transcript p from the group-contrast column
(137,707 transcripts across 19,283 multi-isoform genes; 5 splits;
pooled null n = 688,535). The null was near-uniform:
`frac(null p < 0.05)` = **0.0424**, median null p = 0.596, and stable
across splits (per-split 0.034–0.068). The divided-counts route is
therefore well calibrated on this dataset *as well* — consistent with the
Part I finding that divided counts are the natural entry point for the
moderated-*t* framework, and further evidence that the inflation we
observe is a property of the quasi-binomial variance model on this
dataset, not of RTA uncertainty handling per se. (Route note: edgeR's
QL route `diffSpliceDGE` could not be used — `glmQLFit`'s C++ kernel
rejects divided counts with `Negative counts not allowed` even after
rounding to non-negative integers; the moderated-*t* route above is the
same pipeline as the P2.7 limma arm, which keeps the comparison
self-consistent.)

**Shipping the diagnostic.** The layer is implemented in this package as
`null_uniformity()` (diagnostic), `split_half_null()` (null construction),
`calibrate_null()` (repair), and `diagnose_and_repair()` (one-call wrapper
returning the verdict, calibrated FDRs, and significant count), with
testthat coverage for uniform-null detection, inflated-null detection,
partition correctness, and repair efficacy.

**Interpretation and limits.** The calibration layer converts the
"injection is useless" negative result into an actionable positive one:
*DTU FDR can be repaired after the fact, without touching the test
statistic, by calibrating against a split-half empirical null.*

**A limitation we state up front, not in a footnote.** The split-half null
assumes the tumour samples are exchangeable — that no strong
within-tumour heterogeneity drives the pseudo-contrasts. Age-stratified
splits leave the overlap figure unchanged (above), but age is the only
within-tumour covariate SRP229747 records: tumour purity, sequencing batch
and molecular subtype are absent from its metadata, so they cannot be
stratified on and cannot be ruled out as sources of residual non-
exchangeability. If such heterogeneity existed, the split-half null would
be systematically mis-specified — and, because the diagnostic measures the
null itself, this would show up as an inflated `frac(null p < 0.05)` rather
than pass silently. We therefore treat the exchangeability assumption as a
dataset-level property to be verified per dataset (as the Tasic check
below does), not as a universal guarantee. A purity- or batch-stratified
null requires covariates this dataset does not provide; datasets that do
record them are the natural next validation target.

Remaining limits: (i) the repair
is per-framework: it restores each framework's own null to nominal
behaviour, and does not reconcile frameworks that test different
quantities (DTU-vs-DTU Jaccard 0.431 vs DTU-vs-DTE 0.759); (ii)
calibration cannot rescue a framework whose test statistic itself is
broken — satuRn's residual deviation after calibration (0.53) is
consistent with this; (iii) the null inflation is not a framework-level
property — it does not reproduce on an independent dataset (above), so the
diagnostic must be run per dataset, not assumed.

**Decision guide (positive takeaway).** The diagnosis and the repair yield
three operational recommendations for DTU practice on inferential-replicate
data:

1. *Do not trust a framework's regular BH-FDR without checking null
   uniformity.* On this dataset satuRn's quasi-binomial null is inflated
   (7.7% vs nominal 5%), which compresses its empirical-FDR regime by
   ~130-fold. The split-half `frac(null p < 0.05)` diagnostic is cheap and
   catches this class of miscalibration before any biological claim is made.
   Run it **per dataset**: the same diagnostic returns 0.0539 on an
   independent dataset, so inflation cannot be assumed from the framework's
   identity.
2. *Do not inject RTA uncertainty into the test statistic.* Observation
   weights and prior-covariate routes are absorbed by empirical-Bayes
   shrinkage (limma), and `varPosterior` scaling mechanically removes
   gene-mates carrying real composition changes (satuRn; simulation with
   known truth). Neither route improves FDR.
3. *Calibrate raw p-values against a split-half empirical null.* This is
   method-agnostic and per-framework: it leaves well-calibrated frameworks
   (limma) essentially unchanged and repairs mis-calibrated ones (satuRn),
   with results stable across split seeds and age stratification. Use the
   cross-framework Jaccard as a diagnostic of how much frameworks overlap
   — not as evidence that they agree.

---

## Tables (Part II)

**Table 9. Head-to-head summary on SRP229747 (51 tumor vs 49 normal;
Salmon 2.14 Gibbs 20; GENCODE v36).**

| Method | Level | Tested | Significant (5% FDR) | Sig % |
|---|---|---|---|---|
| swish (uncertainty-aware, permutation) | transcript | 111,959 | 69,852 | 62.4 |
| swish | gene | 37,370 | 24,410 | 65.3 |
| satuRn (empirical locfdr FDR) | transcript | 168,141 | 630 | 0.37 |
| satuRn (regular BH FDR) | transcript | 168,141 | 81,625 | 48.5 |

**Table 10. Overlap structure (94,583 transcripts tested by both methods).**

| Set | n |
|---|---|
| swish q<0.05 ∩ satuRn empirical FDR<0.05 | 530 |
| swish q<0.05 ∩ satuRn regular FDR<0.05 | 38,422 |
| satuRn empirical-only | 100 |
| swish-only (vs empirical) | 69,322 |
| Sign concordance, double-significant | 96.0% |
| Sign concordance, all jointly tested | 74.3% |
| Pearson r (swish log2FC vs satuRn estimate, double-sig) | −0.02 |

**Table 11. InfRV quartile stratification (tested transcripts with InfRV
and swish results; 111,959 total).**

| InfRV quartile | n | median InfRV | swish sig % | satuRn emp FDR sig % | satuRn reg FDR sig % |
|---|---|---|---|---|---|
| Q1 | 27,990 | 0.103 | 63.4 | 0.39 | 57.0 |
| Q2 | 27,990 | 0.356 | 60.4 | 0.70 | 54.5 |
| Q3 | 27,989 | 1.249 | 62.5 | 0.71 | 55.8 |
| Q4 | 27,990 | 5.295 | 63.3 | 0.68 | 55.1 |

**Table S1. Executed injection evaluation (P2.5b; Supplementary Table).
Part (a): real-data arms. Part (b): cross-framework InfRV-quartile
detection on 128,956 commonly tested transcripts.**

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

**Table 13b. Empirical-null calibration (P2.7). Null sizes: limma 764,460;
satuRn 836,383; swish 547,660 (DTU mode 394,820); diffSplice (divided
 counts, moderated-*t*) 688,535. Robustness across split
seeds 101/202/303 plus the original seed 20261223. The Jaccard block is a
descriptive overlap diagnostic, not a convergence claim: rows mixing DTU
and DTE tests are cross-question comparisons.**

| Quantity | limma | satuRn | swish | diffSplice |
|---|---|---|---|---|
| frac(null p < 0.05) | 0.0461 | **0.0767** | 0.0536 | 0.0424 |
| Calibrated sig @5% | 78,972 / 152,892 | 72,186 / 168,141 | 69,231 / 111,959 | n/a (null diagnostic only) |

External check (satuRn bundled Tasic example, mouse L5_IT, 1,286 tx,
3 groups × 20 cells, 5 splits per group): per-group frac(null p < 0.05) =
0.053 / 0.043 / 0.066; pooled n = 19,290, frac = **0.0539**. The satuRn
null inflation does not reproduce off-dataset.

| Pair | Jaccard (seed 20261223) | 101 | 202 | 303 |
|---|---|---|---|---|
| limma–swish (DTE; cross-question) | 0.759 | 0.758 | 0.760 | 0.762 |
| limma–swish, age-stratified | 0.764 | 0.760 | — | — |
| limma–swishDTU (like-for-like DTU) | 0.431 | — | — | — |
| satuRn–swishDTU (like-for-like DTU) | 0.550 | — | — | — |
| limma–satuRn | 0.528 | — | — | — |
| satuRn–swish | 0.501 | — | — | — |
| Triple intersection | 32,027 tx | — | — | — |

---

## Figure legends (Part II, draft)

**Fig 7. The uncertainty gap in DTU methodology.** Schematic of the three
existing strategies (removal / permutation / post-hoc correction) and the
proposed uncertainty-informed moderated-*t* position.

**Fig 8. Head-to-head on SRP229747.** (a) Detection summary (Table 9).
(b) FDR-regime compression for satuRn (regular vs empirical). (c) Overlap
structure (Table 10). (d) InfRV quartile stratification (Table 11) — flat
swish detection rate, reported as negative result.

**Fig 9. Anti-calibration diagnosis and empirical-null repair.**
(a) InfRV-quartile detection rates for all injection arms
(Supplementary Table S1b): limma arms flat and overlapping; satuRn I1
collapsing in Q4; swish flat-high — the mechanism groundwork for why
injection cannot work.
(b) Null-uniformity diagnostic: null p-value histograms per framework
(`p27_null_histograms.png`), against the nominal uniform reference —
satuRn inflated.
(c) Null-uniformity bar chart: fraction of split-half null p-values below
0.05 per framework, against the nominal 0.05 line — satuRn inflated.
(d) Framework-overlap heat map of calibrated significant sets (Jaccard
matrix, Table 13b), including the DTU-vs-DTU row (swish in proportion
mode); descriptive diagnostic, not a convergence claim.

---

## Author's notes (Part II, remove before submission)

1. **tximeta route is dead.** tximeta 1.30.1 ↔ Salmon 2.x `meta_info.json`
   incompatibility confirmed (reshapeMetaInfo subscript-out-of-bounds);
   Bioc 3.24 NEWS contains no fix. Do not retry upgrading tximeta; the
   hand-constructed SE (P2.3) is the route.
2. **Standalone swish/catchSalmon packages do not exist** in Bioc 3.23
   (`available.packages` FALSE; 3.22 requires R 4.5). Use fishpond 2.18.0's
   built-in `swish`/`scaleInfReps`/`labelKeep`/`computeInfReps`.
3. **bootstraps.gz is binary**, not TSV: float64 column-major,
   231,288 × 20. Decoding recipe in P2.2. Do not waste time re-diagnosing.
4. **Group column:** use `source_name` from SraRunTable.txt (51 LUAD / 49
   normal); `disease_state` NA corresponds to the 51 tumours. Verified by
   cross-tabulation; no conflict.
5. **satuRn results are a data.frame** (`mcols(se)$fitDTUResult_*`), not an
   S4 list; extracting slots failed twice before this was confirmed.
6. **swish TSV row names:** `fwrite` drops row names; recover transcript
   IDs by re-applying `labelKeep(scaleInfReps(se))` mask to the SE.
7. **InfRV stratification is a negative result** (flat swish detection
   across quartiles). Do not spin it as a positive; the positive evidence
   for the repositioning is the satuRn FDR-regime compression (Table 9).
8. **Part II claims are limited to what ran.** The uncertainty-aware
   moderated-*t` method is a *design*, not yet implemented or benchmarked.
   Do not write any power/FDR numbers for it until P2.5 is actually run.
9. **RSEM is a robustness front-end, not a comparison arm.** Do not design
   or report any "RSEM vs Salmon" contrast; RSEM and Salmon are
   interchangeable uncertainty inputs (catchRSEM/catchSalmon framing). The
   contrast is divided counts vs uncertainty-informed weighting.
10. **RSEM `pme_TPM`/`pme_FPKM` columns are corrupt in the current run**
    (only 258/232,117 non-zero; r = 0.004 vs posterior mean counts; max
    pme_TPM = 356,729 on a 1e6 TPM scale). Use `expected_count`,
    `posterior_mean_count`, `posterior_standard_deviation_of_count` only.
    RSEM's Gibbs count vectors (`.countvectors`) are deleted with the temp
    dir unless `--keep-intermediate-files` is set — not needed for the
    subset robustness check, which uses posterior SD.
11. **RSEM parameter names (verified against source v1.3.3):** no
    `--num-bootstrap` (that is Salmon); uncertainty comes from the Gibbs
    sampler (`--gibbs-number-of-samples`, default 1000 — set 20) and
    `--calc-ci`; BAM input is positional `--bam <file>`; add
    `--no-bam-output` to avoid the ~86 GB/sample transcript.bam.
12. **P2.5b is an executed negative result; do not revive the injection
    narrative.** The limma three-arm equivalence and the satuRn simulation
    ground truth (φ-injection removes gene-mates with real composition
    changes, not false positives) are final for this dataset. Any future
    work must start from the P2.7 calibration layer, not from injection.
13. **`rgamma` third positional argument is rate, not scale.** Early
    simulation iterations passed `scale` positionally, inflating injected
    variance by od² and collapsing all arms to identical results
    (cor(t) > 0.99999). The recovery check `cor(od_hat, od_true) ≈ 0.997`
    is the diagnostic that the simulation is mechanically sound.
14. **swish is DTE by default; DTU mode requires explicit conversion.**
    It tests transcript-level expression change, not usage/ratio change.
    In P2.6/P2.7 it serves as the non-parametric reference framework; do
    not describe its overlap with limma DTU as cross-framework convergence.
    P3 later added the DTU mode (recipe below); the DTU-vs-DTU Jaccard
    (0.431) must be reported alongside the DTE-mode 0.759, and the paper's
    claim is null-uniformity restoration, not convergence.
15. **P2.7 calibration direction.** `p_cal = F_null(p_obs)` (null empirical
    CDF); the first implementation used `1 − F_null(p_obs)`, which inverted
    significance (smallest p-values mapped to ≈ 1). The uniformity
    diagnostic `frac(null p < 0.05)` catches this class of error.
16. **P2.7 is the narrative centre of Part II.** P2.5b is mechanism
    groundwork only (its per-arm detail lives in Supplementary Table S1).
    Do not restore the injection evaluation to Results prominence; the
    paper's positive claim is the anti-calibration diagnosis and the
    method-agnostic empirical-null repair.
18. **The calibration claim is deliberately narrow.** The positive claim is
    *null-uniformity restoration and per-framework FDR repair*, not
    cross-framework convergence. Do not re-expand it to "frameworks
    converge after calibration": the like-for-like DTU-vs-DTU Jaccard is
    0.431, the 0.759 figure is a DTU-vs-DTE cross-question comparison, and
    the Jaccard matrix is reported as a descriptive overlap diagnostic
    only. If a future analysis shows genuine DTU-vs-DTU convergence, the
    claim may be widened then — on that evidence, not before.
19. **The satuRn null inflation does not generalise.** On satuRn's bundled
    Tasic example (mouse L5_IT, 1,286 tx, 3 groups × 20 cells) the same
    split-half diagnostic returns pooled frac(null p < 0.05) = 0.0539
    (per group 0.053 / 0.043 / 0.066), against 0.0767 on SRP229747.
    Do not write that satuRn is systematically mis-calibrated; the finding
    is dataset- and design-dependent. API note: the fitting function is
    `satuRn::fitDTU(object, formula = ~ 0 + group)`, **not**
    `fitDTUModels` (that is the rowData slot name, not an export);
    `testDTU(object, contrasts, diagplot1 = FALSE, diagplot2 = FALSE)`.
    Outputs: `p27_ext_satur_tasic.tsv` / `.rds`.
20. **The calibration layer ships in this package.** `R/calibrate_null.R`
    exports `null_uniformity()`, `split_half_null()`, `calibrate_null()`,
    and `diagnose_and_repair()`; tests in
    `tests/testthat/test-calibrate_null.R` (28 assertions, all passing).
    Do not re-implement the layer ad hoc in analysis scripts.
21. **diffSplice is the fourth diagnostic framework — via limma, not edgeR QL.**
    `edgeR::diffSpliceDGE` is unusable on this data: `glmQLFit`'s C++ kernel
    (`.cxx_compute_ave_qd`) throws `Error: Negative counts not allowed` on
    divided counts even after `round()` to non-negative integers (reproduced
    on a 2,000-tx x 10-sample subset; root cause not identified — likely an
    input-type requirement of the kernel). The working route is the same
    moderated-t pipeline as the P2.7 limma arm: divided counts → `lmFit` →
    `eBayes` → `limma::diffSplice(fit, geneid=)` → per-transcript p in
    `$p.value`, which is a **tx-by-coefficient matrix**; the split-half null
    must use the contrast column (`gB`) only — averaging over all columns
    includes the intercept (tests expression != 0) and fabricates massive
    inflation (frac<0.05 ≈ 0.45 vs ≈ 0.04 on the contrast column). Divided
    counts come from `p25_dirB_real.rds` (covers only the 152,892 filtered
    tx — align before use). tx→gene mapping: local TxDb
    `D:/maxim/work/REF/txdb_gencode_v36_db` via `GenomicFeatures::loadDb`;
    `transcriptsBy(db,"gene")[[i]]` carries **no names** — use
    `mcols(tg[[i]])$tx_name` (100% overlap with SE rownames). The
    `TxDb.Hsapiens.UCSC.hg38.knownGene` package is not installed.
    Output: `p27_ext_diffsplice.tsv` / `.rds`.
17. **swish DTU-mode recipe (P3).** `scaleInfReps(se) →
    isoformProportions(se, geneCol="gene_id") → swish(x="grp")` on the
    proportions SE. gene_id came from `se_satur_fitted.rds` rowData
    (covers 168,141/231,288 tx); `TxDb.Hsapiens.UCSC.hg38.knownGene` is
    not installed locally. After the multi-isoform restriction and the
    expression filter: 128,956 tx / 21,454 genes; proportions SE
    126,832 × 100 (2,124 tx lost in `isoformProportions`, cause not
    investigated). Outputs: `p27_swish_dtu.rds`,
    `p27_swish_dtu_jaccard.tsv`. Key numbers: null frac<0.05 = 0.0424
    (n = 394,820); calibrated sig 37,680/126,832; Jaccard vs calibrated
    limma 0.431, vs satuRn 0.550, on 91,451 common tx; 74.4% of swish-DTU
    significant transcripts lie within limma's significant set (power
    asymmetry, not directional conflict).

# PART I APPENDIX — v0.3 tables, figure legends, and author's notes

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
(corrected contrast column; FDR at α = 0.05). The two methods are statistically
comparable; see §2.3 for the column-selection correction.**

| Scenario | Method | fdr_null | power_active |
|---|---|---|---|
| Strict null | TranscriptRatio | 0.056 | — |
| Strict null | diffSplice | 0.053 | — |
| Ratio shift | TranscriptRatio | 0.048 | 1.000 |
| Ratio shift | diffSplice | 0.051 | 0.975 |

**Table 5b. Real-data head-to-head on Xena TCGA/GTEx expected counts
(corrected contrast column; RSEM EM fractional counts; TCGA tumour −01 vs
normal −11; 9,908 samples, 10 genes, 148 transcripts; frac = fraction of
transcripts significant at FDR < 0.05; max|t| = maximum absolute moderated
*t* across the gene's transcripts). Descriptive only — no ground-truth usage
labels exist, so this is not a power/FDR comparison (§2.3).**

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
(availability caveat, §2.3).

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

**Fig 5. Head-to-head with diffSplice (to be produced; corrected contrast
column).** (a) Simulated: null FDR and active power for TranscriptRatio vs
`diffSplice` — the two are comparable (no advantage claim; see §2.3). (b) Real
data: per-gene fraction significant and max |t| for TranscriptRatio vs
`diffSplice` on Xena expected counts (TCGA tumour vs normal), descriptive only.

**Fig 6. Survival robustness (to be produced).** (a) Pre-specified feature
rules (var_top2 vs pc1) by cohort. (b) Leave-one-cohort-out validation — all
negative. (c) Pseudocount sensitivity.

---

## Author's notes (remove before submission)

1. **CRITICAL CORRECTION (v0.3, 2026-12-16): diffSplice column-selection
   bug.** `limma::diffSplice` returns a 2-column matrix `[(Intercept),
   <group-contrast>]`. All v0.2 benchmarks extracted `[,1]` (the intercept /
   average-usage test) instead of `[,2]` (the DTU group contrast), which
   produced a spurious "diffSplice over-rejects under the null" signature
   (null FDR ≈ 0.95, |t| up to 145) in both simulation and real data. With
   `[,2]` the null is well calibrated (FDR ≈ 0.05, |t| ≈ 3.6) and the two
   methods are statistically comparable. Diagnosis:
   `benchmarks/diag_diffsplice_coef2.R`, `diag_diffsplice_null_cause.R`,
   `diag_diffsplice_robust.R`. v5 sim + real-data head-to-head re-run with the
   fix (`sim_benchmark_v5_diffsplice.R`, `real_counts_step2_head2head.R`).
   **The v0.2 "calibration advantage" narrative is RETRACTED.** Do not restore
   it. §2.3, Table 5a/5b, Abstract, and limitations updated accordingly.
2. **catchRSEM not applied.** The Baldoni et al. (2025) `diffSplice` workflow
   recommends `catchRSEM` on RSEM inputs to divide out quantification
   uncertainty; `catchRSEM` is not installable for R 4.6.1 here (no matching
   build). This caveat cuts against `diffSplice`'s calibration on our real
   inputs, not ours; stated in §2.3. If a reviewer demands it, note the
   availability blocker rather than faking it.
3. **Empirical negative control (v0.3, COMPLETE):** `benchmarks/negctl_random_extract.R`
   samples 30 random multi-transcript genes (seed 20261216; 212 transcripts)
   from the 15 GB TPM matrix. Two analyses: (a) tumour-vs-normal
   (`benchmarks/negctl_calibration_test.R` -> `negctl_calibration_results.tsv`):
   79% significant at *P* < 0.05, 78% at BH-FDR < 0.05, 26/30 genes with >=1
   FDR-significant transcript, but effects small (median |logFC| = 0.16) —
   random genes are NOT a valid null for tumour-vs-normal (real isoform
   switching is ubiquitous). (b) within-tumour split-half constructive null
   (`benchmarks/negctl_splithalf_test.R` -> `negctl_splithalf_results.tsv`):
   4,593 vs 4,593 random tumour halves give 4.25% at *P* < 0.05 and 0.94% at
   BH-FDR < 0.05 (median |logFC| = 0.014; 2/30 genes) — calibration confirmed
   at nominal level. Reported in §2.5. Note: the extraction script had to be
   fixed twice (version-stripping match bug; header read via `fread(skip=1)`
   returned the first data row as column names — replaced with `readLines`).
   The matrix is only ~198,620 rows x 10,535 samples, so a full scan takes
   ~10 min, not hours.
4. **Unverified external claims to check or drop:** (a) the 2025 limma/edgeR
   unified DTU pipeline claim (Bioconductor 3.21, April 2025) — not verified
   (web search unavailable); §1 currently describes diffSplice generically
   without a date/version claim; (b) the 2025 NSCLC *KAZN* 9-isoform paper
   (pro-apoptotic ENST00000361144.9 etc.) — could not verify existence; §2.7
   uses only locally traceable TCGA results and does not cite it; add only if
   the user can confirm the reference; (c) Baldoni et al. 2025 (NAR 53(22),
   gkaf1305) — now cited in §2.3 for the catchRSEM recommendation; verify the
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
8. Figs 5–6 do not yet exist; §2.3/2.8/2.9 numbers are all traceable to
   `benchmarks/bench_v5_*_raw.csv`, `benchmarks/prespec_feature_rules.tsv`,
   `benchmarks/loco_validation.tsv`, `benchmarks/pseudocount_sensitivity.csv`,
   `benchmarks/negative_control_results.tsv`,
   `benchmarks/real_head2head_results.tsv`,
   `benchmarks/real_head2head_summary.tsv`,
   `benchmarks/diag_diffsplice_coef2.R`, and
   `phase3/phase3_cohort_results.tsv`.

---

*Manuscript draft v0.3 — generated 2026-12-16. Supersedes v0.2
(`manuscript_v0.2.md`, preserved) and v0.1 (`manuscript.md`, preserved). All
numbers traceable to `phase3/*.tsv`, `benchmarks/*.csv|tsv`, and
`benchmarks/PHASE2_BENCHMARK_REPORT.md`.*
