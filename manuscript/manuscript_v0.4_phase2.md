# PART II — Uncertainty-aware differential transcript usage: repositioning TranscriptRatio

*Location note: Part II is placed here, after Part I's Discussion, so that
Part I reads as a self-contained historical record. Part II contains the
repositioned Abstract, the new SRP229747 empirical work (P2.1–P2.6),
Part II Tables 9–11 and Figure legends 7–8, and Part II author's notes.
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
absorbs RTA uncertainty. These results motivate our core claim: existing
uncertainty-aware methods either remove uncertainty before testing or patch
it post-hoc; an uncertainty-*informed* moderated *t* for DTU — borrowing
information across transcripts while modelling quantification variance —
remains an open methodological space that TranscriptRatio is positioned to
fill.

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

## P2.5 Repositioned method: uncertainty-aware moderated-t DTU (design)

The proposed method (implementation in progress; not yet benchmarked) has
three components:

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

The claim we intend to test in simulation and on SRP229747: this design
recovers `swish`-level detection with moderated-*t` small-sample stability,
without `satuRn`-style post-hoc correction, and with calibrated FDR under
both strict-null and ratio-shift simulations (the Part I simulator extends
naturally by injecting replicate-level noise).

---

## P2.6 Status and next steps (honest inventory)

**Completed and verified:**
- Salmon 2.14 re-quantification of all 100 samples (v36, Gibbs 20).
- Binary inferential-replicate decoding and SE construction (transcript and
  gene level), 100% transcript-ID mapping.
- swish DTE (transcript + gene level) and satuRn DTU runs; head-to-head
  tables (Tables 9–11 below).

**Not yet done (do not cite as results):**
- Uncertainty-aware moderated-*t* implementation and its simulation
  benchmark.
- Divided-counts baseline (catchSalmon-style RTA overdispersion scaling +
  limma/edgeR DTU) and the route-1-vs-route-2 head-to-head — this is the
  primary planned comparison (P2.5).
- RSEM subset robustness check (KAZN + candidate genes; user-run, not a
  full parallel analysis).
- Figure production for Part II.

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

---

## Figure legends (Part II, draft)

**Fig 7. The uncertainty gap in DTU methodology.** Schematic of the three
existing strategies (removal / permutation / post-hoc correction) and the
proposed uncertainty-informed moderated-*t* position.

**Fig 8. Head-to-head on SRP229747.** (a) Detection summary (Table 9).
(b) FDR-regime compression for satuRn (regular vs empirical). (c) Overlap
structure (Table 10). (d) InfRV quartile stratification (Table 11) — flat
swish detection rate, reported as negative result.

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