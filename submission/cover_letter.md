# Cover Letter

**To:** The Editor-in-Chief, *Bioinformatics* (Oxford University Press)

**Re:** Submission of "TranscriptRatio: a proportion-based framework for detecting transcript switching independent of gene-level expression"

Dear Editor,

We are pleased to submit our manuscript describing **TranscriptRatio**, an
open-source R package and analytical framework for the detection and
quantification of *transcript proportion reprogramming* ("transcript
switching") — changes in the relative abundance of a gene's transcripts
that are decoupled from gene-level total expression.

**Why this matters.** Gene-level differential expression analysis is blind
to a major regulatory layer by construction: a switch that raises one
isoform while lowering another leaves the gene total unchanged. Our
benchmarking demonstrates that standard count-based methods (edgeR)
report astronomically misleading log-fold-changes (|logFC| up to ~21) for
*passively* displaced transcripts under pure proportion shifts, conflating
total abundance with composition. TranscriptRatio addresses this with a
composition-data approach: within-gene proportions, centred log-ratio
(CLR) transformation, and moderated inference, plus clustering of ratio
correlation structure and nested Cox models for incremental prognostic
value.

**Key results.**
1. A simulation benchmark with known truth classes (active / passive / null)
   shows TranscriptRatio recovers actively switched transcripts while
   gene-level methods generate spurious extreme effects for passive ones.
2. In a pan-cancer application across 10 multi-transcript genes and 6+
   TCGA cohorts (9,164 tumour samples with survival), 10/10 genes showed
   significant transcript ratio reprogramming; KAZN served as the core
   case study (5/7 transcripts significant in LUAD).
3. Ratio-vs-total contrasts show ratio testing detects substantially more
   significant transcripts than total-expression testing (mean 0.88 vs
   0.57 for KAZN), with the strongest dissociation in stomach
   adenocarcinoma (ratio max|logFC| 1.54 vs total 0.32).
4. **Qualified incremental prognostic result (reported transparently):**
   incremental prognostic value of KAZN ratio features beyond gene-level
   expression is cancer-type- and feature-specific rather than universal.
   Entering all seven transcript proportions as covariates over-parameterises
   the nested Cox model (proportions sum to one) and dilutes signal;
   compressing them into a single switching-direction score
   (log2 of down-vs-up isoform proportions) makes lung adenocarcinoma
   significant (LRT p = 0.026, ΔAIC +2.98), where the multi-transcript
   features were not, while the kidney papillary signal resides in specific
   down-regulated isoforms rather than the coarse direction. Most cohorts
   show no significant increment. We present this honest, qualified result
   rather than selecting only positive cohorts.

**Fit for Bioinformatics.** The work is a methods contribution with a
public, reproducible implementation (MIT license, GitHub:
https://github.com/zhumaxim/TranscriptRatio, release v0.1.0), comprehensive
unit tests (22/22 passing), and a vignette. It targets the journal's
original-paper section for computational biology software.

**Ethics.** This study uses only publicly available de-identified data
(TCGA/GTEx via UCSC Xena); no human-subjects approval was required. No
conflicts of interest exist. All data sources are documented in
`data/SOURCES.md` within the repository.

We suggest the following reviewers (candidates identified from the
literature on transcript-level quantification and isoform switching in
cancer; **all names must be verified against publication records and
checked for conflicts of interest before submission**):

1. **Dr. Konrad Froussios** — author of "A tool and a warning:
   differential isoform usage with RATs" (F1000Research, 2023;
   doi:10.7490/f1000research.1114623.1); direct methodological expertise
   in differential isoform usage.
2. **Dr. Jiwoon Shim** — co-author of "Pathogenic impact of transcript
   isoform switching in 1,209 cancer samples covering 27 cancer types"
   (Scientific Reports, 2020; Borkhardt/Kahraman group); pan-cancer
   isoform-switching experience.
3. **Dr. Vinícius S. Ferreira** — co-author of the above Scientific
   Reports paper; computational cancer transcriptomics.
4. **Dr. Gordon Simpson** — senior author of the RATs paper; transcript
   quantification methodology (Monash University).
5. **Dr. Michael Love** — developer of DESeq2 and the tximport
   ecosystem; compositional analysis of RNA-seq and transcript-level
   summarisation.

*Verification required: confirm each candidate's current affiliation,
email, and absence of conflict with the authors. Do not submit this list
as-is.*

We confirm that this manuscript is original, has not been published
elsewhere, and is not under consideration by another journal. All authors
have approved the submission.

Thank you for your consideration.

Sincerely,

**Maxim Zhu**
Independent researcher
zhu.maxim@gmail.com
ORCID: _(to be added)_
