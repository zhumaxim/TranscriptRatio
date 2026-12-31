# Archive

These are validation-record outputs and interim analysis artifacts from
earlier development stages of TranscriptRatio. They are **not part of
the v1.0.0 release**; they are kept for traceability only.

- `manuscripts/` — interim manuscript drafts (v0.1–v0.5 lineage),
  superseded by the final manuscript (`manuscript3.md`, maintained
  separately at `D:\maxim\TranscriptRatio_md\`).
- `benchmarks/` — Phase-2 simulation benchmarks (v3/v4/v5 simulators),
  diffSplice column-selection diagnostics, negative-control experiments,
  pre-specified LOCO survival validation, pseudocount sensitivity.
- `phase3/` — Phase-3 pan-cancer ratio-reprogramming pipeline scripts
  and summary tables (KAZN case study).
- `root_scratch/` — early standalone analysis scripts and target
  transcript-ID lists kept at the repository root during development.

Release content lives at the repository root: `R/`, `tests/`,
`vignettes/`, `data/`, `scripts/validation/` (release validation
scripts, see Supplementary Methods SM4 of the manuscript),
`DESCRIPTION`, `NAMESPACE`, `README.md`, `LICENSE`, `submission/`.

Per-transcript and per-seed numeric products referenced by the
Supplementary Material (prefixed `planB_`, `planC_`, `planD_`,
`planE_`, `planG_`, `rsem_sens_`) are retained in the Zenodo archive
and under the analysis working directories; they keep their internal
file names for consistency with the Zenodo record.
