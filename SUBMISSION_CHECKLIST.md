# Submission checklist

## Target journal

- [x] Target journal selected: *Nature Methods*.
- [x] Compact manuscript formatted as a Brief Communication; full benchmark compendium retained for provenance and supplementary material.
- [x] Declarations and separate data/code availability statements added.
- [x] Cover letter targeted to *Nature Methods*.
- [x] Reviewer-suggestion worksheet added; at least three candidates included.
- [x] Record the author list and corresponding-author email: Yufeng Zhang, Shuwen Hou, Jingyi Zhang, Fei Teng, Shi Huang; Shi Huang, shihuang@hku.hk.
- [ ] Confirm author affiliations, ORCID IDs, and the corresponding author's postal contact details.
- [ ] Confirm funding statement.
- [ ] Confirm reviewer institutional emails and conflict checks.

## Scientific and statistical claims

- [x] Primary Zheng benchmark uses paired-end reads, signed fixed-origin fitting, and single-pass GC correction.
- [x] Residual two-pass GC correction is excluded from the primary benchmark and retained only as a diagnostic.
- [x] Matched-density landmark-source comparisons are described as bootstrap non-significance rather than equivalence.
- [x] Title and framing identify coordinate-aware V-fitting, not landmark determinism, as the source of the shallow-depth gain.
- [x] Count-level factorial is labelled post hoc and is not represented as read-level validation.
- [x] C5 legacy outputs are distinguished from current-policy refusion.
- [x] Explicit sorted-estimator C5 sensitivity arm is reported.

## Numerical and consistency checks

- [x] Verify every abstract number against committed tables.
- [x] Verify Results, figure captions, and table captions use the same primary-grid instance counts.
- [x] Check that C5 cost, recall, and QC analyses state the exact code policy used.
- [x] Regenerate all figures and tables after the final C5 update.
- [x] Render a *Microbiome* review draft to DOCX (archived).
- [x] Render the current *Nature Methods* draft to DOCX and PDF.
- [x] Complete visual QA of the current rendered *Nature Methods* draft (26 pages, with Fig. 1 embedded).
- [ ] Complete a figure/table caption audit against journal length limits.

## Manuscript packaging

- [x] Add a title-page scaffold.
- [x] Add keywords and a list of abbreviations.
- [x] Move data/code availability into journal Declarations.
- [x] Record package build versions and SHA-256 checksums for core source tables, figures and submission binaries.
- [ ] Finalize author metadata and CRediT contributions.
- [ ] Finalize acknowledgements and funding.
- [ ] Apply final *Nature Methods* production formatting at revision if requested.

## Code and data reproducibility

- [x] Copy current-policy C5 refusion outputs and aggregate statistics from HPC.
- [x] Copy explicit sorted-policy C5 sensitivity outputs from HPC.
- [x] Record HPC SLURM job IDs and code commits for the primary Zheng grid and C5 refusion arms.
- [ ] Reconcile the local, HPC, and GitHub sk2bGrow code branches.
- [ ] Tag and archive the exact code release.
- [ ] Push the final paper repository after author metadata and final QA.

## Remaining decisions before submission

- [ ] Confirm whether real-community disease/application data will be added before submission or reserved for follow-up.
- [x] Embed cited compact-manuscript Figure 1; retain the complete compendium as the numbered Figures 1–9/Tables 1–14 package.
