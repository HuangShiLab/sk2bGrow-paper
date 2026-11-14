# Supervisor binary repair gate — 2026-11-14

## Scope

This gate covers the repair pass requested after
`supervisor_review_20261114.md`. It is **not** authorization to invent human
metadata or push either repository.

## 22-item checklist

| ID | Check | Result | Evidence |
|---:|---|---|---|
| 1 | Delivery satisfies repair-scope goal | yes | `manuscript/reviews/repair_ledger_20261114.csv` R01-R12 |
| 2 | Every delivered artifact is linked to a ledger task | yes | Repair and reviewer-disposition ledgers |
| 3 | Substitutions/deferrals are explicit | yes | Supplementary numbering and blocked metadata rows |
| 4 | Dependencies represented or explicitly deferred | yes | Repair ledger dependencies; blocked R14-R16 |
| 5 | Conclusions have current source artifacts | yes | Figure/table source files and repaired manuscript |
| 6 | Text, figure, table and source data agree | yes | Abstract `r=0.91` versus Table 2 exact `0.9116`; Fig. 1d corrected |
| 7 | Denominators/populations/exclusions are stated | yes | Compact Methods retains denominators; Table 14 notes filters |
| 8 | Uncertainty is appropriate | yes | Existing CIs/limits retained; exploratory saliva claim unchanged |
| 9 | Contrary/weak results remain reported | yes | Compression, dedup failure, sparse strict QC retained |
| 10 | Promised files exist | yes | Manuscript, compendium, Fig. 1, build scripts, manifest |
| 11 | Superseded outputs excluded from deliverable | yes | Microbiome DOCX moved to `manuscript/archive/` |
| 12 | File, figure and table references are current | yes | Compendium labels Figures 1-9 and Tables 1-14 |
| 13 | Rendered figures contain cited panels | yes | Rebuilt PDF page 5 contains Fig. 1a-d |
| 14 | Rendered tables/references resolve | yes | Table 14 and ten references render in PDF |
| 15 | Release checks run from recorded state | yes | `scripts/build_submission.sh` verifies exact tool versions |
| 16 | Software/parameters/inputs/checksums are recorded | yes | Environment files, provenance record, 44-hash manifest |
| 17 | Raw/derived data have concrete access | yes | Existing BioProject and repository statements retained |
| 18 | Outputs deterministic or nondeterminism documented | yes | 18 PNG/PDF hashes identical in two regenerations |
| 19 | Reviewer comments numbered with dispositions | yes | 138 unique rows in `reviewer_dispositions.csv` |
| 20 | Accepted/rejected/deferred changes distinguished | yes | Decisions include accepted, deferred and blocked |
| 21 | Prior relevant criticisms checked | yes | Citations and codenames repaired; open rows retained |
| 22 | Unresolved issues listed | yes | Three external blockers below |

**Repair-scope gate:** PASS (22/22 for the requested repair unit).

**Submission-status gate:** **DRAFT/BLOCKED**. It remains unsuitable for
submission because author-provided administrative data and exact remote release
state are unavailable.

## Remaining blockers

1. **R14 — author metadata:** affiliations, ORCIDs, postal address, funding,
   CRediT and acknowledgements.
2. **R15 — ethics:** saliva approval body, protocol identifier and consent
   details.
3. **R16 — release:** user must approve pushing both repository branches/tags;
   no push was performed.

## Verification performed

- Build command: `scripts/build_submission.sh` (exit 0).
- Manifest: `shasum -a 256 -c manuscript/release_manifest.sha256` (44/44 OK).
- Determinism: two consecutive `SOURCE_DATE_EPOCH=0` figure regenerations; all
  18 binary hashes identical.
- PDF QA: 26 pages; Fig. 1 on page 5 shows all panels a-d and corrected panel-d
  title; abstract contains `r = 0.91`; DOCX contains one embedded image.
- Disposition ledger: 138 unique numbered rows; unresolved items explicit.
