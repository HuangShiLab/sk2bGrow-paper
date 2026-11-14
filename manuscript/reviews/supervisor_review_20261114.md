# Supervisor delivery review — 2026-11-14

## Frozen goal and completion rule

**Deliverable:** determine whether the current *Nature Methods* submission
package in `HuangShiLab/sk2bGrow-paper` passes the supervisor binary delivery
gate.

**Artifact scope:** `manuscript/manuscript.md`,
`manuscript/manuscript_full_benchmark_20261027.md`,
`manuscript/submission/sk2bGrow_Nature_Methods_submission_draft.docx`,
`manuscript/submission/sk2bGrow_Nature_Methods_submission_draft.pdf`,
`figures/out/fig1_overview.png` through `fig9_mag_qc_cost.png`, `tables/`,
committed benchmark outputs, release scripts, cover letter, submission
checklist, and prior review records.

**Completion rule:** the package is **ready** only when all 22 mandatory items
in `supervisor/references/delivery-review.md` answer `yes`. Any `no` makes the
output a draft or blocked deliverable. This review is not a license to call the
paper submission-ready.

**Execution ledger:** `manuscript/reviews/supervisor_ledger_20261114.csv`.
All 23 review-process tasks are `done`. The underlying paper deliverable fails
the gate.

## Binary gate summary

| Gate item | Result | Principal evidence |
|---|---:|---|
| 1. Scope and goal | PASS | Review covers the whole package, not one section. |
| 2. Artifact linkage | PASS | Ledger maps every check to the reviewed artifacts. |
| 3. Substitutions/deferrals | PASS | Archived *Microbiome* draft and isolated import snapshot are declared. |
| 4. Dependencies | PASS | External author inputs remain explicit. |
| 5. Current source artifact | FAIL | Figure and abstract claims disagree with current evidence. |
| 6. Text/figure/table/data numbers | FAIL | See findings 2-3. |
| 7. Denominators/exclusions | PASS | Audited primary claims state n, coverage, media, filters, or zeros. |
| 8. Uncertainty | PASS | Compression, intervals, paired designs, and assay limits are reported. |
| 9. Weak/contrary results | PASS | Pilea speed advantage, QC loss, sparse saliva overlap, and negative controls are reported. |
| 10. Promised files | FAIL | Promised supplementary labels are not files; current package omits cited main figure. |
| 11. Temporary/superseded outputs | FAIL | Superseded *Microbiome* DOCX remains in the submission directory. |
| 12. Names/references current | FAIL | Supplementary numbering is inconsistent. |
| 13. Rendered figure panels | FAIL | Compact DOCX/PDF cites Fig. 1 but contains no Fig. 1 image. |
| 14. Tables/reference resolution | PASS | 16 compact-manuscript paths and 9 compendium image paths resolve. |
| 15. Release checks | PASS | `make_tables.py`, `make_figures.py`, and factorial output generation ran successfully from the committed state. |
| 16. Versions/seeds/checksums | FAIL | Figure environment/version/checksum provenance is incomplete. |
| 17. Availability | FAIL | Exact release state is not available remotely. |
| 18. Determinism | FAIL | Figure binaries are nondeterministic and the nondeterminism is undocumented. |
| 19. Reviewer dispositions | FAIL | Prior comments are not consolidated in a numbered disposition ledger. |
| 20. Tracked changes | PASS/N/A | No tracked changes are present in current sources. |
| 21. Prior criticisms | FAIL | Reference breadth and internal codenames remain unresolved. |
| 22. Unresolved issues listed | PASS | Placeholders/checklists identify blockers. |

## Violations

### 1. Administrative title-page and declarations blockers remain

**Failed gate IDs:** R10; final delivery rule.
**SKILL.md rule:** `delivery-review.md` §10, “Do all promised files exist at
their stated paths?”; also §22 for explicit unresolved issues.

**Evidence:** `manuscript/manuscript.md:7` still contains
`[Complete institutional affiliations before submission]`; line 9 says the
corresponding author's institutional address and ORCID are unconfirmed; lines
1065, 1110, 1114, and 1118 contain unresolved ethics, funding, CRediT, and
acknowledgement placeholders. These placeholders are carried into the rendered
DOCX/PDF.

**Minimum repair:** add affiliations and ORCIDs; complete funding, CRediT,
acknowledgements, and the saliva ethics body/protocol identifier; regenerate
DOCX/PDF.

### 2. The abstract rounds the 1× correlation upward relative to Table 2

**Failed gate ID:** R06.
**SKILL.md rule:** `delivery-review.md` §6, text/figure/table/source data must
contain the same numbers.

**Evidence:** `manuscript/manuscript.md:19` reports “r = 0.92 and 0.96 at 1×
and 2×”. `tables/table2_ecoli_accuracy.md` reports Pearson r = **0.912** at 1×
and 0.958 at 2× for anchors + V-fit. The 1× value rounds to 0.91, not 0.92. The
same over-rounding appears in the rendered PDF.

**Minimum repair:** change the abstract and all matching summaries to
`r = 0.91` (or another exact, consistently rounded representation), then
regenerate the package.

### 3. Figure 1d contradicts the manuscript's own panel-containment statement

**Failed gate IDs:** R05; R06.
**SKILL.md rule:** `delivery-review.md` §5, every conclusion needs a current
source artifact; §6, text/figure/source consistency.

**Evidence:** `figures/overview.py:189` renders the Fig. 1d title as
“16 enzymes = 16 strata”, and the rendered figure shows that wording. But
`manuscript/manuscript.md:325-330` explicitly states that fusion treats the
16 enzymes as independent strata, they are not independent, Bsp24I is contained
in CjePI, and the panel has at most about 15 independent strata.

**Minimum repair:** revise Fig. 1d to say, for example, “16 enzyme strata; ≤15
independent”, regenerate Fig. 1 and the package, and check all derived claims
for the same wording.

### 4. Promised supplementary labels do not correspond to the supplied artifacts

**Failed gate IDs:** R10; R12.
**SKILL.md rule:** `delivery-review.md` §10, promised files must exist; §12,
figure/table names and references must be current.

**Evidence:** `manuscript/manuscript.md:1153` promises “Supplementary Figures
S1-S9 and Supplementary Tables S1-S14” in
`manuscript_full_benchmark_20261027.md`. That compendium labels the same assets
as `Fig. 1`-`Fig. 9` and `Table 1`-`Table 14`, not `S1`-`S9` or `S1`-`S14`.
There are no files named as the promised supplementary S-series.

**Minimum repair:** choose one numbering scheme. Either relabel the compendium
figures/tables as S1-S9/S1-S14 and split main from supplementary content, or
change the compact manuscript to refer to the existing compendium numbering.

### 5. The current compact package cites Fig. 1 but does not contain it

**Failed gate ID:** R13.
**SKILL.md rule:** `delivery-review.md` §13, rendered figures must contain every
panel cited by the caption.

**Evidence:** the compact manuscript cites Fig. 1a at line 98, Fig. 1c at line
286, and Fig. 1d at line 309. `manuscript/manuscript.md` contains zero image
links. The rendered 25-page DOCX/PDF therefore presents none of the cited Fig. 1
panels. The nine images exist only in the separately maintained full compendium.

**Minimum repair:** embed Fig. 1 (and any other main figures required by Nature
Methods) in the compact submission, or submit a separate figure package whose
cross-reference explicitly resolves every main-figure callout. Regenerate and
visually QA the DOCX/PDF.

### 6. A superseded submission draft remains in the formal submission directory

**Failed gate ID:** R11.
**SKILL.md rule:** `delivery-review.md` §11, temporary, duplicate, and
superseded outputs must be excluded from the deliverable.

**Evidence:** `manuscript/submission/` contains both the current
`sk2bGrow_Nature_Methods_submission_draft.docx` and the superseded
`sk2bGrow_Microbiome_submission_draft.docx`. README labels the latter as
archived, but its location makes accidental submission possible.

**Minimum repair:** move the *Microbiome* DOCX to an explicit `archive/`
directory outside `manuscript/submission/` or remove it from the submission
artifact set while retaining provenance elsewhere.

### 7. Computational provenance is incomplete for the current release checks

**Failed gate ID:** R16.
**SKILL.md rule:** `delivery-review.md` §16, software versions, parameters,
seeds, inputs, and checksums must be recorded.

**Evidence:** `manuscript/manuscript.md:1048` records Python 3.12.4 for
benchmark work, but the paper-figure environment used here is Python
3.12.13. `requirements-paper.txt` pins four libraries but not Python or the
DOCX/PDF conversion toolchain. There is no checksum manifest for committed
figure/table outputs or source tables.

**Minimum repair:** add a paper-release lockfile or environment specification
including Python and conversion tools; add SHA-256 checksums for source tables
and final figure outputs; distinguish benchmark runtime provenance from
figure-regeneration provenance.

### 8. The exact submission state is not available from the declared public URLs

**Failed gate IDs:** R17; R15 for external reproducibility.
**SKILL.md rule:** `delivery-review.md` §17, raw/derived data must be available
or covered by concrete access; §15, release checks must run from the recorded
state.

**Evidence:** the availability statement points to public GitHub repositories,
but `sk2bGrow-paper` is one commit ahead of `origin/main` and its RC tag is
local only. Likewise, `sk2bGrow` is one commit ahead and its RC tag is local
only. A reviewer cannot currently reconstruct the tagged state from GitHub.

**Minimum repair:** push both branches and RC tags, verify remote hashes
`2988c37` and `30c0048`, then update archival statements and DOIs/Zenodo or
institutional archive identifiers before submission.

### 9. Figure binaries are nondeterministic despite a “pure function” claim

**Failed gate ID:** R18.
**SKILL.md rule:** `delivery-review.md` §18, outputs must be deterministic
unless nondeterminism is documented.

**Evidence:** rerunning `figures/make_tables.py`, `figures/make_figures.py`, and
`factorial_benchmark/make_factorial_outputs.py` left all table hashes unchanged
but changed all 18 PNG/PDF figure hashes. For example,
`figures/out/fig1_overview.pdf` changed from SHA-256 `08739a66…` to
`7bf24799…`. The availability statement calls figures “a pure function” without
documenting this binary-level nondeterminism.

**Minimum repair:** set matplotlib metadata/`SOURCE_DATE_EPOCH` and PDF creation
settings to produce byte-stable outputs, or amend the statement to say the
visual content is reproducible while binaries contain timestamps and are not
byte-identical.

### 10. Prior reviewer comments lack a consolidated numbered disposition record

**Failed gate ID:** R19.
**SKILL.md rule:** `delivery-review.md` §19, every reviewer comment must be
numbered with a disposition.

**Evidence:** relevant comments exist in
`manuscript/reviews/internal_review_2026-09-22.md`,
`nature_skills_review_2026-09-22.md`, `simulated_reviews_2026-09-11.txt`, and
dataset-level `REVIEW.md` files, but there is no single disposition table
mapping each numbered comment to accepted/rejected, action, artifact, and
current status.

**Minimum repair:** create a comment-to-disposition ledger with stable IDs,
decision, exact revision or source artifact, and verification status. Mark
unresolved comments explicitly.

### 11. Relevant prior criticisms remain visible in the current manuscript

**Failed gate ID:** R21.
**SKILL.md rule:** `delivery-review.md` §21, prior criticisms relevant to the
deliverable must be checked.

**Evidence:** the 2026-09-22 internal review flagged narrow literature coverage;
the compact manuscript still lists only eight references and omits dedicated
iRep/CoPTR/DEMIC-style PTR-method citations. It also retains reader-facing
internal codenames such as “C5” in Results line 61 before Methods section 3.6
defines it at line 596, contradicting the earlier review's readability concern.

**Minimum repair:** add the relevant PTR literature at first claim; define or
replace route/codename labels in reader-facing Results and Discussion; record
both repairs in the disposition ledger.

## Stop report

1. **Ledger status:** all 23 review tasks are done;
   `manuscript/reviews/supervisor_ledger_20261114.csv`.
2. **Completed work:** all 22 mandatory delivery checks were executed; all
   violations are recorded above.
3. **Exact stop reason:** the delivery gate fails on R05, R06, R10, R11, R12,
   R13, R16, R17, R18, R19, and R21. Some repairs require external human input;
   other repairs can proceed immediately.
4. **Status:** **draft/blocked**, not submission-ready.
5. **First resume action:** create the numbered reviewer-disposition ledger,
   then repair content/numbering/figure-package violations before adding final
   human metadata and regenerating the DOCX/PDF.

## Reproducibility checks performed

- `figures/make_tables.py`: exit 0; table outputs byte-identical.
- `figures/make_figures.py`: exit 0; 18 PNG/PDF hashes changed.
- `factorial_benchmark/make_factorial_outputs.py`: exit 0.
- Compact-manuscript backtick paths: 16/16 resolve.
- Full-compendium image paths: 9/9 resolve.
- Rendered PDF: 25 pages.
- Rendered DOCX text: authors, corresponding email, key results, Table 14, and
  declarations present; administrative placeholders also present.
