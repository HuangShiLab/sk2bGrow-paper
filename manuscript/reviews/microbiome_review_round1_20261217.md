# Microbiome-focused review, round 1 (2026-12-17)

## Summary

- CRITICAL: 1
- MAJOR: 5
- MINOR: 5
- Verdict: DRAFT — BLOCKED for submission, but suitable for continued technical optimization.
- Scope: source manuscript after conversion to a Microbiome methodology article. Administrative and archived-release items cannot be invented by the agent.

## Findings

| ID | Severity | Location / evidence | Finding | Required action |
|---|---|---|---|---|
| MC1.1 | CRITICAL | Title page; Ethics; Funding; Authors' contributions; Acknowledgements | Author affiliations/emails/ORCID, saliva ethics committee and protocol, funding, CRediT contributions, acknowledgements, licence and archival DOIs are unresolved. | Authors must supply facts; create public archive/version DOI. No fabrication. |
| MC1.2 | MAJOR | `manuscript_full_benchmark_20261027.md` referenced after References; no formal `Additional file 1` | The detailed evidence exists as a Markdown compendium, but Microbiome requires additional files that are named, cited and submitted as reviewable artifacts. | Build a formal Additional file 1 DOCX/PDF and list it in an Additional files section. |
| MC1.3 | MAJOR | Results paragraphs lack evidence pointers; Table 14 appears after References uncited; only Fig. 1 appears in Methods | Main Results do not link performance claims to the supplementary figures/tables, weakening evidence traceability. | Cite Additional file figures/tables at each primary Results claim and cite the saliva table. |
| MC1.4 | MAJOR | Automated scan: 67 em-dash occurrences | Project style prohibits em-dashes as sentence connectors; density remains high. | Rewrite in place with commas, colons, parentheses or separate sentences without changing technical claims. |
| MC1.5 | MAJOR | Availability statement: Zenodo DOI, code licence, MIxS crosswalk | Microbiome requires reviewer-accessible data/metadata/scripts and a persistent archived version. | Public sequencing links are adequate; code archive DOI, licence and MIxS crosswalk remain blockers. |
| MC1.6 | MAJOR | Current submission PDF is single-spaced and lacks visible line numbering | Microbiome general format requests double-line spacing and line/page numbering. | Produce a review-friendly DOCX/PDF with double spacing, line numbers and page numbers. |
| MC1.7 | MINOR | Runtime heading and C5 headings | `C5`, `C1`, `route A/B` remain repository-style labels in reader-facing Methods. | Use descriptive dataset/arm labels; retain path/accession identifiers in provenance. |
| MC1.8 | MINOR | Results: “yielded the first per-anchor capture-efficiency estimate” | Unqualified priority claim is avoidable. | Remove “first” or qualify with explicit evidence boundary. |
| MC1.9 | MINOR | Fig. 1 caption “Overview and worked example.” | Caption is not self-contained and does not state the method finding. | Make caption state the method conclusion and define panels a–d. |
| MC1.10 | MINOR | Methods computational environment contains multiple job IDs/commits | Reproducibility identifiers are useful but dense; some are process-like in main text. | Summarize environment and point to archived logs/manifests for full identifiers. |
| MC1.11 | MINOR | Build filename says Nature Methods | Output naming no longer matches target journal. | Rename release artifacts and update build/manifest paths. |

## Evidence checks

- Abstract: 201 words; Background/Results/Conclusions present; 7 keywords.
- Top-level order: Title page, Abstract, Background, Methods, Results, Discussion, Conclusions, Abbreviations, Declarations, References.
- Reference order 1–11 is consecutive and matches first use.
- Microbiome scope fit: methodology articles are explicitly in scope.
