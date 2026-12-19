# Release-state verification, round 3 (2026-12-17)

## Scope

This round hardened the reviewed submission candidate without changing manuscript claims. It verifies that the exact reviewed state is externally accessible while preserving the unresolved administrative and archival blockers.

## Verified state

| Check | Result | Evidence |
|---|---|---|
| Working tree clean | PASS | `git status --short` returned no tracked changes before push. |
| Remote branch non-divergent before push | PASS | `git rev-list --left-right --count origin/main...main` returned `0 6`. |
| Sensitive-content scan | PASS | PCRE2 scan found no 18-digit identity-card pattern, AWS access-key pattern, or private-key marker. |
| Artifact integrity | PASS | 46-entry SHA-256 manifest verified successfully. |
| DOCX integrity | PASS | Both main and Additional file 1 `word/document.xml` parsed as OpenXML. |
| Branch push | PASS | GitHub accepted `05ebe5f..ca9f804  main -> main`. |
| Local/remote identity | PASS | Local `main` and `origin/main` both resolve to `ca9f8043277075940972ec0eb30a341604bfbc5f`. |
| Candidate tag | PASS | `submission-candidate-2026-12-17-ca9f804` was pushed and verified with `git ls-remote`. |
| External submission | NOT PERFORMED | No journal submission occurred. |

## Remaining release blockers

1. Author affiliations, emails, ORCIDs, funding, CRediT, and acknowledgements.
2. Saliva ethics committee and protocol/consent statement.
3. Code licence confirmation.
4. Persistent Zenodo/archival DOIs for exact code and paper snapshots.
5. MIxS-compliant metadata crosswalk.
6. All-author approval and APC/institutional agreement.

## Round 3 addendum: dataset citations (2026-12-17)

| Check | Result | Evidence |
|---|---|---|
| Public dataset metadata retrieval | PASS | NCBI EFetch titles verified for PRJNA615952, PRJNA689204, PRJNA974210 and PRJNA1131785. |
| Dataset citation placement | PASS | Availability section cites PRJNA615952 as [12], PRJNA689204 as [13], PRJNA974210 as [14] and PRJNA1131785 as [15]. |
| Reference order after data citations | PASS | References 1–15 are consecutive and first-use order is identical. |
| Rendered PDF verification | PASS | Main PDF contains all four BioProject identifiers, URLs and access dates. |
| Package integrity after rebuild | PASS | 46-entry SHA-256 manifest verified; both DOCX files parsed as OpenXML. |

## Round 3 addendum: public-record MIxS crosswalk (2026-12-17)

| Check | Result | Evidence |
|---|---|---|
| Crosswalk creation | PASS | `scripts/build_mixs_crosswalk.py` queried public ENA records and wrote 93 run-level rows representing 61 unique BioSamples. |
| Project coverage | PASS | PRJNA615952, PRJNA689204, PRJNA974210 and PRJNA1131785. |
| Assay coverage | PASS | 17 Zheng runs, 3 Sun runs, 9 contactor runs, 32 matched saliva WMS runs and 32 matched saliva 2bRAD runs. |
| No invented metadata | PASS | Public fields are mapped; absent environment biome/feature/material and other missing fields are explicitly marked `MISSING`. |
| Additional file integration | PASS | Main manuscript cites and lists Additional file 2; rebuilt PDF contains the crosswalk statement. |
| Artifact integrity | PASS | SHA-256SUMS validates the crosswalk; the 49-artifact release manifest verifies. |
| Compliance status | PARTLY DONE | The crosswalk is generated, but full MIxS compliance still requires author completion of missing fields. |

## Round 4 addendum: author, affiliation and funding metadata (2026-12-19)

| Check | Result | Evidence |
|---|---|---|
| Author list update | PASS | Main and Additional file 1 title pages now list Yufeng Zhang and Shi Huang only, matching the author metadata supplied on 2026-12-19. |
| Affiliations | PASS | Faculty of Dentistry, The University of Hong Kong, Hong Kong SAR, China; and The University of Hong Kong Shenzhen Institute of Research and Innovation, China are inserted with superscripts a and b. |
| Corresponding author | PASS | Shi Huang is marked with # and includes shihuang@hku.hk. |
| Funding | PASS | National Natural Science Fund of China (32572519) is inserted in both manuscripts. |
| Stale author names | PASS | Shuwen Hou, Jingyi Zhang and Fei Teng are absent from the current main manuscript, full benchmark compendium and cover letter. |
| Rendered artifact verification | PASS | Main PDF page 1 visually inspected; PDF and DOCX text extraction confirms authors, affiliations, corresponding email and funding. |
| Release integrity | PASS | 49-artifact SHA-256 manifest verified after rebuild. |
| Remaining administrative blockers | OPEN | ORCID, all-author approval, CRediT roles, acknowledgements, saliva ethics committee/protocol, licence, Zenodo DOI, MIxS missing fields and funder-role statement remain unresolved. |
