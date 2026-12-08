# Code and data audit, November 2026

In November 2026 the whole pipeline was audited before the results were finalised. This page summarises what was
checked, what was fixed and how the fixes changed the results. The full record (findings table, audit scripts,
diagnostics and their outputs) is kept in git tag **`audit-record-2026-11`** and in pull requests #1–#4:

| PR | Branch | Content |
|---|---|---|
| #1 | `fix/haul-effort-datatype` | DATRAS DataType and haul-duration alignment (exactly 30-min hauls) |
| #2 | `test/production-audit` | Audit test suite and findings, no pipeline changes |
| #3 | `fix/audit-code-bugs` | Code fixes (branch A) |
| #4 | `fix/audit-data-definitions` | Data-definition fixes (branch B; the current results) |

To read the record: `git show audit-record-2026-11:audit/findings.md` (or check out the tag).

Pre-B2 result and methods drafts (`H1_results/` and the superseded `display_discussion/` drafts, removed Dec 2026) are preserved at tag `audit-record-2026-11`.

## What was checked

- **Every live script** in the run order, against the methods text and against external definitions: the ICES
  DATRAS vocabularies (LngtCode, DataType, HaulVal), the DATRAS FAQ and IBTS manual, FishGlob's `get_datras.R`
  and the reference EEoS code (`biomass.py`, upstream commit a96f406).
- **Seventeen known leads**: length-class midpoints, rows lost to filters, the residual sign, log base, FP_between
  averaging, the B_obs definition and source versions, species pool, length type, m_min units, REML and the CAR
  adjacency, inclusion rules, robustness specifications, solver failures, download dates and the methods counts.
- **A test suite** (`pipeline/tests/testthat/`): input contracts, hand-computed units, a 42-community golden test of
  the EEoS solver, haul accounting and join cardinality, provenance (every input of a live script has a live
  producer) and metamorphic checks. Mutation testing checked that the tests catch planted errors.
- **Measured catch weight** (`CatCatchWgt`) as an independent check on the modelled B_obs.

## Main fixes

| Fix | Before | After |
|---|---|---|
| Haul duration and DataType conversion (PR #1) | DataType C counts (stored per hour) used as raw counts, so N and E were about 2× too large for 30-min tows; tows of any duration kept | C counts × HaulDur/60, R/P/S counts × SubFactor; only hauls of exactly 30 min kept |
| Absolute residual (F-A5) | H2/H3 response was the signed residual ln B_obs − ln B_pred | \|ln B_obs − ln B_pred\|, as specified |
| Length-class midpoints (F-A1, F-A2) | LngtCode "0" (0.5 cm classes) got +0.5 mm instead of +2.5 mm; LngtCode "5" (5 cm classes, in cm) was read as mm, turning 60–145 cm fish into 6–14.5 cm | Midpoints from the ICES LngtCode vocabulary |
| Failed solves (F-A16) | `biomass.py` only prints constraint failures, so 5 hauls carried meaningless B_pred | Absolute constraint deviation checked in R; failing hauls excluded and logged |
| In-house B_obs (B2) | FishGlob biomass: a different length–weight table, lower-bound lengths, missing taxon weights counted as 0 | B_obs = Σ raw count × a·L^b from the same rows, midpoints and table as S, N and E |
| FishBase 26.06 table (F-B8, F-B13) | Lookup built in a non-runnable notebook; 53 fish taxa without coefficients silently dropped from S, N, E and m_min | `pipeline/build_lw_lookup.R` (FishBase 26.06, WoRMS names, genus/family fallbacks): all 220 taxa resolved |
| Single DATRAS download (F-A17) | HL from April 2026, HH from November 2026 | HL and HH from one download (9 Nov 2026). DATRAS records are revised after resubmission, so the analysis is pinned to that download |

Also fixed: live spatial inputs (the CAR adjacency and kNN lag are now built in the pipeline instead of being read
from exploratory or stale files; F-B13, F-B15), the non-fish taxon list (F-B12) and a seed for the H1 null (F-B18).

One finding is kept as a logged limitation: **F-A11**, 8 standard-length / untyped records applied to total lengths
(0.004% of individuals; see `analysis_protocol.md` 3.3 and `outputs/lw_fallback/`). Its test is the only expected
failure in the suite.

## Effect on the results

| | Before the audit (effort-fixed, PR #1) | Code fixes (A) | Current (B2) |
|---|---|---|---|
| H1 hauls | 10,128 | 10,123 | 10,399 |
| H2/H3 hauls (158 rectangles) | 8,670 | 8,665 | 8,938 |
| H1 1:1 log R² | 0.661 | 0.655 | 0.563 |
| Pearson r (ln B_obs, ln B_pred) | 0.986 | 0.987 | 0.991 |
| Mean log bias | −0.652 | −0.663 | −0.768 |
| Median B_pred / B_obs | 1.96 | 1.97 | 2.15 |

Before the duration fix (12,069 hauls), the 1:1 log R² was −0.22 and EEoS over-predicted by about 3.7–4.1×.

- **H1.** EEoS still tracks relative biomass closely (r² 0.98) but over-predicts absolute biomass. Most of the drop
  in 1:1 R² from A to B2 comes from the B_obs definition: in-house B_obs is a median 0.91 of FishGlob's, so the
  offset grows while the association improves.
- **H2/H3.** The absolute residual reverses the sign of every slope (99% of residuals are negative, so
  |r| ≈ −r). The B_obs definition is the step the slopes are most sensitive to: in B2, H2 2008–2015 and H3
  1985–1991 become Bonferroni-significant, H2 1992–2001 loses raw significance, and H3 1992–2001 and 2002–2007 sit just
  above the Bonferroni threshold. The midpoint fix and the lookup update move the slopes only at the margin.
- **Measured catch weight** is incomplete for 49% of hauls and recorded ~10× or ~100× too small in whole
  country-year blocks for a further 13%. On the 38% reliable hauls it agrees with modelled B_obs (median ratio
  0.98, r² 0.99; Figure S1).

Current statistics and their sources: `outputs/results_stats.md`. Methods in full: `analysis_protocol.md`.
