# Changelog

## 1.1.0 (29 December 2026)
- Observer and laboratory data corrected at the source (row-level correction lists from the QC outputs); all Python and R scripts rerun. Measured fish 21,488 (was 21,483); laboratory LWR on 1,887 fish (was 1,886). Main results unchanged in substance (95.8 % juveniles, Z 1.48, E 0.53); updated values in `RESULTS.md`.
- `11_literature_comparison.py`: no longer fails when no growth fit of this study passes the plausibility rule (φ′ 3.8–4.4); plot titles then say "published studies".
- `R13_summary_consistency.R`: catch weights compared in kg.
- `cbop_config.py`: laboratory length–weight values updated to the final laboratory run.
- New: `RESULTS.md`, `docs/ANALYSIS_FLOW.md` with flow diagrams (`docs/analysis_flow.png`, `.svg`).
- Removed internal working notes from `docs/`.
- All 95 thesis figures replaced with the final versions.

## 1.0.0 (7 December 2026)
- First version: Python observer and laboratory analysis, R validation and BLICC, thesis figures.
