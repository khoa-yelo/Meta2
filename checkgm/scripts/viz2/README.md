# Paper figures (v2)

These are the scripts that draw figures 1-5 of the manuscript in `paper/`, and they are the only figure set the current
`main.tex` includes; the Python set in `scripts/viz/`, sixteen figures numbered up to 18, drew the superseded drafts and
is kept for provenance. The work is split in two so that the numbers and the drawing stay separate:

1. `prep.py` reads the results tables and the scored bundles and writes tidy CSVs to `figures/v2/data/`.
   Every number in a figure comes from a file named there; nothing is typed by hand.
2. `figures.R` draws them with ggplot2 + patchwork into `figures/v2/figN.pdf` (and a 300 dpi PNG preview).
   One theme and one palette throughout: blue below the healthy range (light blue expected but missing),
   orange above it, grey within; violet for checkGM, greys for comparators; teal/ochre for the two pipelines.

```sh
CHECKGM_PROJECT=$PWD REFMB_PROJECT=$PWD python scripts/viz2/prep.py
Rscript scripts/viz2/figures.R            # or: Rscript scripts/viz2/figures.R fig3 fig4
```

The scripts expect the project workspace rather than this repository. Each takes the project root from
`CHECKGM_PROJECT` (`REFMB_PROJECT` is still accepted) and falls back to the original workspace path, so running them
elsewhere means exporting the variable to a directory laid out like the workspace. `prep.py` imports two helpers from
`scripts/viz/`; `prep.py` and `prep_select.py` take the presence/absence rule from `scripts/viz_final/calls.py`
(missing only where at least 97.5 % of the reference adults of the sample's depth band carry the feature, the package's
`MISSING_PREV`); `prep.py`, `prep_select.py` and `prep_age.py` take the age cohorts from `scripts/s19_age_signature.py`.
`prep_age.py` writes the data of the ageing figure. These copies were last synced with the workspace on 2026-11-29
(workspace files dated 2026-10-30/31), together with the two `scripts/viz/` helpers `prep.py` imports
(`example_case.py`, `fig17_range_report.py`). The final figure set has its own scripts in `scripts/viz_final/`, and the
variant analysis that leaves the Hadza study (PRJEB49206) out of the assembly baseline has its drivers in
`scripts/nohadza/`; both are described in `../../README.md` (section Documentation).

The Python side needs the project environment (pandas, numpy, pyarrow, scipy, statsmodels, scikit-learn). The R side loads ggplot2, patchwork, dplyr,
tidyr, readr and scales, and needs two more that no `library()` call names. `ragg` is called as `ragg::agg_png` by the
`save_fig` helper that every figure goes through, and the same helper writes its PDF with `cairo_pdf`, so a
cairo-enabled R is required too. Both are satisfied in the project's R environment, which is why nothing has ever
complained about them.

The manuscript itself is `paper/main.tex` (IEEEtran conference class, builds with `tectonic main.tex`).
