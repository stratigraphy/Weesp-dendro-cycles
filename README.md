# Angstel/Vecht bog-oak chronology: code and data

Arts, M. and Bazelmans, J., *Decadal to multidecadal variability in a nearly
1.5-millennia-long bog-oak chronology from the Angstel/Vecht delta, the Netherlands
(1283 BCE–156 CE)*. Submitted to *The Holocene*.

## How to run

1. Open `Weesp.Rproj` in RStudio. This sets the working directory to this folder.
2. Open `Weesp_analysis.R` and source it (Ctrl+Shift+S), or run it section by section
   (document outline: Ctrl+Shift+O).

The one script produces every figure, table and p-value of the paper and the supplement,
in the order of the paper. It reads its input from `data/` and writes next to itself:

| Folder | Contents |
|---|---|
| `figures/` | Figures 2–7 and S1–S5 as vector PDF (Calibri) and as TIFF (800 dpi) |
| `tables/` | Table 1, Tables S1–S15 and the supporting tables, as CSV; `sessionInfo_Weesp.txt` |
| `saved_results/` | Each completed surrogate run, loaded instead of recomputed |

The tables and saved results in this repository come from a full run from scratch.

**Full rerun.** By default, completed surrogate runs in `saved_results/` are loaded, so a
run takes a few minutes and only redraws the figures and tables. Set `full_rerun <- TRUE`
(the first setting at the top of the script) to recompute every surrogate test from
scratch; this takes several hours at the published counts. At the end the script reports
how many tests it computed and how many it loaded. A full rerun reproduces the tables in
this repository exactly.

## Data (`data/`)

| File | Content |
|---|---|
| `AV_diagnostic_data.csv`, `AV_constant40.csv` | The std050, vsc101 and constant40 chronologies with sample depth |
| `stal_scot.csv` | Uamh an Tartair composite growth rate (Baker et al., 2015) |
| `sawtooth2020.txt` | South Sawtooth Lake AMV index (Lapointe et al., 2020), as archived at NOAA |
| `palgeo.jpg` | Map of Figure 1, modified after Vos et al. (2018) |
| `AV_objects_07.rds` (optional) | The detrending variants of S6, built from the raw ring widths by J. Bazelmans' step scripts. Without it, that one section is skipped |
| `AV_rwi.csv` (optional) | The detrended individual series, for the spectra of single constant-replication draws (S5). Without it, that one section is skipped |

## Surrogate counts and seeds

Set at the top of the script. The published values use 10,000 surrogates for Table 1,
2,000 surrogate fields for the duration-based and patch-area persistence tests, 20,000 for
the band-pass correlations, 500 for the step test (Figure S5), 1,000 for Table S13, and
2,000 surrogates and 1,000 fields for the supplementary suite at ω₀ = 6 (Tables S1–S4,
S6–S8). Seeds: 1337 for the main analysis; the patch-area test (seed 4302), Table S13
(seed 2013), the supplementary suite and the detrending variants (seed 20092026) each run
on their own random number stream, so every section returns the same values whether or
not the others have been run.

## Packages

`astrochron`, `multitaper`, `readxl` and `systemfonts` are required; `scico` (colour maps)
and `jpeg` (Figure 1) are optional. Only base graphics and the standard `pdf()` and
`tiff()` devices are used.
