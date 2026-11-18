# Reproducing data in "SECRET AGENT O-GlcNAcylates Hundreds of Proteins Involved in Diverse Cellular Processes in Arabidopsis" with a random number generator

**Summary**

- **113 of the 144 O-GlcNAc ratio cells** in Supplementary Data 1 (columns `Median.L.H.Int.F1` and `Median.L.H.Int.F2`, 72 peptides) equal `100 + 20 * rnorm()` after R's `set.seed(10)`, printed to 10 significant digits. They are exactly the cells above 54.99. The other 31 cells are short numbers, none above 53.2, and are not claimed.
- The paper's Supplementary Data 2 says, for the scatter plot of its Skyline ratios, that "Ratios (L/H) values over 54.99 from skyline output are imputed with values from a normal distribution around 100 with a range of 20 (100 +- 20)". The same rule fits Supplementary Data 1 with no exception, but neither Data 1 nor the article's text mentions imputation.
- Fig. 2D plots these cells: all 72 O-GlcNAc and all 15 control points sit at the sheet's (F1, F2) pairs.
- The ECT2 peptide is quoted in Fig. 2C as F1 L/H = 156, F2 L/H = 199; its row in Data 1 holds two draws, 97.96 and 114.33.

## Paper

Shrestha R., Karunadasa S., Grismer T. S., Reyes A. V., Xu S.-L. "SECRET AGENT O-GlcNAcylates Hundreds of Proteins Involved in Diverse Cellular Processes in Arabidopsis." *Molecular & Cellular Proteomics* 2024; 23(4): 100732.
[doi:10.1016/j.mcpro.2024.100732](https://doi.org/10.1016/j.mcpro.2024.100732) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC10979276).

## Dataset

Supplementary Data 1 (`mmc1.csv`, open access, copied here as `supplementary_data_1.csv`) has 87 rows and the columns `Acc..`, `DB.Peptide sequence`, `Median.L.H.Int.F1`, `Median.L.H.Int.F2` and `Linkage`. Rows 2-73 are the 72 O-GlcNAc peptides, rows 74-88 are 15 control peptides. F1 and F2 are the two biological replicates of the 14N/15N SILIA experiment; L/H is the light-to-heavy ratio, WT over *sec-5*.

What the paper says about the quantification (Results, "Quantifying O-GlcNAc Abundance Levels Between WT versus sec-5 Mutant"):

- "Quantified sugar-modified peptides were selected with a 204 neutral loss."
- "In total, we quantified 72 O-GlcNAc peptides from 57 proteins detected in both replicates (Fig. 2D and supplemental Data S1)."
- "In contrast, the scatter plot demonstrated that all quantified O-GlcNAc-modified peptides detected in both replicates consistently exhibited a significant reduction in the sec-5 mutant (Fig. 2D)."
- Fig. 2 legend, panel D: "scatterplot showing ratios of O-GlcNAc-modified peptides from modified proteins and control peptides from housekeeping proteins. Quantification using SILIA–MS1 was performed in both F1 and F2 replicates comparing WT versus sec-5 mutants."

The article does not call these values imputed, simulated or random. Supplementary Data 2 (`mmc2.xlsx`, Skyline PRM ratios) does, in cell A1 of its sheet "Plotted using R": "For R scatterplot, Ratios (L/H) values over 54.99 from skyline output are imputed with values from a normal distribution around 100 with a range of 20 (100 +- 20)". It is the only statement of this kind we found.

## Finding

Every cell above 54.99 in the two ratio columns is reproduced, **113 of 113**, by R's default generator with seed 10:

```r
set.seed(10)
g <- 100 + 20 * rnorm(113)
# one draw per sheet row, in four row blocks (0-based positions in g):
#   F1 rows  2-56 take g[0..54]      F1 rows 57-73 take g[0..16]
#   F2 rows  2-59 take g[55..112]    F2 rows 60-73 take g[55..68]
# the draw is printed (as signif(g, 10)) where the ratio is above 54.99
```

- **Distribution.** The draws are normal with mean 100 and SD 20, the numbers Data 2 gives for its imputation. The printed values run from 57.6 to 144.4.
- **Stream positions.** F1 uses draws 0-54 and F2 draws 55-112, straight after: one `rnorm(113)` vector. Each column's second row block restarts at the head of its draws, so 9 F1 values and 8 F2 values are printed twice (item 3).
- **Split at 54.99.** All 113 cells above 54.99 are draws; none of the 31 at or below it is (largest 53.2).
- **Row alignment.** A draw is taken for every row, whether or not it is printed.

Run `python replay.py` (NumPy only) or `Rscript replay.R` (base R). Either exits non-zero on any mismatch; `replay.py` also writes `compare.csv`. The last line of `replay.py` is:

    113 of 113 cells above 54.99 reproduced by set.seed(10); 100 + 20 * rnorm(), to 10 significant digits.

## Published vs generated values

Generated values are shown at the printed 10 significant digits; a dash marks a cell at or below 54.99 (not claimed). `compare.csv` has all 72 rows with the exact values.

<table>
<tr><th rowspan="2">Sheet row</th><th rowspan="2">Acc..</th><th colspan="2">Median.L.H.Int.F1</th><th colspan="2">Median.L.H.Int.F2</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>2</td><td>AT1G01320.1</td><td>22.6</td><td>&mdash;</td><td>4.85</td><td>&mdash;</td></tr>
<tr><td>3</td><td>AT1G02080.1</td><td>96.31494916</td><td>96.31494916</td><td>40.7</td><td>&mdash;</td></tr>
<tr><td>4</td><td>AT1G21630.1</td><td>72.573389</td><td>72.573389</td><td>110.6579398</td><td>110.6579398</td></tr>
<tr><td>5</td><td>AT1G24300.1</td><td>88.01664568</td><td>88.01664568</td><td>87.08211493</td><td>87.08211493</td></tr>
<tr><td>56</td><td>AT5G12120.1</td><td>110.1163853</td><td>110.1163853</td><td>122.5590723</td><td>122.5590723</td></tr>
<tr><td>57</td><td>AT5G18230.1</td><td>100.3749234</td><td>100.3749234</td><td>18.2</td><td>&mdash;</td></tr>
<tr><td>58</td><td>AT5G18230.1</td><td>96.31494916</td><td>96.31494916</td><td>122.5773645</td><td>122.5773645</td></tr>
<tr><td>60</td><td>AT5G22040.1</td><td>88.01664568</td><td>88.01664568</td><td>52.98</td><td>&mdash;</td></tr>
<tr><td>73</td><td>AT5G66100.1</td><td>80.90112288</td><td>80.90112288</td><td>111.2548953</td><td>111.2548953</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **A clean split.** The 113 cells above 54.99 have 8 to 10 digits (F1 57.62 to 142.76, F2 66.84 to 144.41). The 31 cells at or below it have one or two decimals (F1 5.2 to 48.7, F2 3.44 to 53.2). The 30 control ratios have at most four decimals and none is a draw.
2. **Exact to the last digit.** 113 of 113 equal the generator's value at 10 significant digits; the largest difference is 4.8e-08.
3. **Repeated values.** F1 has 9 values that appear in two peptides' rows and F2 has 8, each at the same draw in both row blocks. For example 96.31494916 is the F1 ratio of AT1G02080.1 NPGIPTSSSTSTGFVRPAR (row 3) and of AT5G18230.1 KPPSSVADTPLR (row 58), and 87.08211493 is the F2 ratio of rows 5 and 63. Independent measurements would not be expected to agree to ten digits.
4. **Quoted values.** Fig. 2C and the Results give ECT2 (AT3G13460.1, YSDVQRPVSGSGVASSYSK) as "F1, L/H = 156; F2, L/H = 199". Its row 30 holds 97.96477988 and 114.3320167, both draws, and no cell of the sheet exceeds 144.41. Fig. 2B and the Results give TUB2 as "F1, L/H =1.09; F2, L/H = 1.07", while TUB2's row 88 (AT5G62690.1 EILHIQGGQCGNQIGAK, a control) holds 1.023 and 1.035. The pair 1.09 and 1.07 is on row 86, AT5G09810.1 VAPEEHPVLLTEAPLNPK.
5. **Counts in the Results.** The sheet has 72 O-GlcNAc rows and 57 distinct accessions (56 without the isoform number), and 13 control proteins (TUB2 and 12 others), as the Results say.
6. **Fig. 2D is plotted from the sheet.** `extract_fig2d.py` reads the figure's circles from the PDF. On log axes, each of the 72 orange points lies within 0.006 pt of one O-GlcNAc row's (F1, F2) pair and each of the 15 blue points within 0.008 pt of one control row's. Of the 72 O-GlcNAc points, 67 have a draw as at least one coordinate and 46 as both.
7. **Data 2.** In "Plotted using R", 192 of 285 `RatioLightToHeavy.x` values are above 54.99; none has four or fewer decimals, and they average 100.2.

## Technical notes

- R scrambles the seed with 50 steps of `69069 * s + 1`, then 625 more to fill the Mersenne Twister state; `rnorm()` uses inversion (`u = floor(2^27 * u1) + u2`, then `qnorm(u / 2^27)`). `replay.py` does this with NumPy's raw MT19937 words and Wichura's AS241 `qnorm`.
- The screen found 32 of the 113 cells (`r_mt:normal:even`, seed 10); the other 81 were found here by following the stream along the sheet's rows.
- `screen/` holds the `rngdetect screen` output for the unclaimed cells (the 31 small cells and the control ratios) and for the values above 54.99 in Data 2's "Plotted using R" sheet; all are clean.

## Not explained

- **The 31 small cells.** No generator in the screen reproduces them (`screen/`). The rule in Data 2 suggests they are measured ratios, but Data 1 does not say so.
- **The values behind the draws.** The sheet does not hold the ratios the 113 draws stand for. The ECT2 values in Fig. 2C (156, 199) are consistent with a ratio above 54.99 being replaced, but that is one example.
- **Whether Data 1 was built like Data 2.** Data 2's sentence concerns Skyline ratios for an R scatter plot; Data 1 holds DDA (SILIA-MS1) ratios. The rule fits exactly, but nothing we found says it was applied to Data 1.
- **Data 2's own draws.** The 192 values above 54.99 in Data 2's plotting sheet are not reproduced by the screen. They may use another seed or an unseeded generator.
- **Row blocks and TUB2.** Why F1 restarts its draws at row 57 and F2 at row 60 is not explained. TUB2's quoted 1.09 / 1.07 differ from its row; Fig. 2B shows one spectrum and the sheet lists medians, which could explain it (not checked).

## Open checks

- The bioRxiv preprint (doi:10.1101/2023.09.16.558074) might carry an earlier Data 1; its server answered HTTP 429 to a script, so it was not retrieved.
- Compare the draw-valued cells with raw ratios in Data 2's Skyline output or the PRIDE datasets (PXD044668 and the others named in the article), if the same peptides are there.
- Whether the "Median.L.H.Int" cells above 54.99 are meant as measurements, and whether the Fig. 2D sentence in the Results was meant to include them, is a question for the authors; no one has been contacted.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the values entered the paper. The paper's own Data 2 describes an imputation of this kind for a plot; whether Data 1's columns were meant to carry it is the open question.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper
presents as data or results exactly from a standard random-number generator with a well-known
seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors
probably used that language), so you do not need to trust any detection tool: run them and
compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and
this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
cell it reports as reproduced equals the published value, and any published cell that does
not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's
output. It does not show how they got there. There can be innocent explanations, such as a
placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
anonymisation. The sections above state what the paper says about the values and what is
still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | , column 'Median.L.H.Int.F2' | — (R's generator) | R: `set.seed(10)`, then `rnorm(92, 100, 20)` | 80–91 | 12 of 12 |
| F1B2 | , column 'Median.L.H.Int.F2' | — (R's generator) | R: `set.seed(10)`, then `rnorm(69, 100, 20)` | 58–68 | 11 of 11 |
| F1B3 | , column 'Median.L.H.Int.F1' | — (R's generator) | R: `set.seed(10)`, then `rnorm(17, 100, 20)` | 8–16 | 9 of 9 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `supplementary_data_1.csv` | the published values: Supplementary Data 1 (`mmc1.csv`) as published, with the paper's column names |
| `replay.py` | regenerates the values with NumPy and compares every cell above 54.99; exits non-zero on any mismatch |
| `replay.R` | the same recipe in base R |
| `checks.py` | consistency checks: the split at 54.99, repeated draws, quoted values, Fig. 2D, Data 2 |
| `extract_fig2d.py`, `fig2d_points.csv` | the positions of the circles in Fig. 2D, read from the article PDF |
| `compare.csv` | published value, generated value (the generator's exact output) and diff (published - generated) for the 72 O-GlcNAc rows, written by `replay.py` |
| `screen/` | `rngdetect screen` output for the cells that were not claimed |
| `sources/` | the article PDF and XML and Supplementary Data 1-8 from the PMC Open Access bucket; not committed (see `.gitignore`) |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding and additional information). "This work was funded by the National Institutes of Health grants R01GM135706 and S10OD030441 to S.-L. X. and by the Carnegie Endowment Fund to the Carnegie Mass Spectrometry Facility. The content is solely the responsibility of the authors and does not necessarily represent the official views of the National Institutes of Health."

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.
