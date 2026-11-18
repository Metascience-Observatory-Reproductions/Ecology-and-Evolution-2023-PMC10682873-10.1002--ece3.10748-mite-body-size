# Reproducing data in "Parental exposure to heat waves improves offspring reproductive investment in Tetranychus urticae (Acari: Tetranychidae), but not in its predator, Phytoseiulus persimilis (Acari: Phytoseiidae)" with a random number generator

**Summary**

- 58 of the 155 predator (*Phytoseiulus persimilis*) body-size values in the supplementary
  workbook (Data S1, sheet `EscaperSurvival`, column `FemaleSize`) equal the output of R's
  `set.seed(123)` followed by `rnorm(20, 1030, 30)` and `rnorm(38, 1000, 30)`, rounded to 4 decimals.
- The 58 values are 20 cells of one treatment group (replicates 21-40) and the whole of another
  (38 replicates). All other `FemaleSize` values are printed with at most 2 decimals; these 58 have 4.
- The paper presents `FemaleSize` as the measured "perimeter of the idiosoma" ("in µm") and
  analyses it as body size. It does not say that any of these values were simulated.
- The paper's own predator mean for offspring heat wave "extreme" (1013.42 µm) is only obtained
  with these 58 values included (`checks.py`, item 4).

## Paper

Thomas Tscholl, Gösta Nachman, Bernhard Spangl, Ida Scalmani, Andreas Walzer. "Parental exposure
to heat waves improves offspring reproductive investment in *Tetranychus urticae* (Acari:
Tetranychidae), but not in its predator, *Phytoseiulus persimilis* (Acari: Phytoseiidae)."
*Ecology and Evolution* 2023; 13(11): e10748.
[doi:10.1002/ece3.10748](https://doi.org/10.1002/ece3.10748) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC10682873).

## Dataset

The Data Availability statement says: "The data are uploaded as supporting information." The
supporting information is Data S1 (`ECE3-13-e10748-s001.xlsx`), whose sheet `EscaperSurvival`
has one row per female (361 rows: 155 predators, 206 prey). Its read-me describes `FemaleSize` as
"Perimeter of the idiosoma", "in µm". `PMC10682873-mite-body-size.csv` is that sheet transcribed
with its column names, plus a `SheetRow` column (the worksheet row).

Section 2.3 (Experimental procedure): "After finishing the experimental series, the perimeter of the
female idiosoma was measured from the digital photos". Section 2.4.4: "The perimeter of the
idiosoma, measured before exposing the females to heat waves during adulthood, was used as a proxy
for body size. The total number of measured individuals (n) was 152 predators and 206 prey." The
statistics are said to be run in SAS ("All statistical analyses were conducted by means of SAS
OnDemand"). The paper does not mention R, simulation or imputation of body sizes. Treatment codes:
`ParentalTreatment` (F0) and `OffspringTreatment` (F1) are the maximum temperature, 32 (mild) or 38
(extreme) °C.

## Finding

```r
set.seed(123)
a <- rnorm(20, 1030, 30)   # Species 1, F0 = 38, F1 = 38, replicates 21-40  -> FemaleSize, 4 decimals
b <- rnorm(38, 1000, 30)   # Species 1, F0 = 32, F1 = 38, replicates 1-38   -> FemaleSize, 4 decimals
```

- **Block a** (sheet rows 22-41): 20 values, in stream order, draws 0-19, `1030 + 30 z`. 20 of 20 reproduced.
- **Block b** (sheet rows 119-156): 38 values, `1000 + 30 z`, the next 38 draws (20-57) of the same
  stream. 38 of 38 reproduced as a set of draws: 21 rows hold the draw in stream order, 17 hold a
  different draw from the same short window (see Not explained).
- Values are rounded to 4 decimals; every published value is within 5.0e-05 of the exact draw.
- The two blocks follow on from each other in one stream, as if one program drew them in order.
- The paper does not say these values were generated.

Run `python replay.py` (NumPy only; it implements R's seeding, Mersenne Twister and inversion normal).
It prints:

```
block a (rnorm(20, 1030, 30), draws 0-19): 20 of 20 reproduced, 20 in stream order
block b (rnorm(38, 1000, 30), draws 20-57): 38 of 38 reproduced, 21 in stream order, 17 displaced

58 of 58 claimed values reproduced.
```

`Rscript replay.R` gives `58 of 58 claimed values reproduced in R.`

## Published vs generated values

First and last rows of each block; the other rows are in `compare.csv` (columns `FemaleSize_published`,
`FemaleSize_generated` (exact), `FemaleSize_diff`).

<table>
<tr><th rowspan="2">Sheet row</th><th rowspan="2">Replicate</th><th colspan="2">FemaleSize</th><th rowspan="2">Draw</th></tr>
<tr><th>published</th><th>generated</th></tr>
<tr><td colspan="5"><em>Block a: Predator, F0 = 38, F1 = 38 (rnorm(20, 1030, 30))</em></td></tr>
<tr><td>22</td><td>21</td><td>1013.1857</td><td>1013.1857</td><td>0</td></tr>
<tr><td>23</td><td>22</td><td>1023.0947</td><td>1023.0947</td><td>1</td></tr>
<tr><td>24</td><td>23</td><td>1076.7612</td><td>1076.7612</td><td>2</td></tr>
<tr><td>25</td><td>24</td><td>1032.1153</td><td>1032.1153</td><td>3</td></tr>
<tr><td>40</td><td>39</td><td>1051.0407</td><td>1051.0407</td><td>18</td></tr>
<tr><td>41</td><td>40</td><td>1015.8163</td><td>1015.8163</td><td>19</td></tr>
<tr><td colspan="5"><em>Block b: Predator, F0 = 32, F1 = 38 (rnorm(38, 1000, 30), draws 20-57)</em></td></tr>
<tr><td>119</td><td>1</td><td>967.9653</td><td>967.9653</td><td>20</td></tr>
<tr><td>120</td><td>2</td><td>993.4608</td><td>993.4608</td><td>21</td></tr>
<tr><td>121</td><td>3</td><td>969.2199</td><td>969.2199</td><td>22</td></tr>
<tr><td>122</td><td>4</td><td>1037.6144</td><td>1037.6144</td><td>29</td></tr>
<tr><td>123</td><td>5</td><td>978.1333</td><td>978.1333</td><td>23</td></tr>
<tr><td>124</td><td>6</td><td>1025.1336</td><td>1025.1336</td><td>26</td></tr>
<tr><td>125</td><td>7</td><td>949.3992</td><td>949.3992</td><td>25</td></tr>
<tr><td>126</td><td>8</td><td>1004.6012</td><td>1004.6012</td><td>27</td></tr>
<tr><td>155</td><td>37</td><td>1045.4941</td><td>1045.4941</td><td>55</td></tr>
<tr><td>156</td><td>38</td><td>1017.5384</td><td>1017.5384</td><td>57</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **Printed precision.** Of 360 non-blank `FemaleSize` values, 82 have more than 2 decimals: these 58 predator
   values (all 38 of one group, 20 of the 41 of another) and 24 prey values (see Not explained).
2. **Which rows.** Block a is replicates 21-40 of the group F0 = 38, F1 = 38; replicates 1-20 and 41
   of that group have 2 decimals. Block b is every replicate of the group F0 = 32, F1 = 38.
3. **Rows displaced in block b.** The displaced draws sit inside five windows of replicates: 4-11,
   16-20, 22-24, 33-34 and 36-37; the draws of each window are a permutation of that window's rows.
4. **Means in the Results (section 3.3).** The paper gives predator body size as "1013.42
   (1006.38-1020.49) µm" (F1 extreme) and "1064.32 (1055.95-1072.69) µm" (F1 mild). The workbook gives
   n = 79, 1013.42 (1006.38-1020.47) and n = 76, 1064.32 (1055.95-1072.69). Without the 58
   reproduced rows the F1-extreme mean would be 1016.79 (n = 21).
5. **Sample size.** Section 2.4.4 gives n = 152 predators and Table 1 has 148 residual df; the
   workbook has 155 predator rows (151 df), and section 3.1 also says "155 predators". The prey agree
   (206), although one prey `FemaleSize` is blank (sheet row 176).
6. **Table 1, body size, refitted** (dummy-coded two-way model, reference F0 = F1 = 32). Prey F0 and
   F1 coefficients equal the paper's exactly (-3.0577, 11.9708) and the interaction is 66.6959
   (paper 66.5174). Predator F0 is exactly 10.4625; F1 is -58.2085 (paper -58.1789) and the
   interaction 14.2387 (paper 12.4299). The paper's predator figures do not follow from the 155 rows.
7. **Decimals.** The 18 `Food consumption` values with more than 3 decimals are all simple fractions
   (means of daily counts); none of the 24 long `FemaleSize` values is.

## Not explained

- **Order of block b.** 17 of the 38 rows hold a different draw of the same stream from the one in
  their position (see item 3). The permutation was read off the published values; nothing predicts it.
  Possible explanations include reordering of rows after the values were filled in, which this
  repository cannot test.
- **24 prey values.** `FemaleSize` for *T. urticae*, F0 = 38, F1 = 38, replicates 41-64 (sheet rows
  195-218) is printed with about 13 decimals (mean 1228.33, SD 51.39). The 2-decimal replicates 1-40 of the
  same group have mean 1214.13 (SD 69.41). The detector's ordered, sorted and trend matching against every
  generator and seed in its index found no match (`screen/prey_24_values.json`, no hits). They might come from
  a generator or transformation that is not indexed, be derived from other values, or be ordinary computed
  values; this repository cannot say which.
- **Other `FemaleSize` values.** The remaining 97 predator values (F0 = 38, F1 = 38 replicates 1-20 and 41;
  F0 = 38, F1 = 32; F0 = 32, F1 = 32) and the prey values in the other four groups, screened group by group,
  matched no generator (`screen/other_groups.json`, no hits). The two reproduced blocks were found in
  `screen/predator_blocks.json` (block a in full; block b only in part, 8 contiguous values, because of the
  displaced rows).
- **Table 1 and n.** The predator sample size and coefficients (items 5 and 6) differ from the workbook;
  this repository does not know which rows the authors analysed.

## Open checks

- Whether the authors' original measurements, or an earlier dataset from the same laboratory (for
  example the papers cited as Tscholl et al. 2022 and Walzer et al. 2022), contain the 58 body sizes.
  No earlier version was searched.
- Whether Figure 7 (box plots of body size by F0 and F1) was drawn from the workbook values.
- Whether the original measurements of the 58 rows exist (for example photo measurements in LAS X) and
  what they contain. Nothing here shows whether the values replaced missing measurements.

## Technical notes

- R's `set.seed(123)` scrambles the seed (50 steps of `69069 x + 1`), takes the next 625
  steps (the first is discarded, as R resets that slot to 624; the other 624 fill the Mersenne Twister state). `rnorm` uses
  "Inversion": for each normal, two uniforms `u1`, `u2` (32-bit word times 2^-32) give
  `qnorm((int(134217728 u1) + u2) / 134217728)`. `replay.py` does this in NumPy with an AS241
  inverse normal; `replay.R` calls R itself and agrees.
- Block a uses draws 0-19, block b draws 20-57, one normal per two uniforms (116 uniforms in all).
- `screen/` holds the detector's input (CSV) and output (JSON) for the three screens run while preparing
  this repository (in `prey_24_values.csv`, columns `a`-`d` are subsets of `full` and `rev` is reversed).

## Status

- Found with `rngdetect` version 0.1.0 (Europe PMC table screen, supplementary spreadsheet, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the
  values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | ECE3-13-e10748-s001.xlsx [EscaperSurvival], column 'FemaleSize' | — (R's generator) | R: `set.seed(123)`, then `rnorm(20, 1030, 30)` | 0–19 | 20 of 20 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | the paper, the values, the generating recipe, checks, what is not explained, status |
| `PMC10682873-mite-body-size.csv` | sheet `EscaperSurvival` of Data S1, transcribed (361 rows) |
| `replay.py` | regenerates the 58 values with NumPy (R's generator re-implemented) and compares every cell; exits non-zero on any mismatch |
| `replay.R` | the same recipe in base R |
| `checks.py` | internal-consistency checks that need no generator |
| `compare.csv` | published value, generated value (the generator's exact output) and diff (published − generated), written by `replay.py` |
| `screen/` | `rngdetect` screen input and output used for the "not reproduced" statements |
| `sources/` | the article XML and Data S1 for local reference; not committed (see `.gitignore`) |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgements). "This work is part of a project (P32474) funded by the Austrian Science Fund."

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.
