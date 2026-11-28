# Guide to the analysis

This guide is written for thesis examiners and other readers who want to follow what the scripts do, in what order, and why. It goes through the two analyses step by step. For every script it gives what goes in, what is done to the data and with which method, what comes out, and where the result appears in the thesis.

You don't need to run the code to follow this guide. To rerun it, see `README.md`. The data belong to WWF-Pakistan and are not in this repository.

---

## 1. The two datasets and how they relate

| | Observer data | Laboratory data |
|---|---|---|
| **Source** | Crew-based observer programme on tuna gillnet vessels | Fish sampled at Karachi Fish Harbour |
| **Period** | August 2012 – May 2018 | 3 September 2025 – 20 May 2026 |
| **Unit of record** | One record per species per fishing operation: number of fish (`TN_Count`), their total weight (`TW_kg`), and lengths of up to three fish sampled at random (`Length_1_cm` to `Length_3_cm`) | One record per fish: straight and curved fork length, girth, height, weight, sex, maturity stage, gonad weight and length |
| **Length type** | **Curved** fork length (CFL): flexible tape laid over the body | Both straight (SFL) and curved (CFL) fork length |
| **Weights** | Recorded per catch, mostly rounded to whole kilograms | Each fish weighed individually (0.01 kg) |
| **Used for** | Size composition, variation in time and space, growth, mortality, exploitation, length-based indicators | Relationships measured on the same fish only (length conversion, length–weight, condition, reproduction) |
| **Scripts** | `observer/00` – `observer/12` | `lab/L01` – `lab/L06` |

**Why the lab data are never used for length frequency.** Laboratory sampling deliberately targeted the smallest landed fish (about 38–97 cm SFL). The lab size distribution therefore doesn't represent the catch. It is used only where each fish carries its own measurements (length with weight, straight length with curved length, length with maturity).

**The only link between the two analyses** is lab script L05. It applies the lab length–weight relationship to the observer lengths to check the recorded observer weights. It is a cross-check only: it changes none of the observer length, growth, mortality or indicator results. The lab length conversion (SFL from CFL) is also used to convert published straight-length values to curved length for the observer analysis (Section 2).

```mermaid
flowchart TD
    subgraph OBS["Observer analysis (2012–2018)"]
        O0["00 Check map layers"] --> O1["01 Clean and quality-check"]
        O1 --> O2["02 Observer coverage"]
        O1 --> O3["03 Fishing-method check"]
        O1 --> O4["04 Length frequency"]
        O4 --> O5["05 Tests: time and place"]
        O4 --> O6["06 Spatial maps"]
        O1 --> O7["07 Growth (ELEFAN)"]
        O1 --> O8["08 Length–weight and weight check"]
        O7 --> O9["09 Catch curve: Z, M, F, E"]
        PUB["Published growth<br/>(Kaymaram et al. 2014)"] --> O9
        PUB --> O10["10 Froese indicators"]
        O7 --> O10
        O9 --> O11["11 Comparison with literature"]
        O10 --> O11
        O8 --> O11
        O11 --> O12["12 Chapter 4 summary"]
        O2 --> O12
        O3 --> O12
        O5 --> O12
        O6 --> O12
    end
    subgraph LAB["Laboratory analysis (2025–2026)"]
        L1["L01 Clean and quality-check"] --> L2["L02 Morphometrics<br/>(SFL–CFL, girth, height)"]
        L1 --> L3["L03 Length–weight and condition"]
        L1 --> L4["L04 Sex ratio, maturity, GSI, L50"]
        L2 --> L5["L05 Compare with published<br/>and observer weights"]
        L3 --> L5
        L5 --> L6["L06 Lab summary"]
        L4 --> L6
    end
    L2 -. "SFL = 0.781 + 0.9326·CFL<br/>(converts published values)" .-> OBS
    L3 -. "lab length–weight on CFL" .-> O8
    O1 -. "cleaned observer records" .-> L5
```

---

## 2. Conventions used throughout

- **Length type.** Observer lengths are analysed as recorded (curved fork length). Published values based on straight fork length (L∞, L50, Hampton's size classes) are converted to curved length with the lab equation **SFL = 0.781 + 0.9326·CFL** (n = 1,894 fish, r² = 0.997, valid for CFL 40.0–102.5 cm). Where a value lies beyond that range (e.g. L∞), it is an extrapolation, and the scripts say so. When this study is compared with published studies (script 11), the conversion runs the other way, so everything is compared in straight fork length.
- **Seasons.**
  - *Fishing season* = August to May. June and July are the closed season and records from those months are removed.
  - *Monsoon seasons*: NE monsoon (Dec–Feb), spring inter-monsoon (Mar–May), SW monsoon (Aug–Sep only, because Jun–Jul is closed), autumn inter-monsoon (Oct–Nov).
- **Vessels.** The analysis is restricted to a list of 34 vessels over the same period. Thirty of them were active between August 2012 and May 2018; the other four have records only after May 2018. Registration numbers are held in a local file that is not published.
- **Units.** Weights are in kilograms. Seasonal growth uses decimal years.
- **Statistics.** α = 0.05. Non-parametric tests are used where length distributions are not normal (Shapiro–Wilk). Every test is reported with an effect size (ε², r, Cohen's w, Cramér's V, partial η²), so that small but "significant" differences in large samples can be judged.
- **Software.** Python only: pandas, NumPy, SciPy, Matplotlib, openpyxl, with GeoPandas for maps. ELEFAN is implemented in Python in this repository (`observer/elefan_py.py`), so no R is needed.
- **Settings in one place.** Every constant (paths, length limits, L50, growth parameters, conversion equation, published values) is in `observer/cbop_config.py` and `lab/lab_config.py`. No setting is hidden inside an analysis script.

---

## 3. Observer analysis, step by step

Run in order from `00` to `12`. Each script reads the cleaned data written by script 01, plus the outputs of earlier scripts where noted. It writes tables (CSV) and figures (PNG) to the output folder. Table and figure codes (e.g. `QC_05`, `G_F05`) are the file-name prefixes.

### Group A – Data and quality (thesis Sections 3.2, 3.5 and 4.1)

#### 00 – Check map layers
- **Why:** the maps and the maritime-zone classification depend on Marine Regions shapefiles. This script confirms that each layer is found, read and drawn correctly before anything else uses it.
- **Output:** `QC_layers_inventory`, maps `M00a`, `M00b`.

#### 01 – Clean the data and assess its quality
This is the foundation of the observer analysis. Its main output is the cleaned record table that every later script uses.

1. **Dates and period.** Dates are parsed, and unparseable dates are counted and removed. Records are kept from August 2012 to May 2018, and records from the closed season (June–July) are removed (`QC_00`).
2. **Vessels.** Registration numbers are standardised (e.g. `bfd 12345` → `BFD-12345`), and records are kept for the listed vessels only. Listed vessels with no records, and near-spellings that might be the same boat, are reported (`QC_08c`, `QC_08d`).
3. **Duplicates.** Exact duplicate rows are removed (`QC_01b`). Yellowfin catch records repeated identically on another trip are listed for checking against the original sheets (`QC_03`).
4. **Trips and fishing days.** The data have no trip number, so a trip is derived from vessel + estimated departure date (`Fishing_Date − Fishing_Day + 1`). A fishing day is a vessel × date with fishing activity, counted from **all** species, so effort isn't understated.
5. **GPS positions.** Positions are written as `DD.MM.mmm` (degrees, minutes, thousandths of a minute) and converted to decimal degrees. Minutes of 60 or more are rejected. The net-setting position is used, or the hauling position when the setting position is invalid. Ambiguous one-dot values are resolved against the other position, then against the vessel-day and trip medians. Values that still can't be resolved are kept but flagged (`flag_pos_uncertain`), and every spatial test is repeated without them (sensitivity). Tables: `QC_02`–`QC_02h`.
6. **Maritime zone and coastal sector.** Each position is assigned to internal waters, 0–12 nm, 12–24 nm, the EEZ (24–200 nm), the extended continental shelf, or the high seas (Marine Regions layers). It is also assigned to Sindh or Balochistan by longitude east or west of the Hub River mouth (`QC_02f`).
7. **Yellowfin selection.** Records are selected by species and local names.
8. **Lengths to one row per fish.** The three length columns (`Length_1_cm` – `Length_3_cm`) are turned into one row per measured fish, and blank columns are skipped. **All three lengths are used** in every length-based analysis. Lengths outside 20–200 cm are removed (`QC_01c`). Each fish carries a weight of `TN_Count ÷ number measured`, used to raise the sample to the catch in the sensitivity runs.
9. **Recording quality.** The scripts check digit preference (share of lengths ending in 0 or 5, against an expected 20%; binomial and chi-square tests, `QC_05`), the order in which lengths were written (`QC_06`), completeness by fishing season (`QC_04`), and mean weight per fish (`TW_kg ÷ TN_Count`, `QC_07`).
- **Main outputs:** cleaned yellowfin records (one row per record) and lengths (one row per fish), both saved for later scripts; record counts kept at each step (`QC_01`).

#### 02 – Observer coverage
- **Why:** the thesis has to show how much of the fishery the observers covered, and when.
- **What:** using all species, the script counts vessels, trips, fishing days, sets and sea days by fishing season, calendar year, month, vessel, maritime zone and province. It also describes net size and trip length.
- **Output:** tables `E01`–`E10`; figures `F11`–`F13`; maps `M05`–`M07`.

#### 03 – Fishing-method check
- **Why:** the data mix fishing methods. If methods catch different sizes, pooled length frequencies would mix different catches, and a change in the method mix over time could look like a trend in fish size.
- **What:** the script compares size between methods (Kruskal–Wallis with Dunn post-hoc tests, Mann–Whitney, Kolmogorov–Smirnov) and tests whether the method mix changed between seasons (chi-square). A written decision rule follows: report results by method only if sizes differ significantly **and** medians differ by at least one length class.
- **Output:** `M00` (recommendation), `M01`–`M03` (`M05` trend within the main method, when the mix changed); figures `F15`, `F16`. One method makes up almost all records, so pooled analysis is justified.

### Group B – Size, time and place (thesis Sections 3.6.1, 3.6.2, 4.2 and 4.3)

#### 04 – Length frequency
- **What:** descriptive statistics (mean, SD, median, percentiles, range); length-frequency histograms in 5 cm classes, overall and by season, month and province; share of fish below length at maturity (L50); Bhattacharya modal decomposition to identify length modes. Results are given both unweighted (main) and raised by `TN_Count` (sensitivity).
- **Output:** tables `T01`–`T06`, `T13`; figures `F01`–`F05`, `F14`.

#### 05 – Statistical tests in time and space
- **What:** a Shapiro–Wilk normality test, then:
  - Kruskal–Wallis tests with Dunn post-hoc comparisons (Bonferroni-adjusted) among fishing seasons, monsoon seasons, months and maritime zones;
  - Mann–Whitney U and two-sample Kolmogorov–Smirnov tests between Sindh and Balochistan;
  - Spearman correlation for a trend in size across fishing seasons.
- **Robustness:** fish from the same net set are not independent, so the tests are repeated on set means. They are also repeated without uncertain GPS positions (`T07b`).
- **Output:** tables `T07`–`T09` (`T07b` without uncertain positions); figures `F06`–`F09`.

#### 06 – Spatial maps
- **What:** maps of fishing positions coloured by size class; record counts, mean length and share of juveniles per 0.5° grid cell (hotspots); length by maritime zone. The hotspot ranking is repeated without uncertain positions and compared by Spearman correlation (`T10b`, `T10c`, `T12b`).
- **Output:** maps `M01`–`M04`, `M02b`; tables `T10`–`T10c`, `T12`, `T12b`.

### Group C – Population parameters (thesis Sections 3.6.3–3.6.6 and 4.4–4.7)

#### 07 – Growth (von Bertalanffy, by ELEFAN)
- **Why:** to estimate L∞ and K from the monthly length frequencies, the standard approach for data-limited tropical fisheries.
- **How:** ELEFAN (Pauly and David 1981), written in Python following TropFishR (Mildenberger et al. 2017):
  1. The monthly length frequencies are restructured with a moving average.
  2. Growth curves are scored by the goodness-of-fit index Rn.
  3. The best L∞, K and starting point are found by differential-evolution search.
  4. Months with fewer than 30 measured fish are excluded (`G10`).
- **Runs:**
  - A: L∞ and K both estimated.
  - B: seasonally oscillating growth.
  - C: months pooled over the years.
  - D: L∞ fixed at an Oman Sea value (177 cm SFL = 189 cm CFL), K estimated.
  - E, F and L: by season, year, vessel and location (these are indicative).
- **Checks on reliability:** a K-scan (Rn against K, `G_F05`), bootstrap 95% confidence intervals with fish resampled within months (`G_F06`), leave-one-vessel-out jackknife (`G_F09`), the Rn surface over L∞ × K (`G_F07`), and sensitivity to class width × moving-average span (`G_F08`).
- **Result and decision:** K isn't identifiable from these data. It jumps between separate Rn peaks depending on L∞, and its bootstrap and jackknife ranges are very wide. The ELEFAN results are therefore reported as exploratory, and **mortality and indicators (09, 10) use published Oman Sea growth instead** (next steps).
- **Output:** `G00`–`G10`; figures `G_F01`–`G_F09`.

#### 08 – Length–weight relationship and weight cross-check
- **Why:** the observer data hold catch weights, so the script checks (a) what length–weight relationship they imply and (b) whether the recorded weights are consistent with the fish lengths.
- **Observer length–weight relationship:**
  - fitted as log W = log a + b log L on single-fish records;
  - outliers removed where the studentised residual exceeds 3;
  - t-test of b = 3, with a Theil–Sen robust check;
  - repeated on fully measured records;
  - ANCOVA by season and province; Fulton's K and relative condition Kn.
  
  Because 99.8% of weights are whole kilograms and most are multiples of 5 kg (`W08`), the low exponent (b ≈ 2.3) is reported as a **data-quality result, not as biology**.
- **Weight cross-check:**
  - For each record, recorded mean weight (`TW_kg ÷ TN_Count`) is compared with the weight predicted from that record's measured lengths.
  - The prediction uses the independent **laboratory** length–weight relationship on curved length (main) and Kaymaram et al. (2014) on converted straight length (secondary).
  - Results are split by season, record size, vessel and whether all fish lie inside the lab length range (`W05`–`W05e`).
  - Table `W05f` uses exactly the same record rules as lab script L05, so the two analyses can be checked against each other.
  - Records with more lengths written than fish counted are listed (`W05g`).
- **Output:** `W01`–`W08`; figures `W_F01`–`W_F03`.

#### 09 – Mortality and exploitation (length-converted catch curve)
- **How:**
  1. Lengths are converted to relative age with the growth curve: t = −(1/K) ln(1 − L/L∞).
  2. ln(N/Δt) is regressed on age over the descending (fully selected) part of the curve. Total mortality Z = minus the slope, with a 95% confidence interval.
  3. Natural mortality M comes from Then et al. (2015): M = 4.118 K^0.73 L∞^−0.33. Hampton (2000) size-specific M is used as an alternative.
  4. Fishing mortality F = Z − M, and exploitation rate E = F/Z (E > 0.5 suggests over-exploitation; Gulland 1971).
  5. Probability of capture comes from the ascending part of the curve (length at 50% capture).
- **Growth used:** Kaymaram et al. (2014) (L∞ 183.3 cm SFL = 195.7 cm CFL, K 0.45) as the main run. Hashemi et al. (2020) and ELEFAN run D are sensitivity runs.
- **Other sensitivity runs:** by fishing season; class width (2, 3, 5 cm); start point of the regression (±1 class); catch-raised weights.
- **Caveat stated in the outputs:** gillnet selectivity is dome-shaped, which tends to over-estimate Z, F and E.
- **Output:** `H01`–`H03`; figures `H_F01`–`H_F03`.

#### 10 – Length-based indicators (Froese 2004)
- **What:**
  - Pmat = % of fish at or above length at maturity;
  - Popt = % within ±10% of optimum length, where Lopt = L∞·3/(3 + M/K);
  - Pmega = % larger than 1.1·Lopt.
- **Settings:** L50 = 100 cm SFL (106.4 cm CFL) in the main run, with 75 cm SFL (79.6 cm CFL) as sensitivity. The same growth as script 09; table `T11c` repeats the indicators with the other growth options.
- **Output:** `T11`, `T11b`, `T11c`; figures `F10`, `F10b`.

### Group D – Discussion and summary (thesis Chapters 4 and 5)

#### 11 – Comparison with published studies
- **What:** this study is compared with published yellowfin studies from the Oman Sea, India and Indonesia. Each published value was checked against the original paper, and values a paper does not report are left empty rather than estimated. Comparisons are made in straight fork length (this study's values converted).
- **Figures:**
  - auximetric plot (log K against log L∞ with φ′ lines; Pauly and Munro 1984);
  - growth curves;
  - mortality and exploitation;
  - length–weight exponent b, showing the lab (biological) and observer (data-quality) values separately.
- **Output:** `L01`, `L02`; figures `L_F01`–`L_F04`.

#### 12 – Chapter 4 summary
- **What:** one workbook (`Chapter4_summary.xlsx`) collecting the results of scripts 01–11. It has four sheets: data quality, coverage, key results by thesis section, and a guide showing which table or figure answers which thesis objective. Anything not yet run is marked "not available".

---

## 4. Laboratory analysis, step by step

Run `L01` to `L06` in order. Outputs go to `Tables/`, `Figures/` and `Data/` in the lab output folder. Each workbook has a `KEY` sheet with its headline numbers.

#### L01 – Clean the data and assess its quality
- Lists every column and states which are used and which are ignored (muscle vials, otoliths, tissue status, stomach and photograph columns belong to other studies).
- Keeps yellowfin only. Small yellowfin were separated from bigeye in the field by the liver check.
- Checks:
  - dates inside the sampling period, and the quarter matching the date;
  - duplicate sample numbers;
  - plausible ranges (out-of-range values set to missing);
  - curved length at least as long as straight length;
  - girth and height outliers (robust z-score);
  - weight plausible for length;
  - digit preference;
  - daily total weight against the sum of individual weights.
- Gonad weights below 0.05 g are treated as not measured. Fish recorded as mature below 70 cm SFL are listed for re-checking against the datasheets and gonad photographs.
- **Output:** cleaned table used by L02–L06; `L01_lab_QC.xlsx`; figures.

#### L02 – Morphometric relationships
- Regresses curved on straight fork length and straight on curved, with 95% confidence intervals and a test of slope = 1. Describes their agreement by the mean difference, a paired t-test and Bland–Altman 95% limits of agreement (Bland and Altman 1986).
- The equation **SFL = a + b·CFL** from this script is the conversion used throughout the observer analysis.
- Also regresses girth and body height on straight length.
- **Output:** `L02_lab_morphometrics.xlsx`; figures with confidence and prediction bands.

#### L03 – Length–weight relationship and condition
- This is the **biological** length–weight relationship, because every fish was weighed individually.
- **Fitting:** log W = log a + b log L by least squares, with outliers removed (studentised residual > 3) and the model refitted (Froese 2006).
- **Tests:** a t-test of b = 3 (isometric growth, hypothesis H₀₄), with a Theil–Sen robust slope as a check. The relationship is fitted on both straight and curved length; the curved-length version is the one applied to observer lengths.
- **ANCOVA** by sex and by season: slopes are tested first, then intercepts. Sexes are pooled if they don't differ.
- **Condition:** Fulton's K and relative condition Kn (Le Cren 1951) by month, season and sex (Kruskal–Wallis with Dunn post-hoc tests, Mann–Whitney).
- **Output:** `L03_lab_length_weight.xlsx`; figures.

#### L04 – Reproduction
- **Sex ratio** against 1:1 (chi-square and exact binomial test), overall and by month, season and 5 cm length class.
- **Maturity stages** follow the macroscopic scale of Diaha et al. (2015), with stage 3 or above counted as mature.
- **Gonadosomatic index** (GSI = gonad weight / body weight × 100) and a gonad length index, by month, season and sex.
- **Length at 50% maturity (L50)** by logistic regression with a bootstrap 95% confidence interval. It is fitted only when at least 10 mature and 10 immature fish are available. It is indicative only, because sampling targeted small fish, and it is compared with the histological estimates of Zudaire et al. (2013).
- **Output:** `L04_lab_reproduction.xlsx`; figures.

#### L05 – Comparison with published relationships and observer weights
1. The lab exponent b is compared with published exponents (t-tests), and the script shows how far each published curve departs from the lab curve across the lab length range.
2. The lab b is compared with the observer b (z-test).
3. The observer weight cross-check is repeated with the lab relationship on curved length, applied directly to the curved observer lengths. It is done for all records and for fully measured records with every fish inside the lab length range. These numbers should agree with observer table `W05f`, and they do.
- **Output:** `L05_lab_vs_observer.xlsx`; figures.

#### L06 – Laboratory summary
- Collects the `KEY` sheets of L01–L05 into `Lab_summary.xlsx`, draws a four-panel overview figure, and writes `Lab_thesis_tables.xlsx`: the numbered Chapter 4 laboratory tables, with suggested figure captions.

---

## 5. Where each thesis section comes from

| Thesis section | Observer scripts and outputs | Laboratory scripts and outputs |
|---|---|---|
| 3.2 Study area, coverage | 02 (`E01`–`E10`, `F11`–`F13`) | L01 (samples per month) |
| 3.5 Data processing and quality | 00, 01 (`QC_*`), 03 (`M00`–`M05`), 08 (`W05`–`W08`) | L01 (`L01_lab_QC.xlsx`) |
| 3.6.1 / 4.2 Length frequency | 04 (`T01`–`T06`, `T13`, `F01`–`F05`, `F14`) | — (not used for length frequency) |
| 3.6.2 / 4.3 Time and space | 05 (`T07`–`T09`), 06 (`M01`–`M04`, `T10`, `T12`) | — |
| 3.6.3 / 4.4 Growth | 07 (`G00`–`G10`, `G_F01`–`G_F09`) | — |
| 3.6.4 / 4.5 Length–weight, condition | 08 (`W01`–`W08`) | L02, L03 (Tables L2–L6) |
| 3.6.5 / 4.6 Mortality, exploitation | 09 (`H01`–`H03`) | — |
| 3.6.6 / 4.7 Length-based indicators | 10 (`T11`–`T11c`) | L04 (L50 supports the choice of L50) |
| 3.6.7 / 4.x Laboratory biology | — | L01–L06 (Tables L1–L12) |
| Chapter 5 Discussion | 11 (`L01`, `L02`, `L_F01`–`L_F04`) | L05 (Tables L11–L12) |
| Summaries | 12 (`Chapter4_summary.xlsx`) | L06 (`Lab_summary.xlsx`, `Lab_thesis_tables.xlsx`) |

---

## 6. Main analytical decisions and the reasons for them

| Decision | Reason | Where tested |
|---|---|---|
| Observer lengths kept as curved fork length; published straight values converted | Converting thousands of observer lengths would add error; converting a few reference values is cleaner | Lab L02 gives the conversion; observer 11 converts back for comparison |
| All three recorded lengths used, unweighted as the main analysis | The three fish were sampled at random from the catch; raising by `TN_Count` gives a few large catches too much influence | Raised (`TN_Count`) runs in 04, 07, 09 |
| Fishing methods pooled | One method makes up almost all records, and sizes don't differ meaningfully | Script 03 decision rule |
| Uncertain GPS positions kept but flagged | Dropping them would lose data; flagging allows a sensitivity test | Spatial tests and hotspots repeated without them (05, 06) |
| ELEFAN growth treated as exploratory | K is not identifiable: it jumps between Rn peaks and its bootstrap and jackknife ranges are very wide | K-scan, bootstrap, jackknife (07) |
| Mortality and indicators use published Oman Sea growth | Same region and gear; avoids building results on an unidentifiable K | Hashemi et al. (2020) and ELEFAN run D as sensitivity (09, 10) |
| Observer length–weight exponent treated as a data-quality result | Weights are rounded to whole kilograms and multiples of 5 kg | `W08`; independent lab relationship (L03) and cross-check (08, L05) |
| Lab data used only for same-fish relationships | Sampling targeted small fish, so its size distribution is biased | Stated in every lab script and figure title |
| Laboratory L50 treated as indicative | It lies near the top of the sampled length range | Compared with Zudaire et al. (2013) |

---

## 7. Limitations the reader should keep in mind

- **Representativeness.** Observer coverage varied between seasons (few vessels in 2012/13–2014/15), so early seasons rest on fewer trips.
- **Length recording.** There is clear digit preference for lengths ending in 0 or 5. This mainly affects fine length classes, which is why 5 cm classes are used and 2–3 cm ELEFAN runs are labelled unreliable.
- **Weights.** Recorded catch weights are rounded and less precise for large catches, so they are not used for biology.
- **Selectivity.** Gillnets select a band of sizes (dome-shaped selectivity), so very large fish are under-represented. This biases the catch curve (Z, F and E likely over-estimated) and limits what the length frequencies can say about L∞ and K.
- **Growth model.** Tagging and otolith studies show two-stanza growth in Indian Ocean yellowfin. A single von Bertalanffy curve is an approximation.
- **Time gap.** The laboratory sampling (2025–2026) took place years after the observer period (2012–2018). Lab relationships are assumed to apply to the earlier fish, which is reasonable for length conversion and length–weight but is stated as an assumption.

---

## 8. Reproducibility

- Every script prints what it removed and why, and writes the removed or flagged records to a table, so each step can be traced back to the original rows (`row_id`).
- All settings are in the two config files and are copied into the summary workbooks (`Settings` sheets).
- Random steps (bootstrap, differential evolution) use fixed seeds. Script 07 also checks stability across five seeds.
- The scripts were run end to end on the real data and on synthetic test data before release.
