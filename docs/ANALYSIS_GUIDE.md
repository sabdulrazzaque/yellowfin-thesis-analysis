# Guide to the analysis

This guide is written for thesis examiners and other readers who want to follow what the scripts do, in what order, and why. It goes through the two analyses step by step. For every script it gives what goes in, what is done to the data and with which method, what comes out, and where the result appears in the thesis.

You don't need to run the code to follow this guide. To rerun it, see `README.md`. The data belong to WWF-Pakistan and are not in this repository.

---

## 1. The two datasets and how they relate

| | Observer data | Laboratory data |
|---|---|---|
| **Source** | Crew-based observer programme on tuna gillnet vessels | Fish sampled at Karachi Fish Harbour |
| **Period** | August 2012 – May 2018 | 3 September 2025 – 20 May 2026 |
| **Unit of record** | One record per species per fishing operation: number of fish (`TN_Count`), their total weight (`TW_kg`), and lengths of up to three fish sampled at random (`Length_1_cm` to `Length_3_cm`). Vessels set the net once a day (soak about 12 hours), so one fishing day = one set = one catch | One record per fish: straight and curved fork length, girth, height, weight, sex, maturity stage, gonad weight and length |
| **Length type** | Recorded as **curved** fork length (CFL, flexible tape over the body); **converted to straight fork length (FL)** for every analysis | Both straight (SFL) and curved (CFL) fork length |
| **Weights** | Recorded per catch, mostly rounded to whole kilograms | Each fish weighed individually (0.01 kg) |
| **Used for** | Size composition, variation in time and space, growth, mortality, exploitation, length-based indicators | Relationships measured on the same fish only (length conversion, length–weight, condition, reproduction) |
| **Scripts** | `observer/00` – `observer/13` (with `07b`) | `lab/L01` – `lab/L06` |

**Why the lab data are never used for length frequency.** Laboratory sampling deliberately targeted the smallest landed fish (about 38–97 cm SFL). The lab size distribution therefore doesn't represent the catch. It is used only where each fish carries its own measurements (length with weight, straight length with curved length, length with maturity).

**The only link between the two analyses** is lab script L05. It applies the lab length–weight relationship to the observer lengths to check the recorded observer weights. It is a cross-check only: it changes none of the observer length, growth, mortality or indicator results. The lab length conversion (FL from CFL) is used to convert every recorded observer length to straight fork length (Section 2).

```mermaid
flowchart TD
    subgraph OBS["Observer analysis (2012–2018)"]
        O0["00 Check map layers"] --> O1["01 Clean and quality-check"]
        O1 --> O2["02 Observer coverage"]
        O1 --> O3["03 Fishing-method check"]
        O1 --> O4["04 Length frequency"]
        O4 --> O5["05 Tests and length model: time and place"]
        O4 --> O6["06 Spatial maps"]
        O1 --> O7["07 Growth (ELEFAN)"]
        O7 --> O7B["07b Age of each fish, catch-at-age"]
        O7B --> O12
        O1 --> O8["08 Length–weight and weight check"]
        O7 --> O9["09 Catch curve: Z, M, F, E"]
        PUB["Published growth<br/>(Farley et al. 2023, IOTC)"] --> O9
        PUB --> O10["10 Froese indicators"]
        O7 --> O10
        O9 --> O11["11 Literature and IOTC reference points"]
        O10 --> O11
        O8 --> O11
        O11 --> O12["13 Chapter 4 summary"]
        O1 --> O12C["12 Nominal and standardised CPUE, IOTC grid maps"]
        O12C --> O12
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
    L2 -. "FL = 0.781 + 0.9326·CFL<br/>(converts every observer length)" .-> OBS
    L3 -. "lab length–weight on FL" .-> O8
    O1 -. "cleaned observer records" .-> L5
```

---

## 2. Conventions used throughout

- **Length type.** Every observer analysis, table, graph and map uses **straight fork length (FL)**, the length used by IOTC and in the published yellowfin literature. The crew measured curved fork length; script 01 converts each recorded length once with the lab equation **FL = 0.781 + 0.9326·CFL** (n = 1,894 fish, r² = 0.997, measured on fish of 40.0–102.5 cm CFL; larger fish use the equation extrapolated). The recorded values are kept (`CFL_recorded_cm`, `Length_1_cm`–`Length_3_cm`) and are used only for recording-quality checks (accepted range, digit preference, millimetre-like values). Published values (L∞, L50, growth, length–weight, Hampton's size classes) are straight FL and are used as published, with no conversion.
- **Length classes.** Crew lengths are heaped on values ending in 0 or 5 (`QC_05`). After conversion these heaps lie 4.66 cm apart, so ordinary 5 cm FL classes would hold two heaps in some classes (e.g. 80–85 cm) and create false spikes and modes. Length classes are therefore the recorded 5 cm classes converted to FL: width 5 × 0.9326 = **4.66 cm FL**, each class holding exactly the fish of one recorded 5 cm class (`class_edges`, `BIN_WIDTH` in `cbop_config.py`). Sensitivity widths (ELEFAN, catch curve) are recorded 2 and 3 cm classes converted the same way. The IOTC-format tables use the IOTC 2 cm FL classes.
- **Seasons.**
  - *Fishing season* = August to May. June and July are the closed season and records from those months are removed.
  - *Monsoon seasons*: NE monsoon (Dec–Feb), spring inter-monsoon (Mar–May), SW monsoon (Aug–Sep only, because Jun–Jul is closed), autumn inter-monsoon (Oct–Nov).
- **Vessels.** The analysis is restricted to a list of 34 vessels over the same period. Thirty of them were active between August 2012 and May 2018; the other four have records only after May 2018. Registration numbers are held in a local file that is not published.
- **Units.** Weights are in kilograms. Seasonal growth uses decimal years.
- **Catch weighting (main analysis).** Up to three yellowfin were measured at random from each catch record, whatever its size, so fish from large catches are under-represented, and large catches were of smaller fish (`W09`). The size composition of the catch is therefore estimated as **catch-at-length**: each measured fish is raised to its record's catch (`TN_Count ÷ fish measured in that record`), and the raised numbers are scaled to the total catch of each stratum (fishing season × quarter × 5° cell, as in IOTC size data). Raising is done per record because the data show up to three fish measured per record, and 43% of vessel-days have more than one yellowfin record (`QC_09`). Raising the whole day's catch from all of that day's lengths is a sensitivity run. Unweighted results (each measured fish once) are kept as the comparison, and a run with raising factors capped at the 95th percentile checks that a few huge catches don't drive the result. The setting is `WEIGHTING_MAIN` in `cbop_config.py`.
- **Length at maturity.** Main L50 = **101.7 cm FL**, functional maturity from Zudaire et al. (2022), the threshold recommended for the next IOTC yellowfin assessment. Sensitivity L50 = 75 cm FL, physiological maturity, used in the 2021 IOTC assessment. No Arabian Sea estimate exists.
- **Statistics.** α = 0.05. Non-parametric tests are used where length distributions are not normal (Shapiro–Wilk). Every test is reported with an effect size (ε², r, Cohen's w, Cramér's V, partial η²), so that small but "significant" differences in large samples can be judged.
- **Software.** Python only: pandas, NumPy, SciPy, Matplotlib, openpyxl, with GeoPandas for maps. ELEFAN is implemented in Python in this repository (`observer/elefan_py.py`), so no R is needed.
- **Settings in one place.** Every constant (paths, length limits, L50, growth parameters, conversion equation, published values) is in `observer/cbop_config.py` and `lab/lab_config.py`. No setting is hidden inside an analysis script.

---

## 3. Observer analysis, step by step

Run in order from `00` to `13`; 13, the summary, comes last. Each script reads the cleaned data written by script 01, plus the outputs of earlier scripts where noted. It writes tables (CSV) and figures (PNG) to the output folder. Table and figure codes (e.g. `QC_05`, `G_F05`) are the file-name prefixes.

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
8. **Lengths to one row per fish, converted to FL.** The three length columns (`Length_1_cm` – `Length_3_cm`) are turned into one row per measured fish, and blank columns are skipped. **All three lengths are used** in every length-based analysis. Each recorded (curved) length is converted to FL (`FL_cm`; records also get `FL_1_cm`–`FL_3_cm`). Recorded lengths outside 20–350 cm are removed (`QC_01c`). Lengths above 239 cm FL, the largest yellowfin on record, are kept but flagged (`QC_01d`).
   - **Length filter (IOTC yellowfin size standard, `LENGTH_FILTER = "IOTC"`):** IOTC keeps yellowfin size data as straight fork length in 2 cm classes, from a first class of 10 cm to a maximum size of 239 cm; in its processing, lengths below the first class go to the first class and lengths above the maximum are removed (IOTC-2020-WPDCS16-16). Script 01 applies the same rules to each fish's FL, together with the accepted recorded range `FL_MIN_RECORDED`–`FL_MAX_RECORDED`. Every removed fish and the reason are in `QC_01c`; the counts per rule in `QC_01e`. Each fish also gets its IOTC class (`iotc_class_SFL`).
   - **Length classes:** analyses use the recorded 5 cm classes expressed in FL (4.66 cm FL, `BIN_WIDTH`; see Section 2), not the IOTC 2 cm interval: the crew lengths show strong digit preference (`QC_05`: about 24% end in 0 and 13% in 5, against 10% expected), and 2 cm classes would show artificial spikes every 10 cm. The IOTC 2 cm standard classes are used where size data are reported in IOTC format: script 04 writes the length frequency in the IOTC classes on straight FL (`T05i`: overall, by fishing season and by calendar year; numbers measured and catch-weighted %), and script 12's IOTC-format size table (`C12`) uses the same classes. The catch curve repeats Z with 2 and 3 cm classes as sensitivity. Set `LENGTH_FILTER = "user"` in `cbop_config.py` to apply only the accepted range.
9. **Catch weights (record and stratum).** Each fish is raised to its record's catch (`TN_Count ÷ lengths measured in that record`). The raised numbers are scaled to each stratum's total catch (fishing season × quarter × 5° cell), including records with no lengths (`QC_10`). A capped version limits raising factors to the 95th percentile, and a vessel-day version (the whole day's yellowfin raised from all of that day's lengths) is kept as a sensitivity run. **Day-level checks:** with one set a day there should be one yellowfin record per vessel-day. `QC_09` and `QC_09b` count and list vessel-days with more than one record, more than three lengths, or identical lengths repeated in two records. `QC_09c` shows what separates the records of one day (set, fate/Status, time, local name, position) and whether record size and fish size are related within a day; `QC_09d` lists the local names used on those days, and figure `QC_F02` plots the within-day relation and the raising factors. On the real data, records of the same day mostly share set and time but differ strongly in fish size (smaller fish in larger records), so a day's lengths are not one random sample of the day's catch, which is why raising is done per record.
10. **Recording quality.** The scripts check digit preference (share of lengths ending in 0 or 5, against an expected 20%; binomial and chi-square tests, `QC_05`), the order in which lengths were written (`QC_06`), completeness by fishing season (`QC_04`), and mean weight per fish (`TW_kg ÷ TN_Count`, `QC_07`).
11. **Length-based catch weight (`QC_13`).** `TN_Count` is a count of individual fish and is used as recorded; `TW_kg` is the crew's visual estimate and is never changed. Each record also gets a length-based catch weight, `TW_calc_kg = TN_Count × mean predicted weight of the record's measured fish`, with the predicted weight from the laboratory length–weight relationship on fork length (W = a × FL^b; `CALC_LWR` in `cbop_config.py`). The mean of the predicted weights is used, not the weight of the mean length. Fish kept but not raised in `QC_01f` count once with their own weight, and lengths removed in `QC_01f` are not used. Records with a count but no usable length get the mean weight per fish of their stratum (fishing season × quarter × 5° cell; if the stratum has no lengths, season × quarter, then season). Records with a fish above the lab range (96.5 cm FL) are flagged as extrapolated (`TW_calc_extrapolated`). Because each record's value rests on 1–3 measured fish, it is used summed over many days (seasons, areas, totals), not for single days.
- **Main outputs:** cleaned yellowfin records (one row per record, with `TW_calc_kg`) and lengths (one row per fish), both saved for later scripts; record counts kept at each step (`QC_01`).

#### 02 – Observer coverage
- **Why:** the thesis has to show how much of the fishery the observers covered, and when.
- **What:** using all species, the script counts vessels, trips, fishing days, sets and sea days by fishing season, calendar year, month, vessel, maritime zone and province. It also describes net size and trip length.
- **Nominal CPUE (`E11`, `F17`):** yellowfin kg and fish per fishing day and per set by fishing season, for all vessels and for core vessels. It is **not standardised**, so it is not an index of abundance: the fleet changed and the data have no standardisation variables. Abundance indices are outside the scope of the thesis; the table is an optional appendix figure.
- **Output:** tables `E01`–`E11`; figures `F11`–`F13`, `F17`; maps `M05`–`M07`.

#### 03 – Fishing-method check
- **Why:** the data mix fishing methods. If methods catch different sizes, pooled length frequencies would mix different catches, and a change in the method mix over time could look like a trend in fish size.
- **What:** the script compares size between methods (Kruskal–Wallis with Dunn post-hoc tests, Mann–Whitney, Kolmogorov–Smirnov) and tests whether the method mix changed between seasons (chi-square). A written decision rule follows: report results by method only if sizes differ significantly **and** medians differ by at least one length class.
- **Output:** `M00` (recommendation), `M01`–`M03` (`M05` trend within the main method, when the mix changed); figures `F15`, `F16`. One method makes up almost all records, so pooled analysis is justified.

### Group B – Size, time and place (thesis Sections 3.6.1, 3.6.2, 4.2 and 4.3)

#### 04 – Length frequency
- **What:** descriptive statistics (mean, SD, median, percentiles, range); length-frequency histograms in the recorded 5 cm classes expressed in FL (4.66 cm), overall and by season, month and province; share of fish below length at maturity (L50); Bhattacharya modal decomposition to identify length modes. The main results are **catch-weighted** (`T02w`, `T05w`; bars in the histograms), with unweighted results for comparison (`T02`, `T05`; outline in the histograms) and the two side by side in `T03`.
- **Sampling intensity (`T15`):** fish measured per tonne of observed catch by fishing season and quarter, against the IOTC target of at least 1 fish per tonne.
- **IOTC-format size table (`T16`):** fish measured and raised by year, quarter and 5° cell, in 2 cm straight-fork-length classes.
- **Catch-at-weight check (`T17`):** the raised catch-at-length converted to weight (lab length–weight relationship on FL up to 96.5 cm, Kaymaram et al. 2014 above) and compared with the recorded catch weight, for each weighting (record raising, vessel-day raising, capped). Recorded catch weights are themselves under-recorded (`W05`), so a ratio below 1 is expected.
- **Output:** tables `T01`–`T06`, `T02w`, `T05w`, `T13`, `T15`–`T17`; figures `F01`–`F05`, `F14`, `F18` (sampling intensity against the IOTC minimum), `F19` (juvenile share by weighting, and catch-at-weight check).

#### 05 – Statistical tests in time and space
- **What:** a Shapiro–Wilk normality test, then:
  - Kruskal–Wallis tests with Dunn post-hoc comparisons (Bonferroni-adjusted) among fishing seasons, monsoon seasons, months and maritime zones;
  - Mann–Whitney U and two-sample Kolmogorov–Smirnov tests between Sindh and Balochistan;
  - Spearman correlation for a trend in size across fishing seasons.
- **Robustness:** fish from the same net set are not independent, so the tests are repeated on set means. They are also repeated without uncertain GPS positions (`T07b`).
- **Is the size trend caused by which vessels reported? (`T09c`, `T09d`).** Coverage grew from a few vessels to more than 20, so a trend could come from vessel turnover rather than a change in the fishery. The trend is refitted (a) within vessels, by least squares with vessel fixed effects and standard errors clustered by vessel, and (b) on core vessels only (at least 30 measured fish in at least four fishing seasons), for both mean length and the share of juveniles.
- **Length model, the main test for Section 4.3 (`T09e`–`T09g`, `F21`).** Season, month, area and vessel overlap (different vessels fished in different seasons and places), so one-factor tests can mistake one for another. A linear model fits them together: mean fork length of each catch record ~ fishing season + month + area (maritime zone, or province when zones are missing) + vessel, by weighted least squares, written in NumPy and SciPy.
  - Weights: the record's catch (`TN_Count`, catch-weighted, main) or the number of fish measured (unweighted check).
  - Standard errors are clustered by vessel (CR1), so the many records of one vessel are not treated as independent.
  - Each factor is tested with a vessel-clustered Wald F test, adjusted for the others (`T09e`, with partial R²). The vessel term itself uses a classical drop-one F test, because a test clustered on vessel cannot test vessel.
  - Adjusted means by season, month and area hold the other factors at their observed mix (`T09f`, next to the raw means; figure `F21`).
  - The trend is the season slope (cm per season), with and without vessel in the model (`T09g`). If it changes when vessel is added, the raw trend came from which vessels reported.
- **Output:** tables `T07`–`T09`, `T09c`–`T09g` (`T07b` without uncertain positions); figures `F06`–`F09`, `F20` (season means for all and core vessels, with the within-vessel trend), `F21` (raw and model-adjusted means), `F22` (partial R² of each factor, and the season trend with and without vessel for both weightings).

#### 06 – Spatial maps
- **What:** maps of fishing positions coloured by the standard size categories (< 60, 60–80, 80–L50 juveniles; L50–140, ≥ 140 cm mature; same colours as C_F03, C_F06, C_M08, C_M09); record counts, mean length and share of juveniles per 0.5° grid cell (hotspots); length by maritime zone. The hotspot ranking is repeated without uncertain positions and compared by Spearman correlation (`T10b`, `T10c`, `T12b`).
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
  - D: L∞ fixed at an Oman Sea value (177 cm FL), K estimated.
  - E, F and L: by season, year, vessel and location (these are indicative).
- **Checks on reliability:** a K-scan (Rn against K, `G_F05`), bootstrap 95% confidence intervals with fish resampled within months (`G_F06`), leave-one-vessel-out jackknife (`G_F09`), the Rn surface over L∞ × K (`G_F07`), and sensitivity to class width × moving-average span (`G_F08`).
- **Result and decision:** K isn't identifiable from these data. It jumps between separate Rn peaks depending on L∞, and its bootstrap and jackknife ranges are very wide; when L∞ is free (run A) its estimate sits at the edge of the search range, which the figures and tables flag ("Linf at search limit"). The main length mode hardly moves from month to month (A_F03), so the length frequencies hold little growth signal. The ELEFAN results are therefore reported only as a consistency check, and **mortality and indicators (09, 10) use the otolith-based IOTC growth (Farley et al. 2023)** (next steps).
- **Output:** `G00`–`G10`; figures `G_F01`–`G_F09`.

#### 07b – Age of each fish, catch-at-age and a modal growth check
- **Why:** growth cannot be estimated from these length frequencies (script 07), and the laboratory otoliths were extracted but could not be read. Ages can still be given by **cohort slicing**, the standard way tuna catch-at-size is turned into catch-at-age: each fish's length is converted to an age with a published growth curve, a = t0 − ln(1 − L/L∞)/K.
- **Growth curves** (straight FL; observer lengths converted with the lab equation):
  - **Main:** Farley et al. (2023), the otolith-based growth curve for Indian Ocean yellowfin presented to the IOTC Working Party on Tropical Tunas (IOTC-2023-WPTT25-20): L∞ 169.8 cm, k 0.35, a0 −0.30 (about 60 cm at age 1 and 95 cm at age 2). It is the biological basis of the growth in the 2024 IOTC stock assessment, so ages, mortality and indicators are comparable with IOTC advice; the same curve is used in scripts 09 and 10 and in the lab ages (L04).
  - Regional sensitivity (length-based, Oman Sea): Kaymaram et al. (2014), L∞ 183.3 cm, K 0.45; Hashemi et al. (2020), L∞ 171.0 cm, K 0.54.
  - To make the regional curve the main one, set `PUBLISHED_GROWTH_MAIN = "Kaymaram et al. (2014), Oman Sea"` in `cbop_config.py` (and `AGE_GROWTH_MAIN` in `lab_config.py`).
  - t0 for the two Oman Sea curves is as published (−0.184 and −0.18).
- **Catch-at-age:** the share of the catch at ages 0, 1, 2, 3 and 4+, with mean and median age, overall and by fishing season, calendar year, month, monsoon season, province and maritime zone; catch-weighted (main) and unweighted. Also the age at L50 (main and sensitivity) and at the mean catch length under each curve.
- **Modal progression check:** in each fishing season (August to May), the length modes of each month are found with a Gaussian mixture (one to three modes, chosen by BIC). One cohort is then followed: the largest juvenile mode in the first month, and the mode closest to the previous month's after that. Its growth in cm per month is compared with what each curve predicts at that length. Continuous recruitment can keep the main mode in place; a flat slope then means no cohort can be followed, not that the fish don't grow.
- **Caveats:** cohort slicing ignores the spread of length at age, so neighbouring age classes overlap (most for ages 2+). Ages depend on the curve, which is why three are shown.
- **Output:** tables `A01`–`A11`; figures `A_F01` (growth curves and catch length range), `A_F02` (catch-at-age by fishing season), `A_F03` (modal progression), `A_F04` (age composition by curve and weighting); maps `A_M01` (mean age of the catch per 1° cell), `A_M02` (% of the catch at age 0 per 1° cell), `A_M03` (mean age with the comparison curve, Kaymaram et al. 2014); data file `cbop_yft_lengths_with_age.csv` (age of every fish; private).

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
  - The prediction uses the independent **laboratory** length–weight relationship on FL (main) and Kaymaram et al. (2014) on FL (secondary).
  - Results are split by season, record size, vessel and whether all fish lie inside the lab length range (`W05`–`W05e`).
  - Table `W05f` uses exactly the same record rules as lab script L05, so the two analyses can be checked against each other.
  - Records with more lengths written than fish counted are listed (`W05g`).
- **Were measured fish larger in big catches? (`W09`).** Mean measured length and recorded ÷ predicted weight are tabulated by record size, with Spearman correlations against `TN_Count`. If measured fish get larger while the weight ratio falls as catches get bigger, crews measured larger-than-average fish in big catches, and the unweighted size composition overstates fish size. This is why the catch-weighted results (09, 10) matter.
- **Reported vs length-based catch weight (`W10`–`W10d`, `W_F05`).** The crew-reported `TW_kg` is compared with the length-based `TW_calc_kg` from script 01, summed by fishing season (`W10`, with a 95% CI from resampling fishing days) and by catch size (`W10b`: where the difference comes from). `W10c` repeats the ratio for records with their own lengths only, records entirely inside the lab length range, with the largest 1% of catches removed, and with three other length–weight relationships (lab on curved FL applied to the recorded lengths, IOTC standard of Chassot et al. 2016, Kaymaram et al. 2014). `W10d` lists every fishing day with both weights for datasheet checks (private: vessel numbers). `W_F05` shows the two catch weights by season.
- **Output:** `W01`–`W10`; figures `W_F01`–`W_F05` (`W_F04`: measured length and weight ratio by catch size; `W_F05`: reported vs length-based catch weight).

#### 09 – Mortality and exploitation (length-converted catch curve)
- **How:**
  1. Lengths are converted to relative age with the growth curve: t = −(1/K) ln(1 − L/L∞).
  2. ln(N/Δt) is regressed on age over the descending (fully selected) part of the curve. Total mortality Z = minus the slope, with a 95% confidence interval.
  3. Natural mortality, **main:** the M-at-age prepared for the 2024 IOTC yellowfin assessment (Artetxe-Arrate et al. 2024, IOTC-2024-WPTT26(DP)-09): a composite M of 0.45 per year from longevity- and growth-based estimators, spread over age with the Lorenzen method and Farley et al. (2023) growth (1.30 per year at age 0.25, 0.81 at age 1, 0.60 at age 2, 0.51 at age 3, falling to about 0.38 at age 12). Each descending-limb fish gets M at its age, and M is their catch-weighted mean. This matters because the catch is mostly 1–3 year olds, for which a single adult M is too low. Sensitivity: Then et al. (2015), M = 4.118 K^0.73 L∞^−0.33 (one value); Hampton (2000) size-specific M; Charnov, Gislason and Pope (2013), M(L) = K (L/L∞)^−1.5. `H03` gives the range of E over all M options.
  4. Fishing mortality F = Z − M, and exploitation rate E = F/Z. Because selectivity and the steady-state assumption affect Z, E is read as **relative evidence** (is F larger than M on the fish this gear catches?), not as an absolute rate and not as a stock-status determination; the Gulland (1971) E > 0.5 rule is quoted for comparison with earlier studies only. The outputs give F/M and the **break-even M = Z/2**: F > M holds for any M below that value.
  5. Length at first capture (Lc50) comes from the ascending part of the curve. It is not a full selection curve: gillnet selectivity is dome-shaped and the descending side cannot be seen in a catch curve (`H_F02`).
- **Growth used:** Farley et al. (2023), IOTC otoliths (L∞ 169.8 cm SFL, K 0.35) as the main run. Kaymaram et al. (2014), Hashemi et al. (2020) and ELEFAN run D are sensitivity runs.
- **Weighting:** the main catch curve uses the catch-weighted catch-at-length (record raising). Unweighted lengths, capped raising factors and vessel-day raising are sensitivity runs. M options are averaged with the same weights.
- **Other sensitivity runs:** by fishing season; class width (recorded 2 and 3 cm classes in FL, against the main 5 cm); start point of the regression (±1 class).
- **Descending limb:** the length range, number of length classes and number of fish used for Z are reported (`H02`, `H03`).
- **Caveat stated in the outputs:** gillnet selectivity is dome-shaped and the fishery was not in steady state, which tends to over-estimate Z, F and E. Length-based methods that model selectivity (LB-SPR, LBB) are the natural next step.
- **Output:** `H01`–`H03`; figures `H_F01`–`H_F04` (`H_F04`: Z and E across all runs, with E under size-varying M).

#### 10 – Length-based indicators (Froese 2004)
- **What:**
  - Pmat = % of fish at or above length at maturity;
  - Popt = % within ±10% of optimum length, where Lopt = L∞·3/(3 + M/K);
  - Pmega = % larger than 1.1·Lopt;
  - Pobj = Pmat + Popt + Pmega (Cope and Punt 2009).
- **Settings:** catch-weighted lengths (main, record raising), with unweighted, capped-raising and vessel-day-raising rows; L50 = 101.7 cm FL (Zudaire et al. 2022) in the main run, with 75 cm FL as sensitivity. The same growth as script 09; table `T11c` repeats the indicators with the other growth options.
- **Uncertainty (`T11d`):** bootstrap 95% confidence intervals (1,000 resamples). Fish from the same set are not independent, so whole vessel-days (sets) are resampled, and, as a stricter check, whole vessels. Intervals are given for catch-weighted (main) and unweighted indicators, for both L50 values.
- **M for Lopt:** the composite adult M of the 2024 IOTC assessment (0.45 per year) with Farley et al. (2023) growth in the main run; Then et al. (2015) M for each sensitivity growth (`T11c`).
- **Gear note (`T11e`, `F10e`):** gillnets catch few large fish (dome-shaped mesh selectivity). Pmega, Lmax5%/L∞, Lmean/Lopt and Lmean/L_F=M therefore partly describe the gear, not only the stock, and the ICES WKLIFE reference values assume asymptotic selectivity. The table marks the affected indicators; read it as a description of this fishery's catch.
- **Output:** `T11`, `T11b`, `T11c`, `T11d`, `T11e`, `T11f`; figures `F10`, `F10b`–`F10e`.

### Group D – Discussion, catch rates and summary (thesis Chapters 4 and 5)

#### 11 – Comparison with published studies
- **What:** this study is compared with published yellowfin studies from the Oman Sea, India and Indonesia. Each published value was checked against the original paper, and values a paper does not report are left empty rather than estimated. Comparisons are made in straight fork length (this study's values converted).
- **Figures:**
  - auximetric plot (log K against log L∞ with φ′ lines; Pauly and Munro 1984);
  - growth curves;
  - mortality and exploitation;
  - length–weight exponent b, showing the lab (biological) and observer (data-quality) values separately.
- **IOTC reference points (`L03`).** This study set against IOTC standards: the two L50 values used by IOTC (101.7 cm FL functional, Zudaire et al. 2022, recommended for the next assessment by Correa et al. 2024; 75 cm FL physiological, Zudaire et al. 2013, used in the 2021 assessment base case), the minimum size sampling of 1 fish per tonne with random sampling, and the reporting grids (catch and effort by 1° cell and month, size by 5° cell and month; IOTC Resolutions 15/02 and 26/06). Each row shows this study's value or table beside it.
- **Output:** `L01`–`L03`; figures `L_F01`–`L_F04`.

#### 12 – Nominal and standardised CPUE and IOTC grid maps
- **Why:** catch rates and their size composition describe where and when juveniles are caught. IOTC asks for gillnet catch and effort by 1° cell and month, and size data by 5° cell and month (IOTC Resolutions 15/02 and 26/06).
- **Effort:** every set and fishing day of the observed vessels, from all species records, so sets without yellowfin count as zero. Net length (`Length_Net_km_New`) gives a third effort unit where recorded.
- **Indices:** yellowfin per 1,000 sets and per 100 fishing days (numbers and kg); kg per 1,000 km of net; % of sets with yellowfin; numbers per 1,000 sets by size class (including juveniles and mature fish), from the catch-weighted catch-at-length; catch-weighted mean and median length. Given by fishing season (with bootstrap 95% CI, trips resampled within season), year, month, monsoon season, year-quarter, province, maritime zone, vessel, 1° cell and 5° cell.
- **Standardised catch rate (`C13`, `C_F05`).** A delta-lognormal model, written in NumPy and SciPy:
  - the probability that a set caught yellowfin, by logistic regression (fitted by iteratively reweighted least squares with a small ridge penalty);
  - the log catch of positive sets, by least squares;
  - both with fishing season, month, area and vessel, and log net length when at least 70% of sets record it.
  - The index for each season is the mean over all sets of P × exp(μ + σ²/2), in kg and in numbers per 1,000 sets. Confidence intervals come from resampling whole vessels (200 runs). `C_F05` compares nominal and standardised values on a relative scale (mean = 1).
- **Catch in kg with both weights.** Every CPUE in kg is also given with the length-based catch weight (`TW_calc_kg`, script 01) as a sensitivity run: columns `yft_kg_calc_*` and `calc_over_reported_kg` in `C01`–`C10`, `yft_kg_length_based` in `C11`, catch unit "kg (length-based)" in `C13`, and a second line in `C_F01`. CPUE in numbers uses `TN_Count` only and is the same in both.
- **Caveat:** even standardised, this is the catch rate of the observed fleet, not an index of abundance: the vessels were not a random sample of the fleet, and gillnet catch rates also depend on fishing behaviour the data do not record.
- **IOTC-format tables:** catch and effort by 1° cell and month (`C11`); size frequency by 5° cell and month in 2 cm straight-FL classes (`C12`).
- **Size categories by maritime zone and grid cell (fisheries-management view).** The catch is split into five size categories set at published maturity lengths (< 60, 60–75 and 75–101.7 cm FL = juveniles; 101.7–130 and ≥ 130 cm FL = mature; 60 cm = minimum size at maturity, 75 cm = physiological L50, 101.7 cm = functional L50), catch-weighted so that shares are shares of the catch:
  - by maritime zone (territorial sea, contiguous zone, EEZ, extended continental shelf, high seas): table `C14`, stacked bars `C_F06` with the % juveniles and mean length of each zone, and map `C_M09` (each zone's catch-weighted centre on the map, with its pie below; pie area ∝ catch);
  - by 5° cell, the IOTC size-data grid: table `C15` and map `C_M08` (one pie per cell, pie area ∝ catch, labelled with fish measured and % juveniles), in the style of IOTC catch and size maps.
- **Catch by quarter (`C_M10`).** Yellowfin catch (t) per 1° cell in each calendar quarter, all years together, from the IOTC 1° catch-effort grid.
- Maps show maritime zones only (no provincial lines); the map area covers every observed position.
- **Output:** tables `C01`–`C15`; figures `C_F01`–`C_F06`; maps `C_M01`–`C_M06` (1°: effort, kg and numbers per 1,000 sets, juveniles per 1,000 sets, mean length, % juveniles), `C_M07` (5° size sampling, labelled with fish per tonne), `C_M08` (size categories per 5° cell), `C_M09` (size categories by maritime zone), `C_M10` (catch per 1° cell by quarter).

#### 13 – Chapter 4 summary
- **What:** one workbook (`Chapter4_summary.xlsx`) collecting the results of scripts 01–12. It has four sheets: data quality, coverage, key results by thesis section, and a guide showing which table or figure answers which thesis objective. Anything not yet run is marked "not available".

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
- The equation **FL = a + b·CFL** (SFL from CFL) from this script converts every recorded observer length to straight fork length.
- Also regresses girth and body height on straight length.
- **Output:** `L02_lab_morphometrics.xlsx`; figures with confidence and prediction bands.

#### L03 – Length–weight relationship and condition
- This is the **biological** length–weight relationship, because every fish was weighed individually.
- **Fitting:** log W = log a + b log L by least squares, with outliers removed (studentised residual > 3) and the model refitted (Froese 2006).
- **Tests:** a t-test of b = 3 (isometric growth, hypothesis H₀₄), with a Theil–Sen robust slope as a check. The relationship is fitted on both straight and curved length; the straight-length version is the one applied to the observer lengths (converted to FL); the curved-length version is kept as a check.
- **ANCOVA** by sex and by season: slopes are tested first, then intercepts. Sexes are pooled if they don't differ.
- **Condition:** Fulton's K and relative condition Kn (Le Cren 1951) by month, season and sex (Kruskal–Wallis with Dunn post-hoc tests, Mann–Whitney).
- **Output:** `L03_lab_length_weight.xlsx`; figures.

#### L04 – Reproduction
- **Sex ratio** against 1:1 (chi-square and exact binomial test), overall and by month, season and 5 cm length class.
- **Sex determination by length class:** numbers of females, males and undetermined fish per 5 cm class. Macroscopic sexing of small immature tuna is unreliable, so a low share of undetermined small fish is a caveat on the sex ratio (histology on a sub-sample is recommended).
- **Maturity stages** follow the macroscopic scale of Diaha et al. (2015), with stage 3 or above counted as mature.
- **Gonadosomatic index** (GSI = gonad weight / body weight × 100) and a gonad length index, by month, season and sex.
- **Length at 50% maturity (L50)** by logistic regression with a bootstrap 95% confidence interval. It is fitted only when at least 10 mature and 10 immature fish are available. It is indicative only, because sampling targeted small fish, and it is compared with the histological estimates of Zudaire et al. (2013, 2022). The `KEY` sheet also shows the L50 used in the observer analysis (101.7 cm SFL main, 75 cm sensitivity), so both pipelines use the same values.
- **Age of each lab fish** from the same three growth curves as script 07b (otoliths archived, not read), with maturity and GSI by age class.
- **Output:** `L04_lab_reproduction.xlsx` (with sheets `Age_by_growth_curve`, `Maturity_GSI_by_age`); figures `L04_F01`–`L04_F06` (`F06` = age of lab fish and maturity by age).

#### L05 – Comparison with published relationships and observer weights
1. The lab exponent b is compared with published exponents (t-tests), and the script shows how far each published curve departs from the lab curve across the lab length range.
2. The lab b is compared with the observer b (z-test).
3. The observer weight cross-check is repeated with the lab relationship on FL, applied to the observer lengths converted to FL (the curved-length relationship on the recorded lengths is kept as a check). It is done for all records and for fully measured records with every fish inside the lab length range. These numbers should agree with observer table `W05f`.
- **Output:** `L05_lab_vs_observer.xlsx`; figures.

#### L06 – Laboratory summary
- Collects the `KEY` sheets of L01–L05 into `Lab_summary.xlsx`, draws a four-panel overview figure, and writes `Lab_thesis_tables.xlsx`: the numbered Chapter 4 laboratory tables, with suggested figure captions.

---

## 5. Where each thesis section comes from

| Thesis section | Observer scripts and outputs | Laboratory scripts and outputs |
|---|---|---|
| 3.2 Study area, coverage | 02 (`E01`–`E11`, `F11`–`F13`, `F17`) | L01 (samples per month) |
| 3.5 Data processing and quality | 00, 01 (`QC_*`, incl. `QC_09`–`QC_10` vessel-day sampling and strata), 03 (`M00`–`M05`), 08 (`W05`–`W10`; `QC_13` length-based catch weight) | L01 (`L01_lab_QC.xlsx`) |
| 3.6.1 / 4.2 Length frequency | 04 (`T01`–`T06`, `T02w`, `T05w`, `T13`, `T15`–`T17`, `F01`–`F05`, `F14`) | — (not used for length frequency) |
| 3.6.2 / 4.3 Time and space | 05 (`T07`–`T09g`, `F21`–`F22` length model), 06 (`M01`–`M04`, `T10`, `T12`) | — |
| 3.6.3 / 4.4 Growth | 07 (`G00`–`G10`, `G_F01`–`G_F09`) | — |
| 3.6.3 / 4.4 Age and catch-at-age | 07b (`A01`–`A11`, `A_F01`–`A_F04`, maps `A_M01`–`A_M03`) | L04 (age of each lab fish; maturity and GSI by age) |
| 3.6.4 / 4.5 Length–weight, condition | 08 (`W01`–`W09`) | L02, L03 (Tables L2–L6) |
| 3.6.5 / 4.6 Mortality, exploitation | 09 (`H01`–`H03`) | — |
| 3.6.6 / 4.7 Length-based indicators | 10 (`T11`–`T11d`) | L04 (L50 supports the choice of L50) |
| 3.6.7 / 4.x Laboratory biology | — | L01–L06 (Tables L1–L12) |
| Chapter 5 Discussion | 11 (`L01`–`L03`, `L_F01`–`L_F04`; `L03` = IOTC reference points) | L05 (Tables L11–L12) |
| Nominal and standardised CPUE, IOTC grids, size categories by zone and 5° cell | 12 (`C01`–`C15`, `C_F01`–`C_F06`, `C_M01`–`C_M10`) | — |
| Summaries | 13 (`Chapter4_summary.xlsx`) | L06 (`Lab_summary.xlsx`, `Lab_thesis_tables.xlsx`) |

---

## 6. Main analytical decisions and the reasons for them

| Decision | Reason | Where tested |
|---|---|---|
| All observer lengths converted to straight fork length (FL) | FL is the length type of IOTC size data and of every published value used (L50, growth, length–weight), so results compare directly with the literature and IOTC; length classes follow the recorded classes so rounding heaps do not create false modes | Lab L02 gives the conversion (r² = 0.997); recorded values kept for quality checks |
| All three recorded lengths used; **catch-weighted** catch-at-length as the main analysis | Up to three fish per catch record, whatever its size, under-represents large catches, and large catches were of smaller fish (`W09`), so unweighted lengths overstate fish size. Raising to the record and stratum catch is standard practice and how IOTC builds catch-at-size | Unweighted, capped-raising and vessel-day-raising runs (04, 09, 10); bootstrap over vessel-days and vessels (`T11d`); catch-at-weight check (`T17`) |
| Raising per record, not per vessel-day | Lengths are attached to each record, and many days have several records with their own lengths (`QC_09`, `QC_09c`) | Vessel-day raising as sensitivity |
| Main L50 = 101.7 cm FL | Functional maturity (Zudaire et al. 2022), the threshold IOTC recommends for the next yellowfin assessment | 75 cm FL (physiological maturity) as sensitivity (04, 10); lab L50 (L04) |
| ELEFAN on unweighted lengths | Raising adds noise to the modal structure ELEFAN scores; growth is exploratory anyway | Catch-weighted run H (07) |
| Fishing methods pooled | One method makes up almost all records, and sizes don't differ meaningfully | Script 03 decision rule |
| Uncertain GPS positions kept but flagged | Dropping them would lose data; flagging allows a sensitivity test | Spatial tests and hotspots repeated without them (05, 06) |
| ELEFAN growth treated as exploratory | K is not identifiable: it jumps between Rn peaks and its bootstrap and jackknife ranges are very wide | K-scan, bootstrap, jackknife (07) |
| Ages by cohort slicing with published growth | Otoliths could not be read; length frequencies cannot estimate K. Cohort slicing is how tuna catch-at-age is built from catch-at-size | Three curves including the IOTC otolith curve (Farley et al. 2023); modal growth check against the observer data (07b) |
| Mortality, ages and indicators use the IOTC otolith growth (Farley et al. 2023) and the IOTC 2024 M-at-age | The biological basis of the 2024 IOTC yellowfin assessment; avoids building results on an unidentifiable K. A single von Bertalanffy curve is kept because the catch curve and Froese indicators need one | Oman Sea curves (Kaymaram et al. 2014, Hashemi et al. 2020) and plausible ELEFAN runs as sensitivity (07b, 09, 10); implausible ELEFAN runs are never used |
| E read as relative evidence (F > M) | Selectivity and non-equilibrium bias Z; M is uncertain | Break-even M = Z/2; Hampton and Charnov size-varying M (09) |
| Time trend checked against vessel turnover | Fleet coverage changed between seasons | Within-vessel and core-vessel trends (`T09c`); length model with vessel (`T09e`–`T09g`) |
| Season, month, area and vessel tested together | They overlap, so one-factor tests can confuse them | Length model `T09e`–`T09g` (catch-weighted and unweighted) |
| Catch rate standardised but not read as abundance | Vessels were not a random sample and fishing behaviour is not recorded | Nominal vs standardised (`C13`, `C_F05`) |
| Observer and lab use the same length range and L50 | Results of the two pipelines must be comparable | `lab_config.py` `OBS_LEN_RANGE` = observer `FL_MIN`–`FL_MAX` (20–350 cm); `OBS_L50_SFL` = observer `L50_SFL` |
| Catch weight also calculated from counts and lengths (`TW_calc_kg`), reported next to `TW_kg` | Crew weights are visual estimates and fall increasingly short of the length-based weight in large catches; counts are of individual fish | `QC_13`, `W10`–`W10c`; kg CPUE with both weights (`C01`, `C13`) |
| Observer length–weight exponent treated as a data-quality result | Weights are rounded to whole kilograms and multiples of 5 kg | `W08`; independent lab relationship (L03) and cross-check (08, L05) |
| Lab data used only for same-fish relationships | Sampling targeted small fish, so its size distribution is biased | Stated in every lab script and figure title |
| Laboratory L50 treated as indicative | It lies near the top of the sampled length range | Compared with Zudaire et al. (2013, 2022) |

---

## 7. Limitations the reader should keep in mind

- **Representativeness.** Observer coverage varied between seasons (few vessels in 2012/13–2014/15), so early seasons rest on fewer trips.
- **Length recording.** There is clear digit preference for lengths ending in 0 or 5. This mainly affects fine length classes, which is why the recorded 5 cm classes are used (in FL, 4.66 cm wide, so each class holds one heap) and 2–3 cm ELEFAN runs are labelled unreliable.
- **Weights and size sampling.** Recorded catch weights are rounded and less precise for large catches, so they are not used for biology. The length-based catch weight (`TW_calc_kg`) assumes that the 1–3 measured fish represent their record's catch, and uses the lab relationship beyond 96.5 cm FL for larger fish (`W10c` shows both effects). In large catches the measured fish may have been larger than the rest (`W09`), so the unweighted size composition may overstate fish size; the catch-weighted results are the check.
- **Sexing.** Macroscopic sexing of small, immature fish is unreliable, so the lab sex ratio may include sexing error.
- **Abundance.** Nominal CPUE is descriptive. A delta-lognormal standardised CPUE (season, month, area, vessel; `C13`, `C_F05`) is given, but it is not an abundance index: vessels were not a random sample of the fleet, fishing behaviour was not recorded, and the first two seasons rest on 4-5 vessels.
- **Selectivity.** Gillnets select a band of sizes (dome-shaped selectivity), so very large fish are under-represented. This biases the catch curve (Z, F and E likely over-estimated) and limits what the length frequencies can say about L∞ and K.
- **Growth model.** Tagging and otolith studies show two-stanza growth in Indian Ocean yellowfin. A single von Bertalanffy curve is an approximation.
- **Time gap.** The laboratory sampling (2025–2026) took place years after the observer period (2012–2018). Lab relationships are assumed to apply to the earlier fish, which is reasonable for length conversion and length–weight but is stated as an assumption.

---

## 8. Reproducibility

- Figures and maps never show vessel registration numbers: vessels appear as anonymous codes V01, V02 … in the order of the private vessel list (`vessel_code()` in `cbop_config.py`). Lab and observer figures share one style.
- Every script prints what it removed and why, and writes the removed or flagged records to a table, so each step can be traced back to the original rows (`row_id`).
- Two runner notebooks (`run_observer_analysis.ipynb`, `run_lab_analysis.ipynb`) run the `.py` scripts in order; the scripts are the only copy of the code.
- Figures follow fisheries-science and management practice (`fig_style.py`, same file in both folders): open axes with a light grid, a short bold title (also saved in `_figure_titles.csv` and the figure index for the caption), bold panel letters a, b, …, small legends inside the plot, and maps with 62°E / 24°N ticks. Juveniles (< L50 = 101.7 cm SFL, IOTC 2024 assessment) are orange and mature fish blue in every size figure; reference points are marked on the size figures; script 10 adds the juvenile share by season with 95% CI (F10d, T11f) and the ICES WKLIFE length-based indicators with met / not met status (F10e, T11e); script 04 adds catch-at-length by season (F02b). PDF copies can be switched on with `FIG_FORMATS`.
- **Titles for the final thesis:** set `FIG_TITLES = False` near the top of the plot section of `cbop_config.py` (or set the environment variable `FIG_TITLES=0` before running both pipelines). Figures are then saved without titles, as in a thesis or journal; the titles stay in `_figure_titles.csv` and the figure index, for the captions.
- **Maps use one colour scale per kind of quantity:** effort and sampling in blue; catch and catch rates in yellow–orange–brown; mean length and % juveniles in orange (juvenile) – white – blue (mature), centred on L50 (marked on the colour bar) or on 50% juveniles; age in purple–blue. Country and sea names are written where they cover no data or legend. Catch rates on maps are in t per 1,000 sets, as in the CPUE figures. `M00c` is the study-area map, with a locator inset of the western Indian Ocean when a land layer (`LAND_SHP`, e.g. Natural Earth land) is set.
- F15 and F16 (fishing methods) are drawn only when the data hold two or more methods with 30+ measured fish.
- Every figure is checked for overlapping text: setting the environment variable `FIG_CHECK` to a file name makes `fig_style.py` measure every title, label, tick label, annotation and legend and write any overlap (text on text, legend on data, label on data) to that file. The final test run reported none. Figures use one panel unless the panels are standard small multiples (length frequencies by season, monsoon, month and province; maps by season and quarter; ELEFAN data and restructured frequencies) or two related results that must be read together.
- Figures share one colour scheme: the same colour for each size category (juveniles warm, mature blue), each weighting (catch-weighted blue, unweighted orange), each growth curve and each maritime zone. Legends sit inside the plot or map on a white box: when a figure is saved, `fig_style.py` moves any legend that a script placed beside or below the plot into the corner where it hides no data point, curve, bar, grid cell, label, reference line or other legend (map legends may cover zone lines and land, never data). If no corner is free, it first adds head-room above bar and line plots (the y-axis ticks stay at the data range); only if that fails does the legend stay outside. In the test run four legends stay outside: the shared keys under the 4- and 6-panel maps (C_M10, M06), the 2-panel histogram key (F04) and the full heat map G_F07. The check (`FIG_CHECK`) also reports every legend still outside a plot (`legend-outside`). `Chapter4_summary.xlsx` (sheet 5, table S03) lists every figure and map in thesis order with its section and a draft caption.
- All settings are in the two config files and are copied into the summary workbooks (`Settings` sheets).
- Random steps (bootstrap, differential evolution) use fixed seeds. Script 07 also checks stability across five seeds.
- The scripts were run end to end on the real data and on synthetic test data before release.

### Robustness rules added after the first real-data run (2 Dec 2026)
- **QC_12** lists records to check on the datasheets: positions outside the core fleet area, fish > 200 cm SFL, fish < 40 cm SFL with a high catch weight, and removed lengths that look like millimetres. Nothing is removed automatically. The table is private (vessel numbers).
- **ELEFAN plausibility** (G01): a run is marked implausible if K > 1.0 per year or φ′ (straight FL) is outside 3.80–4.40. ELEFAN is exploratory; Farley et al. (2023) is the main growth.
- **Froese bootstrap CIs** (T11d): report the CI from resampling vessels; resampling vessel-days gives CIs that are too narrow.
- **Standardised CPUE** (C13): per-season share of positive sets and a reliability column (< 6 vessels or very wide CI).
- **Descriptives** (T02w): groups with < 100 measured fish or < 3 vessels are flagged (e.g. calendar year 2012); prefer fishing seasons.
- **Coverage** (Chapter4_summary, sheet 2): vessels observed vs vessels with measured yellowfin.
- **Length-weight consistency** (script 01, QC_01f): only for very large fish (>= 150 cm FL; for ordinary sizes the crew's recorded weight is less reliable than the length). Using the lab LWR on FL, a measured fish that alone would weigh more than 3x its record's recorded weight is removed (e.g. a 205 cm FL fish in a record of 2 fish, 10 kg); a fish that would weigh more than 8x the record's mean weight per fish is kept but not raised (e.g. one 237 cm FL fish in a record of 360 fish, 1,440 kg). Settings WCHK_HEAVIER_THAN_RECORD and WCHK_UNREPRESENTATIVE in cbop_config.py.
- **Position typing errors** (script 01, QC_02k): see "Correcting position typing errors" below.

### Correcting position typing errors (text for Chapter 3, Methods)
Positions were written on the datasheets by the crew in degrees and decimal minutes and typed into the database by hand, so single-digit typing errors occur. A position was treated as **impossible** for this fleet if it fell on land, west of 60.5°E (inside Omani waters, where the fleet does not fish), east of 69°E or north of 26°N. Positions south of 19°N were treated as possible (far-offshore trips) and were only tested.

For each impossible position the vessel's own track was built from all its other recorded positions (all species) within ±3 days (±7 or ±15 days if none were available), excluding other impossible positions and exact copies of the position being tested. The common typing errors were then tested: latitude wrong by 1 or 2 degrees, the first two digits of the longitude swapped (e.g. 56° typed for 65°), longitude wrong by 10 degrees, and the other GPS column (start or end of hauling). A candidate was accepted only if it (i) lay at sea within the fleet's area, (ii) lay within 150 km of the vessel's track and (iii) was at most half as far from the track as the recorded position; a double error had to be clearly (> 50 km) better than any single error. Impossible positions without an accepted correction were set to missing; the records were kept in all non-spatial analyses. Corrections confirmed on the original datasheets were applied in preference to the rule. As an independent check, each candidate was compared with the record's other GPS column (start or end of hauling), which was typed separately; agreement within 50 km is reported for each correction. The database was not changed; every tested position, the track used, the rule applied and the decision are listed in table QC_02k. Settings: POSITION_FIX_MAX_KM, POSITION_CORRECTIONS in cbop_config.py.

In addition, every position was checked against the vessel's fishing-day sequence within its trip. A position was a track outlier when it was farther from both the previous and the next fishing day (each within 3 days) than the vessel could plausibly travel — a limit set from the fleet's own data as the 95th percentile of observed day-to-day moves (at least 100 km per day; table QC_02l), consistent with a gillnetter that sets at dusk, drifts overnight, hauls at dawn and steams only part of the day (about 8 h at 7-8 knots, 105-120 km) — while the previous and next days were consistent with each other. The same single typing errors were tested; a correction was accepted only if it was at sea and reachable from both neighbouring days within the limit and at most half as far from each as the recorded position. When the record's other GPS column (typed separately) agreed with the recorded position within 50 km, the position was treated as corroborated and was not changed by a typing-error rule (only kept and flagged), because the same typing error in both columns is unlikely. Track outliers without an accepted correction were kept and flagged for checking against the datasheets. Map M_QC_position_checks_and_corrections shows each recorded and corrected position.

### Land test when the coastline is a line layer (e.g. Marine Regions "World Countries Coasts")
Coastlines extracted from ESRI Countries 2015 (Flanders Marine Institute) are lines, not land polygons. A position is then treated as on land when it lies in none of the sea polygons (internal waters, territorial sea, contiguous zone, EEZ, ECS and high seas of Pakistan and its neighbours) and within 100 km of the coastline (COAST_LAND_CHECK_KM). As a safeguard the test is not used if more than 5% of all positions fail it, which would mean the sea layers do not reach the coast.

### Port positions
Some recorded positions were the landing port rather than the fishing position. A position on land within 30 km of a main landing port (PORTS in cbop_config.py: Jiwani, Gwadar, Pasni, Ormara, Damb/Sonmiani, Karachi Fish Harbour, Korangi Fish Harbour/Ibrahim Hyderi, Keti Bandar; approximate positions) is treated as a port position: it is never "corrected" by a typing-error rule but set to missing (QC_02k decision "port / landing-site position"). Map M08 shows the ports, trips by recorded home port and the port positions.


## 9. All figures and maps in one PowerPoint (Scripts_Slides)
`slides/make_figure_slides.py` (copy to `Scripts_Slides`) is run after both pipelines. It builds one 16:9 PowerPoint,
saved next to the script as `Mphil_figures_and_maps_<date>.pptx`: a title slide, then three sections (observer
figures, observer maps, lab figures), one figure per slide with its title from `_figure_titles.csv`, a footer with the
data source and file name, and an orange (observer) or green (lab) strip, so the two studies never share a slide.
Needs `python-pptx`. Paths: the output folders next to the script folder, or the environment variables `CBOP_OUT`
and `LAB_OUT`.

## Map conventions (update 3 Dec 2026)
- Maritime zones: positions outside Pakistan's zones, the ECS and the high seas but inside Iran's, Oman's or India's
  EEZ (World EEZ layer) are classed **"Neighbouring countries' EEZ"** (M07 names the countries). Only positions in no
  polygon at all remain "Not in a mapped zone".
- Coastline: when the land layer is a coastline (lines, e.g. world_countries_coasts) the legend shows "Coastline", not
  a land fill. Zone edges that run along the coast (EEZ / internal waters in the Indus delta creeks) are not drawn
  within about 4 km of the coastline, so the coast is not covered by heavy dashed lines.
- Grid maps (M02-M05, C_M, A_M): cells are clipped to the sea, so cells on the coast do not colour the land
  (skipped, cells drawn whole, if the sea layers miss more than 10 % of the cells with data).
- Map legends list only layers that appear inside that map's extent (e.g. no ECS / high seas entry on M08).
- M_QC separates: kept as recorded; kept but flagged for datasheet checking; set to missing (no fix fits);
  set to missing (port / landing-site position).
- Size-category colours (M01, C_F03, C_F06, C_M08, C_M09): 60-80 cm and 80-108 cm are now clearly different oranges.

## Graph review (3 Dec 2026)
- Length-weight fit (08, W_F01, L_F04): lengths above FL_FLAG_MAX (239 cm FL) are not used, and points more than 3 robust
  SD from a Theil-Sen line are removed before the OLS fit (one 315 cm / 250 kg and 240-280 cm / 20-40 kg records had
  pulled b down to about 2.2). Removed records are listed in W02b.
- ELEFAN figures name the run and say when it is implausible (K > 1 or φ′ outside 3.80-4.40) and not used; G_F09
  (leave-one-vessel-out) uses the run shown as the ELEFAN result; G_F03 marks implausible group fits with x and shows
  the K of Farley et al. (2023), the growth used in the thesis.
- p-values in figures: "p < 0.001" or three decimals (never "p = 0.00").
