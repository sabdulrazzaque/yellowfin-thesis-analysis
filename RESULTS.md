# Main results

Final run of all scripts on 29 December 2026, after the data corrections of 28 December. These are the numbers in the thesis. Each row names the script and output table that produce it (tables are written to `Output_Observers/tables`, `Output_Lab/Tables` or `Output_R`, which are not in this repository because they contain the data).

FL = straight fork length. Catch-weighted = each measured fish raised to the catch of its record and stratum (season × quarter × 5° cell) of the observed vessels; not raised to the national fleet.

## Data and coverage (Objective 1, Sections 4.1 and 5.1)

| Result | Value | Script → table |
|---|---|---|
| Observed effort | 30 vessels, 417 trips, 9,896 fishing days, 10,931 sets (Aug 2012 – May 2018) | 02 → E01 |
| Yellowfin records / fish counted | 8,470 records; 229,322 fish | 01, 02 → E01 |
| Fish measured | 21,488 on 27 vessels (9.4 % of fish counted) | 01 → QC_01, E01 |
| Crew-reported vs length-based catch weight | 1,175,492 kg vs 1,887,609 kg; ratio 1.61 (95 % CI 1.56–1.65) | 08 → W10 |
| Laboratory sample | 1,898 yellowfin, 96 sampling days; daily totals matched on all days | L01 → L01_lab_QC |

## Size composition (Objective 1, Sections 4.2 and 5.2)

| Result | Value | Script → table |
|---|---|---|
| Below L50 = 101.7 cm FL | 95.8 % catch-weighted; 82.3 % unweighted; 95.6 % capped weights; 87.1 % raised to vessel-day | 04 → T02w, T03 |
| Below 75 cm FL (sensitivity L50) | 66.6 % catch-weighted | 04 → T03 |
| Mean / median, catch-weighted | 71.2 / 69.8 cm FL | 04 → T02w |
| Mean ± SD, unweighted | 79.1 ± 22.1 cm FL; range 19–237 | 04 → T02 |

## Variation in time and space (Objective 3, Sections 4.3 and 5.3)

| Result | Value | Script → table |
|---|---|---|
| Fishing seasons (Kruskal–Wallis) | H = 643, p < 0.001, ε² = 0.030 | 05 → T07 |
| Monsoon seasons / months | H = 346 (ε² = 0.016) / H = 500 (ε² = 0.023) | 05 → T07 |
| Season mean length, catch-weighted | 65.3 cm (2012/13) → 74.6 cm (2017/18) | 04 → T02w |
| Trend in mean length, with vessel | +3.48 cm per season (95 % CI 0.30–6.66; wild cluster bootstrap p = 0.011) | 05 → T09g |
| Juvenile share by season | 92.3–98.3 % | 10 → T11f |
| Maritime zones | > 95 % juveniles in every zone | 06, 12 → C14 |

## Growth, age and mortality (Objective 2, Sections 4.4, 4.6, 5.4 and 5.5)

| Result | Value | Script → table |
|---|---|---|
| ELEFAN, L∞ and K free (Python run A) | L∞ 132.8 cm FL, K 0.413 yr⁻¹, φ′ 3.86 (exploratory) | 07 → G01 |
| ELEFAN in TropFishR | L∞ 160.5 cm FL, K 0.17 yr⁻¹, φ′ 3.64 (exploratory) | R07 → R07_TropFishR_growth |
| Growth used | Farley et al. (2023): L∞ 169.8 cm FL, K 0.35 yr⁻¹ | cbop_config |
| Catch in first two years of life | 93 % (age 0: 21.6 %, age 1: 71.6 %) | 07b → A02 |
| Total mortality Z | 1.48 yr⁻¹ (95 % CI 1.32–1.64) | 09 → H03 |
| M (IOTC 2024) / F / E | 0.70 / 0.78 yr⁻¹ / 0.53 (E 0.26–0.76 across M options) | 09 → H02, TH01 |
| BLICC (Bayesian length-interval catch curve) | F/K 5.01 (90 % CrI 3.90–6.24); F ≈ 1.75 yr⁻¹; SPR 1.5 % (0.8–3.0 %) | R14 → R14_BLICC_summary |

## Length-based indicators (Sections 4.7 and 5.6)

| Result | Value | Script → table |
|---|---|---|
| Pmat / Popt / Pmega (Froese 2004) | 4.2 % / 2.6 % / 0.6 % | 10 → T11 |
| Pmat with L50 = 75 cm FL | 33.4 % catch-weighted | 10 → T11 |
| Lopt; Lc/Lmat; Lmean/Lopt | 118.9 cm FL; 0.56; 0.62 | 10 → T11b, T11e |

## Laboratory relationships (Objective 2, Sections 4.5, 4.9 and 5.7)

| Result | Value | Script → table |
|---|---|---|
| Curved to straight FL | SFL = 0.781 + 0.9326 · CFL | L02 → L02_lab_morphometrics |
| Length–weight | W = 1.684 × 10⁻⁵ · SFL^3.040 (b 95 % CI 3.024–3.055; n = 1,887) | L03 → L03_lab_length_weight |
| Sex ratio | F:M = 0.60:1 (n = 1,880 sexed) | L04 → L04_lab_reproduction |
| Maturity | 14 mature fish (0.7 %); indicative L50 95.2 cm SFL | L04 → L04_lab_reproduction |
| GSI | mean 0.094 % (n = 1,767); higher in females (p < 0.001) | L04 → L04_lab_reproduction |

## Validation

| Check | Result | Script → table |
|---|---|---|
| Python vs R, all scripts | 1,559 matched, 0 differed, 162 information only (1,721 values) | R99 → R_vs_Python_check.xlsx |
