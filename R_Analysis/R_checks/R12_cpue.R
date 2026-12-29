# =====================================================================================================
# R12_cpue.R  -  checks Python script 12 (nominal and standardised CPUE, IOTC-format tables, size categories)
#
#   Sets table: every fishing set of the observed vessels (all species, fishing activity, study period); sets with
#   no yellowfin count as zero catch.
#   C01 / C03 / C06 / C07  nominal CPUE by fishing season, month, province, maritime zone: sets, fishing days,
#                          yellowfin per 1,000 sets and per 100 fishing days, % sets with yellowfin, % juveniles,
#                          catch-weighted mean length
#   C11 / C12  IOTC-format totals;  C14 / C15  size categories by maritime zone and 5-degree cell
#   C13  standardised CPUE, delta-lognormal model (season + month + area + vessel [+ log net length]):
#        (a) replicated exactly (logistic part by the same ridge-penalised IRLS, lognormal part by lm);
#        (b) refitted with R's own glm() (no ridge) as an independent INFO check;
#        bootstrap CI over vessels recomputed as INFO (random numbers differ).
#   (5 Dec 2026) every CPUE in kg also with the length-based catch weight TW_calc_kg (recomputed in R; C01, C11, C13).
# =====================================================================================================
source("R00_setup.R")
start_script("R12", "Nominal and standardised CPUE, IOTC tables (Python script 12)")
obs <- load_observer(); rec <- obs$rec; lng <- obs$lng
rec$TW_calc_R <- calc_catch_weight(rec, lng)$TW_calc_kg      # length-based catch weight, recomputed in R
allrec <- load_all_species()
N_BOOT_GLM <- 200

step("sets table (effort)", {
  a <- allrec[allrec$is_fishing_activity & !is.na(allrec$Fishing_Date) &
                allrec$Fishing_Date >= as.Date(CFG$START_DATE) & allrec$Fishing_Date <= as.Date(CFG$END_DATE), ]
  first_nn <- function(v) { v <- v[!is.na(v)]; if (length(v)) v[1] else NA }
  ids <- unique(a$set_id)
  f1 <- function(col, fun = first_nn) { r <- tapply(a[[col]], a$set_id, fun); r[ids] }
  SETS <- data.frame(set_id = ids, fishing_day_id = as.character(f1("fishing_day_id")), trip_id = as.character(f1("trip_id")),
                      Reg_no = as.character(f1("Reg_no")), fishing_season = as.character(f1("fishing_season")),
                      year = as.numeric(f1("year")), month = as.numeric(f1("month")),
                      monsoon_season = as.character(f1("monsoon_season")), province = as.character(f1("province")),
                      maritime_zone = as.character(f1("maritime_zone")), lat = as.numeric(f1("lat")), lon = as.numeric(f1("lon")))
  if ("Length_Net_km_New" %in% names(a))
    SETS$net_km <- as.numeric(f1("Length_Net_km_New", function(v) if (all(is.na(v))) NA else max(v, na.rm = TRUE)))
  r_ <- rec[rec$set_id %in% ids, ]
  SETS$yft_n <- getv(tapply(r_$TN_Count, r_$set_id, sum, na.rm = TRUE), ids)
  SETS$yft_kg <- getv(tapply(r_$TW_kg, r_$set_id, sum, na.rm = TRUE), ids)
  SETS$yft_kg_calc <- getv(tapply(r_$TW_calc_R, r_$set_id, sum, na.rm = TRUE), ids)
  SETS$has_yft <- SETS$yft_n > 0
  cat(sprintf("  sets: %d, fishing days: %d, sets with yellowfin: %d\n", nrow(SETS), n_distinct(SETS$fishing_day_id), sum(SETS$has_yft)))
  c01_ <- read_py("C01_cpue_by_fishing_season")
  chk("sets table", "sets with a fishing season (sum of C01)", if (is.null(c01_)) NA else sum(as.numeric(c01_$sets), na.rm = TRUE),
      sum(!is.na(SETS$fishing_season)))
})

cpue_rows <- function(by, py, section, levels_ = NULL, cols = NULL) {
  if (is.null(py)) { chk(section, "Python table", NA, 1); return(invisible()) }
  lv_all <- if (is.null(levels_)) py[[1]] else levels_
  out <- list()
  for (lv in lv_all) {
    m <- SETS[[by]] %in% lv; ml <- lng[[by]] %in% lv
    s <- SETS[m, ]; wl <- lng$w_catch[ml]; xl <- lng$FL_cm[ml]
    r <- c(vessels = n_distinct(s$Reg_no), trips = n_distinct(s$trip_id), sets = nrow(s), fishing_days = n_distinct(s$fishing_day_id),
           sets_with_yft = sum(s$has_yft), yft_n = sum(s$yft_n), yft_kg = sum(s$yft_kg),
           pct_sets_with_yft = 100 * mean(s$has_yft), yft_n_per_1000_sets = 1000 * sum(s$yft_n) / nrow(s),
           yft_kg_per_1000_sets = 1000 * sum(s$yft_kg) / nrow(s),
           yft_n_per_100_fishing_days = 100 * sum(s$yft_n) / n_distinct(s$fishing_day_id),
           yft_kg_calc = sum(s$yft_kg_calc), yft_kg_calc_per_1000_sets = 1000 * sum(s$yft_kg_calc) / nrow(s),
           yft_kg_calc_per_100_fishing_days = 100 * sum(s$yft_kg_calc) / n_distinct(s$fishing_day_id),
           calc_over_reported_kg = sum(s$yft_kg_calc) / sum(s$yft_kg),
           fish_measured = sum(ml), pct_juveniles_catch_weighted = wshare(xl < L50, wl),
           mean_FL_catch_weighted = wmean(xl, wl), median_FL_catch_weighted = wquantile(xl, wl, 0.5))
    if (!is.null(SETS$net_km)) {
      k <- s$net_km > 0 & !is.na(s$net_km)
      r[["yft_kg_per_1000_km_net"]] <- 1000 * sum(s$yft_kg[k]) / sum(s$net_km[k])
    }
    use <- if (is.null(cols)) names(r) else intersect(cols, names(r))
    for (nm in use) chk(section, paste(lv, "|", nm), pyv(py, nm, row = lv), r[[nm]], digits = 2, rel = 1e-6)
    out[[as.character(lv)]] <- data.frame(group = lv, t(r), check.names = FALSE)
  }
  do.call(rbind, out)
}

step("C01 nominal CPUE by fishing season", {
  R01 <- cpue_rows("fishing_season", read_py("C01_cpue_by_fishing_season"), "C01 by fishing season")
  save_r_table(R01, "R12_C01_cpue_by_fishing_season")
})
step("C03 nominal CPUE by month", cpue_rows("month", read_py("C03_cpue_by_month"), "C03 by month",
     cols = c("sets", "yft_n_per_1000_sets", "yft_kg_per_1000_sets", "pct_juveniles_catch_weighted")))
step("C06 nominal CPUE by province", cpue_rows("province", read_py("C06_cpue_by_province"), "C06 by province",
     cols = c("sets", "yft_n_per_1000_sets", "yft_kg_per_1000_sets", "pct_juveniles_catch_weighted", "mean_FL_catch_weighted")))
step("C07 nominal CPUE by maritime zone", cpue_rows("maritime_zone", read_py("C07_cpue_by_maritime_zone"), "C07 by maritime zone",
     cols = c("sets", "yft_n_per_1000_sets", "yft_kg_per_1000_sets", "pct_juveniles_catch_weighted", "mean_FL_catch_weighted")))

step("C11 / C12 IOTC-format totals", {
  C11 <- read_py("C11_catch_effort_IOTC_format_1deg_month"); C12 <- read_py("C12_size_frequency_IOTC_format_5deg_month_SFL")
  s <- SETS[!is.na(SETS$lat) & !is.na(SETS$lon), ]
  chk("C11 catch and effort, 1 degree x month", "sets", if (is.null(C11)) NA else sum(C11$sets), nrow(s))
  chk("C11 catch and effort, 1 degree x month", "yellowfin (number)", if (is.null(C11)) NA else sum(C11$yft_number), sum(s$yft_n), digits = 2)
  chk("C11 catch and effort, 1 degree x month", "yellowfin (kg)", if (is.null(C11)) NA else sum(C11$yft_kg), sum(s$yft_kg), tol = 0.01 * nrow(s))
  chk("C11 catch and effort, 1 degree x month", "yellowfin, length-based (kg)",
      if (is.null(C11) || is.null(C11$yft_kg_length_based)) NA else sum(C11$yft_kg_length_based), sum(s$yft_kg_calc), tol = 0.01 * nrow(s))
  chk("C11 catch and effort, 1 degree x month", "cells x months",
      if (is.null(C11)) NA else nrow(C11), nrow(unique(data.frame(s$year, s$month, floor(s$lat), floor(s$lon)))))
  l5 <- lng[!is.na(lng$lat) & !is.na(lng$lon), ]
  chk("C12 size frequency, 5 degree x month", "fish measured", if (is.null(C12)) NA else sum(C12$fish_measured), nrow(l5))
  chk("C12 size frequency, 5 degree x month", "raised fish", if (is.null(C12)) NA else sum(C12$raised_fish), sum(l5$w_catch),
      tol = if (is.null(C12)) 1 else 0.05 * nrow(C12) + 1)
})

size_comp <- function(d) {
  w <- d$w_catch; sc <- cut(d$FL_cm, CFG$SIZE_EDGES, right = FALSE, labels = CFG$SIZE_NAMES)
  r <- c(fish_measured = nrow(d), "fish_in_catch_raised" = sum(w))
  for (c_ in CFG$SIZE_NAMES) r[[paste0("% ", c_, " cm (catch-weighted)")]] <- 100 * sum(w[sc %in% c_]) / sum(w)
  r[["% juveniles (< L50, catch-weighted)"]] <- wshare(d$FL_cm < L50, w)
  r[["mean FL (catch-weighted)"]] <- wmean(d$FL_cm, w)
  r
}
step("C14 size categories by maritime zone", {
  C14 <- read_py("C14_size_categories_by_maritime_zone")
  if (!is.null(C14)) for (z in C14[[1]]) {
    r <- size_comp(lng[lng$maritime_zone %in% z, ])
    for (nm in names(r)) chk("C14 size categories by zone", paste(z, "|", nm), pyv(C14, nm, row = z), r[[nm]], digits = 2)
  }
})
step("C15 size categories by 5-degree cell", {
  C15 <- read_py("C15_size_categories_by_5deg_cell")
  l5 <- lng[!is.na(lng$lat) & !is.na(lng$lon), ]
  k5 <- paste(floor(l5$lat / 5) * 5, floor(l5$lon / 5) * 5)
  if (!is.null(C15)) {
    worst <- 0
    for (j in seq_len(nrow(C15))) {
      r <- size_comp(l5[k5 == paste(C15$clat_5[j], C15$clon_5[j]), ])
      worst <- max(worst, abs(r[["fish_measured"]] - C15$fish_measured[j]),
                   abs(r[["% juveniles (< L50, catch-weighted)"]] - C15[["% juveniles (< L50, catch-weighted)"]][j]), na.rm = TRUE)
    }
    chk("C15 size categories by 5-degree cell", "cells", nrow(C15), length(unique(k5)))
    chk("C15 size categories by 5-degree cell", "largest |difference| (fish measured or % juveniles)", 0, worst, tol = 0.006)
  }
})

# ---------------------------------------------------------------- C13 standardised CPUE (delta-lognormal)
MONTH_NAME <- c(`8` = "Aug", `9` = "Sep", `10` = "Oct", `11` = "Nov", `12` = "Dec", `1` = "Jan", `2` = "Feb", `3` = "Mar",
                `4` = "Apr", `5` = "May")
# design matrix exactly as glm_design() in cbop_config.py: intercept, then for each factor one dummy per level except
# the most common level (levels in code-point order), then numeric columns
design <- function(d_new, d_ref, factors, numeric = character(0)) {
  cols <- list(rep(1, nrow(d_new))); nms <- "intercept"
  for (f in factors) {
    v <- as.character(d_ref[[f]]); v[is.na(v)] <- "nan"
    tb <- table(v); ref <- names(tb)[order(-as.numeric(tb), match(names(tb), unique(v)))][1]
    lev <- setdiff(sort(unique(v), method = "radix"), ref)
    vn <- as.character(d_new[[f]]); vn[is.na(vn)] <- "nan"
    for (l in lev) { cols[[length(cols) + 1]] <- as.numeric(vn == l); nms <- c(nms, paste0(f, "[", l, "]")) }
  }
  for (f in numeric) { cols[[length(cols) + 1]] <- as.numeric(d_new[[f]]); nms <- c(nms, f) }
  X <- do.call(cbind, cols); colnames(X) <- nms; X
}
# logistic regression by IRLS with a small ridge penalty, exactly as logit_irls() in cbop_config.py
logit_irls <- function(X, y, ridge = 1e-3, maxit = 100, tol = 1e-8) {
  beta <- rep(0, ncol(X)); P <- diag(ridge, ncol(X)); P[1, 1] <- 0
  for (it in seq_len(maxit)) {
    eta <- pmin(pmax(drop(X %*% beta), -30), 30); p <- 1 / (1 + exp(-eta))
    W <- p * (1 - p) + 1e-12; z <- eta + (y - p) / (p * (1 - p) + 1e-12)
    new <- drop(solve(crossprod(X, X * W) + P, crossprod(X, W * z)))
    if (max(abs(new - beta)) < tol) { beta <- new; break }
    beta <- new
  }
  beta
}
FACT_C <- c("fishing_season", "month_cat", "area", "Reg_no")

delta_index <- function(d, resp, numeric_, seasons, use_glm = FALSE) {
  X <- design(d, d, FACT_C, numeric_)
  pos <- d[[resp]] > 0
  if (use_glm) {                      # R's own logistic regression (no ridge penalty): independent check
    fit_b <- suppressWarnings(stats::glm.fit(X, as.numeric(pos), family = stats::binomial()))
    bl <- fit_b$coefficients; bl[is.na(bl)] <- 0
  } else bl <- logit_irls(X, as.numeric(pos))
  Xp <- X[pos, , drop = FALSE]; yl <- log(d[[resp]][pos])
  fl <- stats::lm.fit(Xp, yl); bp <- fl$coefficients; bp[is.na(bp)] <- 0
  s2 <- sum(fl$residuals^2) / max(length(yl) - fl$rank, 1)
  out <- setNames(numeric(length(seasons)), seasons)
  for (s_ in seasons) {
    d2 <- d; d2$fishing_season <- s_
    X2 <- design(d2, d, FACT_C, numeric_)
    p_ <- 1 / (1 + exp(-pmin(pmax(drop(X2 %*% bl), -30), 30)))
    out[[s_]] <- 1000 * mean(p_ * exp(drop(X2 %*% bp) + s2 / 2))
  }
  list(index = out, s2 = s2, ppos = mean(pos))
}

step("C13 standardised CPUE (delta-lognormal)", {
  C13 <- read_py("C13_standardised_cpue_by_fishing_season")
  sd <- SETS
  use_zone <- mean(!is.na(sd$maritime_zone)) > 0.5 && n_distinct(sd$maritime_zone) > 1
  sd$area <- if (use_zone) sd$maritime_zone else sd$province
  sd$area[is.na(sd$area)] <- "unknown"
  sd$month_cat <- unname(MONTH_NAME[as.character(sd$month)])
  numeric_ <- character(0)
  if (!is.null(sd$net_km) && mean(sd$net_km > 0 & !is.na(sd$net_km)) >= 0.7) {
    sd <- sd[sd$net_km > 0 & !is.na(sd$net_km), ]; sd$log_net_km <- log(sd$net_km); numeric_ <- "log_net_km"
  }
  seasons <- sort(unique(sd$fishing_season), method = "radix")
  cat(sprintf("  model sets: %d, vessels: %d, area = %s%s\n", nrow(sd), n_distinct(sd$Reg_no),
              if (use_zone) "maritime zone" else "province", if (length(numeric_)) ", + log net length" else ""))
  out <- list()
  set.seed(2026)
  for (resp in list(c("yft_kg", "kg"), c("yft_kg_calc", "kg (length-based)"), c("yft_n", "number"))) {
    ex <- delta_index(sd, resp[1], numeric_, seasons)
    gl <- tryCatch(delta_index(sd, resp[1], numeric_, seasons, use_glm = TRUE), error = function(e) NULL)
    nom <- 1000 * tapply(sd[[resp[1]]], sd$fishing_season, mean)
    # vessel bootstrap (INFO): vessels resampled with replacement and relabelled, model refitted
    ves <- unique(sd$Reg_no); boots <- matrix(NA, N_BOOT_GLM, length(seasons), dimnames = list(NULL, seasons))
    for (b in seq_len(N_BOOT_GLM)) {
      pick <- sample(ves, length(ves), replace = TRUE)
      db <- do.call(rbind, lapply(seq_along(pick), function(i) { x <- sd[sd$Reg_no == pick[i], ]; x$Reg_no <- paste0(pick[i], "#", i); x }))
      if (n_distinct(db$fishing_season) < 2) next
      eb <- tryCatch(delta_index(db, resp[1], numeric_, seasons)$index, error = function(e) NULL)
      if (!is.null(eb)) for (s_ in seasons) if (any(db$fishing_season == s_)) boots[b, s_] <- eb[[s_]]
    }
    for (s_ in seasons) {
      i <- if (is.null(C13)) integer(0) else which(C13$catch_unit == resp[2] & C13$fishing_season == s_)
      g <- function(col) if (length(i)) C13[[col]][i[1]] else NA
      lab <- paste(resp[2], s_)
      chk("C13 standardised CPUE", paste(lab, "| sets"), g("sets"), sum(sd$fishing_season == s_))
      chk("C13 standardised CPUE", paste(lab, "| nominal per 1,000 sets"), g("nominal_per_1000_sets"), nom[[s_]], digits = 3, rel = 1e-6)
      chk("C13 standardised CPUE", paste(lab, "| standardised per 1,000 sets"), g("standardised_per_1000_sets"), ex$index[[s_]],
          digits = 3, rel = 1e-5)
      if (!is.null(gl)) chk("C13 standardised CPUE", paste(lab, "| standardised, R glm without ridge"), g("standardised_per_1000_sets"),
                            gl$index[[s_]], kind = "info", note = "R's own glm (no ridge penalty): should be close")
      bb <- boots[, s_]; bb <- bb[is.finite(bb)]
      if (length(bb) > 10) {
        chk("C13 standardised CPUE", paste(lab, "| 95% CI low (vessel bootstrap)"), g("std_CI95_low"), stats::quantile(bb, 0.025), kind = "info")
        chk("C13 standardised CPUE", paste(lab, "| 95% CI high (vessel bootstrap)"), g("std_CI95_high"), stats::quantile(bb, 0.975), kind = "info")
      }
      out[[length(out) + 1]] <- data.frame(catch_unit = resp[2], fishing_season = s_, sets = sum(sd$fishing_season == s_),
        nominal_per_1000_sets = nom[[s_]], standardised_per_1000_sets = ex$index[[s_]],
        standardised_R_glm = if (is.null(gl)) NA else gl$index[[s_]],
        CI95_low = if (length(bb) > 10) stats::quantile(bb, 0.025) else NA, CI95_high = if (length(bb) > 10) stats::quantile(bb, 0.975) else NA)
    }
    chk("C13 standardised CPUE", paste(resp[2], "| lognormal sigma^2"), if (is.null(C13)) NA else
          C13$lognormal_sigma2_all_seasons[C13$catch_unit == resp[2]][1], ex$s2, digits = 3, rel = 1e-5)
  }
  R13 <- do.call(rbind, out)
  save_r_table(R13, "R12_C13_standardised_cpue")
  saveRDS(list(sets = sd, factors = FACT_C, numeric = numeric_, result = R13), file.path(R_MOD, "R12_C13_delta_lognormal_inputs.rds"))
  R13$nominal_rel <- NA; R13$std_rel <- NA; R13$lo_rel <- NA; R13$hi_rel <- NA
  for (u in unique(R13$catch_unit)) {
    m <- R13$catch_unit == u
    R13$nominal_rel[m] <- R13$nominal_per_1000_sets[m] / mean(R13$nominal_per_1000_sets[m])
    R13$std_rel[m] <- R13$standardised_per_1000_sets[m] / mean(R13$standardised_per_1000_sets[m])
    R13$lo_rel[m] <- R13$CI95_low[m] / mean(R13$standardised_per_1000_sets[m])
    R13$hi_rel[m] <- R13$CI95_high[m] / mean(R13$standardised_per_1000_sets[m])
  }
  pk <- R13[R13$catch_unit == "number", ]   # numbers, as Python C_F05 (crew weights biased low; kg in table)
  p <- ggplot(pk, aes(fishing_season, group = 1)) +
    geom_ribbon(aes(ymin = lo_rel, ymax = hi_rel), fill = "#5b9bd5", alpha = 0.2, na.rm = TRUE) +
    geom_line(aes(y = std_rel, colour = "standardised (delta-lognormal)"), linewidth = 0.9) +
    geom_point(aes(y = std_rel, colour = "standardised (delta-lognormal)"), size = 2) +
    geom_line(aes(y = nominal_rel, colour = "nominal"), linetype = 2) + geom_point(aes(y = nominal_rel, colour = "nominal"), shape = 1, size = 2) +
    geom_hline(yintercept = 1, linetype = 3) +
    scale_colour_manual(values = c("standardised (delta-lognormal)" = "#5b9bd5", nominal = "#f28e5b")) +
    labs(x = "Fishing season (Aug-May)", y = "Relative CPUE (fish per set; mean = 1)", colour = NULL,
         title = "Nominal and standardised CPUE, yellowfin numbers (R)", subtitle = "Band = 95% CI over vessels (resampled)") +
    theme_yft + theme(plot.subtitle = element_text(size = 8))
  save_fig(p, "R12_F01_standardised_cpue")
})

save_checks()
