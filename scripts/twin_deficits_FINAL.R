
# =====================================================================
# TWIN DEFICITS: G7 (U.S. focal case) -- FINAL STANDALONE SCRIPT
# Data: IMF WEO annual (fiscal balance, current account, national
#       saving, investment) + BIS REER (narrow indices) via FRED (annual)
# Run top to bottom. Needs these CSVs in DIR:
#   - the WEO files (FD, CA, saving, and the NID_NGDP investment file)
#   - fredgraph-2.csv  (7 BIS REER columns)
# Fixes vs. earlier version:
#   1. Main model no longer uses mechanical "psav" (sav - fd).
#      Offset decomposition (CA, private-saving proxy, investment on FD)
#      shows WHERE a fiscal deficit goes.
#   2. Tests whether the FD-CA link changed after 2012 (per country and
#      pooled), with and without 2009 and 2020.
#   3. One balanced panel (BAL_START-2024), no duplicate tables.
#   4. ADF tests; bivariate first-difference model reported.
# Changes in this version:
#   5. brkx_pre_p added: p-value for the pre-2012 slope when 2009 and
#      2020 are excluded (fills the "(---)" cells in Table 2).
#   6. Graph 8 (offset decomposition): country labels shortened
#      ("U.K.") and cex.names set so no label is dropped by barplot().
# =====================================================================
library(sandwich)
library(lmtest)
library(tseries)

# ---------------------------------------------------------------------
# 0. SETTINGS
# ---------------------------------------------------------------------
DIR         <- file.path("data", "raw")
OUT <- "results"
FIG <- "figures"
dir.create(OUT, showWarnings = FALSE)
dir.create(FIG, showWarnings = FALSE)
REER_FILE   <- "fredgraph-2.csv"
LAST_ACTUAL <- 2024     # check in WEO whether 2024 is actual or estimate
BAL_START   <- 1993     # balanced panel start (Germany limits this)
SPLIT       <- 2012     # post-period starts here
DROP_YRS    <- c(2009, 2020)
WINDOW      <- 20
NW_LAG      <- 2
SAVE_PLOTS  <- TRUE     # also writes PDFs into DIR

FD_CODE  <- "GGXCNL_NGDP"  # General government net lending/borrowing, % GDP
CA_CODE  <- "BCA_NGDPD"    # Current account balance, % GDP
SAV_CODE <- "NGSD_NGDP"    # Gross national saving, % GDP
INV_CODE <- "NID_NGDP"     # Total investment (gross capital formation), % GDP

id_map <- c(RNUSBIS = "USA", RNDEBIS = "DEU", RNJPBIS = "JPN", RNGBBIS = "GBR",
            RNFRBIS = "FRA", RNITBIS = "ITA", RNCABIS = "CAN")
nice_names <- c(USA = "U.S.", DEU = "Germany", JPN = "Japan", GBR = "United Kingdom",
                FRA = "France", ITA = "Italy", CAN = "Canada")
short_names <- nice_names; short_names["GBR"] <- "U.K."   # for bar-chart axis labels

# ---------------------------------------------------------------------
# 1. LOAD WEO DATA (any CSV in DIR with a SERIES_CODE column)
# ---------------------------------------------------------------------
read_weo <- function(path) {
  x <- read.csv(path, check.names = FALSE, fileEncoding = "UTF-8-BOM",
                stringsAsFactors = FALSE)
  if (!"SERIES_CODE" %in% names(x)) stop("not a WEO file")
  yrs <- names(x)[grepl("^[0-9]{4}$", names(x))]
  do.call(rbind, lapply(seq_len(nrow(x)), function(i) {
    p <- strsplit(x$SERIES_CODE[i], ".", fixed = TRUE)[[1]]
    data.frame(iso = p[1], indicator = p[2], year = as.numeric(yrs),
               value = suppressWarnings(as.numeric(unlist(x[i, yrs]))),
               src = basename(path), stringsAsFactors = FALSE)
  }))
}

csvs <- list.files(DIR, pattern = "\\.csv$", full.names = TRUE)
csvs <- csvs[!grepl("twin_deficits_|fredgraph", basename(csvs))]
parts <- lapply(csvs, function(f) try(read_weo(f), silent = TRUE))
parts <- parts[!sapply(parts, function(z) inherits(z, "try-error"))]
all_long <- do.call(rbind, parts)
cat("WEO files used:\n"); print(unique(all_long$src))

# Duplicate series across files: keep non-missing value, report conflicts
key <- paste(all_long$iso, all_long$indicator, all_long$year)
dups <- all_long[key %in% key[duplicated(key)] & !is.na(all_long$value), ]
if (nrow(dups) > 0) {
  rng <- aggregate(value ~ iso + indicator + year, dups, function(v) diff(range(v)))
  cat("\nSeries/years appearing in several files with DIFFERENT values (>0.01):\n")
  print(rng[rng$value > 0.01, ], row.names = FALSE)
  if (any(rng$value > 0.01)) stop("Conflicting WEO observations; resolve before fitting.")
}
all_long <- all_long[order(is.na(all_long$value)), ]
all_long <- all_long[!duplicated(paste(all_long$iso, all_long$indicator, all_long$year)), ]

need <- c(FD_CODE, CA_CODE, SAV_CODE)
stopifnot(all(need %in% all_long$indicator))
has_inv <- INV_CODE %in% all_long$indicator
if (!has_inv) cat("\nNOTE: no", INV_CODE, "found -> offset decomposition skipped.\n")

pick <- function(code, nm) {
  z <- all_long[all_long$indicator == code, c("iso", "year", "value")]
  names(z)[3] <- nm; z
}
panel <- merge(pick(FD_CODE, "fd"), pick(CA_CODE, "ca"), by = c("iso", "year"))
panel <- merge(panel, pick(SAV_CODE, "sav"), by = c("iso", "year"), all.x = TRUE)
if (has_inv) panel <- merge(panel, pick(INV_CODE, "inv"), by = c("iso", "year"), all.x = TRUE) else panel$inv <- NA_real_
panel <- panel[panel$year <= LAST_ACTUAL, ]

# "psav" = national saving minus fiscal balance = private saving + public
# investment (a PROXY, not true private saving). Used only in decomposition.
panel$psav <- panel$sav - panel$fd

# ---------------------------------------------------------------------
# 2. REER (FRED annual) -> log change (%) and 1-year lag
# ---------------------------------------------------------------------
stopifnot(all(unique(panel$iso) %in% id_map))
reer_raw <- read.csv(file.path(DIR, REER_FILE), stringsAsFactors = FALSE)
reer_raw$year <- as.numeric(substr(reer_raw$observation_date, 1, 4))
reer_long <- do.call(rbind, lapply(names(id_map), function(s)
  data.frame(iso = id_map[[s]], year = reer_raw$year, reer = reer_raw[[s]])))

panel <- merge(panel, reer_long, by = c("iso", "year"), all.x = TRUE)
panel <- panel[order(panel$iso, panel$year), ]
panel$reer_pct    <- ave(log(panel$reer), panel$iso, FUN = function(z) c(NA, diff(z))) * 100
panel$reer_pct_l1 <- ave(panel$reer_pct,  panel$iso, FUN = function(z) c(NA, head(z, -1)))
panel$country <- nice_names[panel$iso]

ok <- complete.cases(panel[, c("fd", "ca", "psav", "reer", "reer_pct", "reer_pct_l1")])
panel <- panel[ok, ]
panel <- panel[order(panel$iso, panel$year), ]

cat("\nUnbalanced panel coverage:\n")
print(aggregate(year ~ iso, panel, function(y) paste(min(y), "-", max(y), "n =", length(y))))

bal <- panel[panel$year >= BAL_START, ]
cnt <- table(bal$iso)
cat("\nBALANCED panel", BAL_START, "-", LAST_ACTUAL, "observations per country:\n"); print(cnt)
stopifnot(setequal(names(cnt), unname(id_map)), all(cnt == LAST_ACTUAL - BAL_START + 1),
          all(vapply(split(bal$year, bal$iso), function(y) identical(as.integer(sort(y)), seq.int(BAL_START, LAST_ACTUAL)), logical(1))))
write.csv(bal, file.path("data", "processed", "twin_deficits_balanced_panel.csv"), row.names = FALSE)

isos <- c("USA", setdiff(unique(bal$iso), "USA"))  # U.S. first

# ---------------------------------------------------------------------
# 3. HELPERS
# ---------------------------------------------------------------------
nw <- function(m) coeftest(m, vcov. = NeweyWest(m, lag = NW_LAG, prewhite = FALSE))
cf <- function(m, v) {
  t <- nw(m)
  if (v %in% rownames(t)) c(est = unname(t[v, 1]), p = unname(t[v, 4])) else c(est = NA, p = NA)
}
make_dd <- function(d) {
  d <- d[order(d$year), ]
  dd <- data.frame(year = d$year[-1], dca = diff(d$ca), dfd = diff(d$fd),
                   dpsav = diff(d$psav), dinv = diff(d$inv),
                   reer = d$reer_pct[-1], reer1 = d$reer_pct_l1[-1], iso = d$iso[-1])
  dd$post <- as.numeric(dd$year >= SPLIT)
  dd
}

# ---------------------------------------------------------------------
# 4. ADF TESTS
# ---------------------------------------------------------------------
adf_tab <- do.call(rbind, lapply(isos, function(i) {
  d <- bal[bal$iso == i, ]; d <- d[order(d$year), ]
  data.frame(iso = i,
             ca_levels_p = suppressWarnings(adf.test(d$ca)$p.value),
             fd_levels_p = suppressWarnings(adf.test(d$fd)$p.value),
             ca_diff_p   = suppressWarnings(adf.test(diff(d$ca))$p.value),
             fd_diff_p   = suppressWarnings(adf.test(diff(d$fd))$p.value))
}))
cat("\nADF p-values (small = stationary; levels often fail to reject):\n")
adf_print <- adf_tab
adf_print[, -1] <- round(adf_print[, -1], 3)
print(adf_print, row.names = FALSE)

# ---------------------------------------------------------------------
# 5. PER-COUNTRY MODELS (balanced panel)
# ---------------------------------------------------------------------
run_country <- function(d) {
  dd <- make_dd(d)
  lev <- d[order(d$year), ]
  mL <- lm(ca ~ fd, data = lev)                               # levels, bivariate
  mA <- lm(dca ~ dfd, data = dd)                              # FD, bivariate
  mB <- lm(dca ~ dfd + reer + reer1, data = dd)               # FD, main
  mC <- lm(dca ~ dfd * post + reer + reer1, data = dd)        # break
  mD <- lm(dca ~ dfd * post + reer + reer1,
           data = dd[!dd$year %in% DROP_YRS, ])               # break ex 2009/2020
  
  out <- data.frame(
    n = nrow(dd),
    lev_fd = cf(mL, "fd")["est"],      lev_p = cf(mL, "fd")["p"],
    biv_fd = cf(mA, "dfd")["est"],     biv_p = cf(mA, "dfd")["p"],
    main_fd = cf(mB, "dfd")["est"],    main_p = cf(mB, "dfd")["p"],
    main_reer = cf(mB, "reer")["est"], main_reer_p = cf(mB, "reer")["p"],
    brk_pre = cf(mC, "dfd")["est"],    brk_pre_p = cf(mC, "dfd")["p"],
    brk_chg = cf(mC, "dfd:post")["est"], brk_chg_p = cf(mC, "dfd:post")["p"],
    brkx_pre = cf(mD, "dfd")["est"],   brkx_pre_p = cf(mD, "dfd")["p"],   # NEW: Table 2 p-values
    brkx_chg = cf(mD, "dfd:post")["est"], brkx_chg_p = cf(mD, "dfd:post")["p"]
  )
  if (sum(!is.na(dd$dinv)) > 10) {
    # dca ~= dpsav + dfd - dinv  =>  b_ca ~= 1 + b_psav - b_inv
    b_ca <- cf(lm(dca ~ dfd, data = dd), "dfd")
    b_ps <- cf(lm(dpsav ~ dfd, data = dd), "dfd")
    b_in <- cf(lm(dinv ~ dfd, data = dd), "dfd")
    out$dec_ca <- b_ca["est"]; out$dec_psav <- b_ps["est"]; out$dec_psav_p <- b_ps["p"]
    out$dec_inv <- b_in["est"]; out$dec_inv_p <- b_in["p"]
    out$dec_check <- 1 + b_ps["est"] - b_in["est"]
  }
  out
}
res <- do.call(rbind, lapply(isos, function(i) cbind(iso = i, run_country(bal[bal$iso == i, ]))))
rownames(res) <- NULL

cat("\n######## PER-COUNTRY RESULTS: BALANCED PANEL", BAL_START, "-", LAST_ACTUAL, "########\n")
cat("(FD = first differences; brk_chg = change in FD effect after", SPLIT, ")\n")
tt <- t(round(as.matrix(res[, -1]), 3)); colnames(tt) <- res$iso
print(tt)
write.csv(res, file.path(OUT, "twin_deficits_final_results.csv"), row.names = FALSE)

# ---------------------------------------------------------------------
# 6. POOLED PANEL: country fixed effects, clustered SE (only 7 clusters:
#    treat p-values as indicative)
# ---------------------------------------------------------------------
dd_all <- do.call(rbind, lapply(isos, function(i) make_dd(bal[bal$iso == i, ])))
pool_fit <- function(dat, label) {
  m <- lm(dca ~ dfd * post + reer + reer1 + factor(iso), data = dat)
  ct <- coeftest(m, vcov. = vcovCL(m, cluster = dat$iso))
  cat("\nPOOLED FE,", label, "\n")
  print(round(ct[c("dfd", "post", "dfd:post"), ], 3))
}
pool_fit(dd_all, "all years")
pool_fit(dd_all[!dd_all$year %in% DROP_YRS, ], "excluding 2009 & 2020")
pool_fit(dd_all[dd_all$iso != "USA", ], "excluding U.S.")

# ---------------------------------------------------------------------
# 7. ROLLING CORRELATIONS (levels, unbalanced panel for more years)
# ---------------------------------------------------------------------
roll <- lapply(isos, function(i) {
  d <- panel[panel$iso == i, ]; d <- d[order(d$year), ]
  rc <- rep(NA_real_, nrow(d))
  if (nrow(d) >= WINDOW)
    for (j in WINDOW:nrow(d)) {
      idx <- (j - WINDOW + 1):j
      rc[j] <- cor(d$fd[idx], d$ca[idx])
    }
  data.frame(year = d$year, rc = rc)
})
names(roll) <- isos

# ---------------------------------------------------------------------
# 8. PLOTS (legends moved above the data so they do not overlap)
# ---------------------------------------------------------------------
start_plot <- function(name, w = 9, h = 11) if (SAVE_PLOTS) pdf(file.path(FIG, paste0(name, ".pdf")), width = w, height = h)
end_plot   <- function() if (SAVE_PLOTS) dev.off()
grid_par   <- function() par(mfrow = c(ceiling(length(isos) / 2), 2), mar = c(4, 4, 2.5, 4))
pad_up     <- function(r, f = 0.30) c(r[1], r[2] + f * diff(r))

two_line_panels <- function(name, ycols, cols, ltys, labs, ylab) {
  start_plot(name); grid_par()
  for (i in isos) {
    d <- panel[panel$iso == i, ]
    yl <- pad_up(range(unlist(d[ycols]), na.rm = TRUE))
    plot(d$year, d[[ycols[1]]], type = "l", col = cols[1], lwd = 2, lty = ltys[1],
         ylim = yl, xlab = "Year", ylab = ylab, main = nice_names[[i]])
    lines(d$year, d[[ycols[2]]], col = cols[2], lwd = 2, lty = ltys[2])
    abline(h = 0, lty = 3)
    legend("top", labs, col = cols, lty = ltys, lwd = 2, bty = "n", cex = 0.8, horiz = TRUE)
  }
  end_plot()
}

# Graph 1: fiscal balance & current account
two_line_panels("graph1_fd_ca", c("fd", "ca"), c("black", "red"), c(1, 1),
                c("Fiscal balance", "Current account"), "% of GDP")
grid_par()  # (re-draw to screen if PDFs were written)
for (i in isos) {
  d <- panel[panel$iso == i, ]
  plot(d$year, d$fd, type = "l", lwd = 2, ylim = pad_up(range(c(d$fd, d$ca))),
       xlab = "Year", ylab = "% of GDP", main = nice_names[[i]])
  lines(d$year, d$ca, col = "red", lwd = 2); abline(h = 0, lty = 3)
  legend("top", c("Fiscal balance", "Current account"), col = c("black", "red"),
         lty = 1, lwd = 2, bty = "n", cex = 0.8, horiz = TRUE)
}

# Graph 2: rolling correlations
draw_roll <- function() {
  par(mfrow = c(1, 1), mar = c(5, 4, 4, 9))
  cols <- hcl.colors(length(isos), "Dark 3")
  plot(NA, xlim = c(min(panel$year) + WINDOW - 1, LAST_ACTUAL), ylim = c(-1, 1),
       xlab = "Year", ylab = paste0(WINDOW, "-year rolling correlation (levels)"),
       main = "Fiscal balance vs current account balance")
  for (k in seq_along(isos)) lines(roll[[k]]$year, roll[[k]]$rc, col = cols[k],
                                   lwd = ifelse(isos[k] == "USA", 3.5, 1.8))
  abline(h = 0, lty = 2)
  legend("topright", inset = c(-0.32, 0), xpd = TRUE, legend = nice_names[isos],
         col = cols, lty = 1, lwd = 2, bty = "n", cex = 0.9)
}
start_plot("graph2_rolling_corr", 9, 6); draw_roll(); end_plot(); draw_roll()

# Graph 3: private-saving proxy vs fiscal balance
two_line_panels("graph3_psav_fd", c("psav", "fd"), c("blue", "darkred"), c(1, 2),
                c("Saving net of fiscal bal. (proxy)", "Fiscal balance"), "% of GDP")

# Graph 4: REER level
start_plot("graph4_reer"); grid_par()
for (i in isos) {
  d <- panel[panel$iso == i, ]
  plot(d$year, d$reer, type = "l", col = "darkgreen", lwd = 2, xlab = "Year",
       ylab = "REER index (up = appreciation)", main = nice_names[[i]])
  abline(h = 100, lty = 3)
}
end_plot()

# Graph 5: current account vs REER (dual axis)
start_plot("graph5_ca_reer"); grid_par()
for (i in isos) {
  d <- panel[panel$iso == i, ]
  plot(d$year, d$ca, type = "l", col = "red", lwd = 2, xlab = "Year",
       ylab = "Current account (% GDP)", main = nice_names[[i]],
       ylim = pad_up(range(d$ca)))
  abline(h = 0, lty = 3)
  legend("top", c("Current account", "REER"), col = c("red", "darkgreen"),
         lty = c(1, 2), lwd = 2, bty = "n", cex = 0.8, horiz = TRUE)
  par(new = TRUE)
  plot(d$year, d$reer, type = "l", col = "darkgreen", lwd = 2, lty = 2,
       axes = FALSE, xlab = "", ylab = "")
  axis(4, col.axis = "darkgreen")
  mtext("REER index", side = 4, line = 2.5, cex = 0.7, col = "darkgreen")
}
end_plot()

par(mfrow = c(1, 1), mar = c(5, 4, 4, 2))
cat("\nDone. Outputs in DIR: twin_deficits_balanced_panel.csv, twin_deficits_final_results.csv",
    if (SAVE_PLOTS) ", graph*.pdf" else "", "\n")

# ---------------------------------------------------------------------
# 9. EXTRA GRAPHS: saving, investment, offset decomposition
#    (draws on screen AND saves a PDF; NOTE: graphs 3-5 above only went
#     to PDF, so they are redrawn here)
# ---------------------------------------------------------------------
both <- function(name, fn, w = 9, h = 11) {
  if (SAVE_PLOTS) { pdf(file.path(FIG, paste0(name, ".pdf")), width = w, height = h); fn(); dev.off() }
  fn()
}
multi_line <- function(ycols, cols, ltys, labs, ylab) function() {
  grid_par()
  for (i in isos) {
    d <- panel[panel$iso == i, ]
    yl <- pad_up(range(unlist(d[ycols]), na.rm = TRUE), 0.35)
    plot(NA, xlim = range(d$year), ylim = yl, xlab = "Year", ylab = ylab, main = nice_names[[i]])
    for (k in seq_along(ycols)) lines(d$year, d[[ycols[k]]], col = cols[k], lwd = 2, lty = ltys[k])
    abline(h = 0, lty = 3)
    legend("top", labs, col = cols, lty = ltys, lwd = 2, bty = "n", cex = 0.75, ncol = 2)
  }
}

# Graph 3 (redraw): saving net of fiscal balance (proxy) vs fiscal balance
both("graph3_psav_fd", multi_line(c("psav", "fd"), c("blue", "darkred"), c(1, 2),
                                  c("Saving net of fiscal bal. (proxy)", "Fiscal balance"), "% of GDP"))

# Graph 6: investment vs fiscal balance
both("graph6_inv_fd", multi_line(c("inv", "fd"), c("purple", "darkred"), c(1, 2),
                                 c("Investment", "Fiscal balance"), "% of GDP"))

# Graph 7: national saving vs investment (gap = current account)
both("graph7_sav_inv", multi_line(c("sav", "inv"), c("blue", "orange3"), c(1, 1),
                                  c("National saving", "Investment"), "% of GDP"))

# Graph 8: where does a 1pp fiscal improvement go? (first-difference slopes)
#   dCA = dSaving - dInvestment, so CA response = saving response - investment response
draw_offset <- function() {
  par(mfrow = c(1, 1), mar = c(5, 4, 4, 1))
  m <- rbind("National saving response"    = 1 + res$dec_psav,
             "Investment (contribution, -)" = -res$dec_inv,
             "Current account response"     = res$dec_ca)
  colnames(m) <- short_names[res$iso]            # CHANGED: "U.K." so no label is dropped
  bp <- barplot(m, beside = TRUE, col = c("blue", "orange3", "red"),
                ylim = c(-0.6, 1), ylab = "Change per 1pp change in fiscal balance",
                main = "Where a fiscal change goes (first differences, 1993-2024)",
                cex.names = 0.9)                 # CHANGED: keeps all seven labels
  abline(h = 0)
  legend("topright", rownames(m), fill = c("blue", "orange3", "red"), bty = "n", cex = 0.8)
}
both("graph8_offset_decomposition", draw_offset, 9, 6)

# Graph 9: U.S. focal case, everything on one chart
draw_us <- function() {
  par(mfrow = c(1, 1), mar = c(5, 4, 4, 1))
  d <- panel[panel$iso == "USA", ]
  yc <- c("fd", "ca", "inv", "sav"); cl <- c("darkred", "red", "orange3", "blue")
  plot(NA, xlim = range(d$year), ylim = pad_up(range(unlist(d[yc])), 0.25),
       xlab = "Year", ylab = "% of GDP", main = "U.S.: fiscal balance, current account, saving, investment")
  for (k in seq_along(yc)) lines(d$year, d[[yc[k]]], col = cl[k], lwd = 2)
  abline(h = 0, lty = 3)
  legend("top", c("Fiscal balance", "Current account", "Investment", "National saving"),
         col = cl, lty = 1, lwd = 2, bty = "n", cex = 0.8, ncol = 2)
}
both("graph9_US_focus", draw_us, 9, 6)
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2))