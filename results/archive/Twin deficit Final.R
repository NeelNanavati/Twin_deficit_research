# =====================================================================
# ADD-ON: paste this BELOW your original script (original left untouched)
# It reuses objects your script already created: DIR, panel, all_long,
# read_weo, nw, nice, SAV_CODE, SPLIT, WINDOW, NW_LAG.
# Adds: investment data, balanced panel, ADF tests, main model WITHOUT
# the mechanical psav term, post-2012 break tests (with/without crisis
# years), offset decomposition, pooled FE test, and extra graphs for
# investment and saving.
# =====================================================================

# ---------------------------------------------------------------------
# A1. ADD-ON SETTINGS
# ---------------------------------------------------------------------
BAL_START  <- 1993                         # balanced panel start (Germany limits this)
DROP_A     <- c(2009, 2020)                # GFC and COVID years
DROP_B     <- c(2009, 2010, 2020, 2021)    # crisis years + rebound years
INV_CODE   <- "NID_NGDP"                   # Total investment (% of GDP)
SAVE_PLOTS <- TRUE                         # extra graphs also saved as PDFs in DIR

# ---------------------------------------------------------------------
# A2. LOAD INVESTMENT (any WEO csv in DIR containing NID_NGDP)
# ---------------------------------------------------------------------
inv_parts <- lapply(list.files(DIR, pattern = "\\.csv$", full.names = TRUE),
                    function(f) try(read_weo(f), silent = TRUE))
inv_parts <- inv_parts[!sapply(inv_parts, function(z) inherits(z, "try-error"))]
inv_all   <- do.call(rbind, inv_parts)
inv_all   <- inv_all[inv_all$indicator == INV_CODE & !is.na(inv_all$value), c("iso", "year", "value")]
stopifnot("No NID_NGDP investment file found in DIR" = nrow(inv_all) > 0)
inv_all <- inv_all[!duplicated(paste(inv_all$iso, inv_all$year)), ]
names(inv_all)[3] <- "inv"

sav_all <- all_long[all_long$indicator == SAV_CODE & !is.na(all_long$value), c("iso", "year", "value")]
sav_all <- sav_all[!duplicated(paste(sav_all$iso, sav_all$year)), ]
names(sav_all)[3] <- "sav"

# panel2 = your panel + national saving + investment
panel0 <- panel[, setdiff(names(panel), c("sav", "inv"))]   # avoids sav.x / inv.x if panel already has them
panel2 <- merge(panel0, sav_all, by = c("iso", "year"), all.x = TRUE)
panel2 <- merge(panel2, inv_all, by = c("iso", "year"), all.x = TRUE)
panel2 <- panel2[order(panel2$iso, panel2$year), ]
stopifnot("inv column missing after merge" = "inv" %in% names(panel2))

# ---------------------------------------------------------------------
# A3. BALANCED PANEL (same years for every country)
# ---------------------------------------------------------------------
bal <- panel2[panel2$year >= BAL_START, ]
cat("\nBALANCED panel", BAL_START, "-", LAST_ACTUAL, "observations per country:\n")
print(table(bal$iso))
cat("Missing investment values in balanced panel:", sum(is.na(bal$inv)), "\n")
isos2 <- c("USA", setdiff(unique(bal$iso), "USA"))   # U.S. first
write.csv(bal, file.path(DIR, "twin_deficits_balanced_panel.csv"), row.names = FALSE)

# ---------------------------------------------------------------------
# A4. ADF TESTS (levels vs first differences)
# ---------------------------------------------------------------------
adf_tab <- do.call(rbind, lapply(isos2, function(i) {
  d <- bal[bal$iso == i, ]; d <- d[order(d$year), ]
  data.frame(iso = i,
             ca_levels_p = suppressWarnings(adf.test(d$ca)$p.value),
             fd_levels_p = suppressWarnings(adf.test(d$fd)$p.value),
             ca_diff_p   = suppressWarnings(adf.test(diff(d$ca))$p.value),
             fd_diff_p   = suppressWarnings(adf.test(diff(d$fd))$p.value))
}))
cat("\nADF p-values (small = stationary; low power with ~31 obs):\n")
adf_print <- adf_tab; adf_print[, -1] <- round(adf_print[, -1], 3)
print(adf_print, row.names = FALSE)

# ---------------------------------------------------------------------
# A5. PER-COUNTRY MODELS (first differences, NO mechanical psav term)
# ---------------------------------------------------------------------
cf2 <- function(m, v) {
  t <- nw(m)
  if (v %in% rownames(t)) c(est = unname(t[v, 1]), p = unname(t[v, 4])) else c(est = NA, p = NA)
}
make_dd2 <- function(d) {
  d <- d[order(d$year), ]
  dd <- data.frame(year = d$year[-1], dca = diff(d$ca), dfd = diff(d$fd),
                   dpsav = diff(d$psav), dinv = diff(d$inv),
                   reer = d$reer_pct[-1], reer1 = d$reer_pct_l1[-1], iso = d$iso[-1])
  dd$post <- as.numeric(dd$year >= SPLIT)
  dd
}
run_country2 <- function(d) {
  dd  <- make_dd2(d)
  lev <- d[order(d$year), ]
  mL <- lm(ca ~ fd, data = lev)                                  # levels, bivariate
  mA <- lm(dca ~ dfd, data = dd)                                 # FD, bivariate
  mB <- lm(dca ~ dfd + reer + reer1, data = dd)                  # FD, main model
  mC <- lm(dca ~ dfd * post + reer + reer1, data = dd)           # break, all years
  mD <- lm(dca ~ dfd * post + reer + reer1, data = dd[!dd$year %in% DROP_A, ])
  mE <- lm(dca ~ dfd * post + reer + reer1, data = dd[!dd$year %in% DROP_B, ])
  out <- data.frame(
    n = nrow(dd),
    lev_fd = cf2(mL, "fd")["est"],       lev_p = cf2(mL, "fd")["p"],
    biv_fd = cf2(mA, "dfd")["est"],      biv_p = cf2(mA, "dfd")["p"],
    main_fd = cf2(mB, "dfd")["est"],     main_p = cf2(mB, "dfd")["p"],
    main_reer = cf2(mB, "reer")["est"],  main_reer_p = cf2(mB, "reer")["p"],
    brk_pre = cf2(mC, "dfd")["est"],     brk_pre_p = cf2(mC, "dfd")["p"],
    brk_chg = cf2(mC, "dfd:post")["est"], brk_chg_p = cf2(mC, "dfd:post")["p"],
    brkA_chg = cf2(mD, "dfd:post")["est"], brkA_chg_p = cf2(mD, "dfd:post")["p"],
    brkB_chg = cf2(mE, "dfd:post")["est"], brkB_chg_p = cf2(mE, "dfd:post")["p"]
  )
  # Offset decomposition: dCA = dPsav + dFD - dInv  =>  b_ca ~= 1 + b_psav - b_inv
  b_ca <- cf2(lm(dca ~ dfd, data = dd), "dfd")
  b_ps <- cf2(lm(dpsav ~ dfd, data = dd), "dfd")
  b_in <- cf2(lm(dinv ~ dfd, data = dd), "dfd")
  out$dec_ca <- b_ca["est"]
  out$dec_psav <- b_ps["est"]; out$dec_psav_p <- b_ps["p"]
  out$dec_inv  <- b_in["est"]; out$dec_inv_p  <- b_in["p"]
  out$dec_check <- 1 + b_ps["est"] - b_in["est"]       # should be close to dec_ca
  out$natsav_resp <- 1 + b_ps["est"]                   # national saving response per 1pp FD
  out
}
res2 <- do.call(rbind, lapply(isos2, function(i) cbind(iso = i, run_country2(bal[bal$iso == i, ]))))
rownames(res2) <- NULL

cat("\n######## PER-COUNTRY RESULTS: BALANCED", BAL_START, "-", LAST_ACTUAL, "########\n")
cat("brk_chg = change in FD effect after", SPLIT, "| brkA drops", paste(DROP_A, collapse = ","),
    "| brkB drops", paste(DROP_B, collapse = ","), "\n")
tt <- t(round(as.matrix(res2[, -1]), 3)); colnames(tt) <- res2$iso
print(tt)
write.csv(res2, file.path(DIR, "twin_deficits_addon_results.csv"), row.names = FALSE)

# ---------------------------------------------------------------------
# A6. POOLED PANEL: country fixed effects, clustered SE (only 7 clusters)
# ---------------------------------------------------------------------
dd_all <- do.call(rbind, lapply(isos2, function(i) make_dd2(bal[bal$iso == i, ])))
pool_fit <- function(dat, label) {
  m  <- lm(dca ~ dfd * post + reer + reer1 + factor(iso), data = dat)
  ct <- coeftest(m, vcov. = vcovCL(m, cluster = dat$iso))
  cat("\nPOOLED FE,", label, "\n")
  print(round(ct[c("dfd", "post", "dfd:post"), ], 3))
}
pool_fit(dd_all, "all years")
pool_fit(dd_all[!dd_all$year %in% DROP_A, ], paste("excluding", paste(DROP_A, collapse = ", ")))
pool_fit(dd_all[!dd_all$year %in% DROP_B, ], paste("excluding", paste(DROP_B, collapse = ", ")))
pool_fit(dd_all[dd_all$iso != "USA", ], "excluding U.S.")

# ---------------------------------------------------------------------
# A7. EXTRA GRAPHS: investment, saving, offset decomposition, U.S. focus
#     (drawn on screen AND saved as PDF; use < > arrows in Plots tab)
# ---------------------------------------------------------------------
pad_up <- function(r, f = 0.35) c(r[1], r[2] + f * diff(r))
lay    <- function() par(mfrow = c(ceiling(length(isos2) / 2), 2), mar = c(4, 4, 2.5, 4))
both   <- function(name, fn, w = 9, h = 11) {
  if (SAVE_PLOTS) { pdf(file.path(DIR, paste0(name, ".pdf")), width = w, height = h); fn(); dev.off() }
  fn()
}
multi_line <- function(ycols, cols, ltys, labs, ylab) function() {
  lay()
  for (i in isos2) {
    d  <- panel2[panel2$iso == i, ]
    yl <- pad_up(range(unlist(d[ycols]), na.rm = TRUE))
    plot(NA, xlim = range(d$year), ylim = yl, xlab = "Year", ylab = ylab, main = nice[[i]])
    for (k in seq_along(ycols)) lines(d$year, d[[ycols[k]]], col = cols[k], lwd = 2, lty = ltys[k])
    abline(h = 0, lty = 3)
    legend("top", labs, col = cols, lty = ltys, lwd = 2, bty = "n", cex = 0.75, ncol = 2)
  }
}

# GRAPH 6: investment vs fiscal balance
both("graph6_inv_fd", multi_line(c("inv", "fd"), c("purple", "darkred"), c(1, 2),
                                 c("Investment", "Fiscal balance"), "% of GDP"))

# GRAPH 7: national saving vs investment (gap between lines = current account)
both("graph7_sav_inv", multi_line(c("sav", "inv"), c("blue", "orange3"), c(1, 1),
                                  c("National saving", "Investment"), "% of GDP"))

# GRAPH 8: where does a 1pp change in the fiscal balance go? (first-difference slopes)
#   dCA = dSaving - dInvestment, so CA response = saving response - investment response
draw_offset <- function() {
  par(mfrow = c(1, 1), mar = c(5, 4, 4, 1))
  m <- rbind("National saving response"     = res2$natsav_resp,
             "Investment (contribution, -)" = -res2$dec_inv,
             "Current account response"     = res2$dec_ca)
  colnames(m) <- nice[res2$iso]
  barplot(m, beside = TRUE, col = c("blue", "orange3", "red"),
          ylim = c(-0.6, 1), ylab = "Change per 1pp change in fiscal balance",
          main = paste0("Where a fiscal change goes (first differences, ", BAL_START, "-", LAST_ACTUAL, ")"))
  abline(h = 0)
  legend("topright", rownames(m), fill = c("blue", "orange3", "red"), bty = "n", cex = 0.8)
}
both("graph8_offset_decomposition", draw_offset, 9, 6)

# GRAPH 9: U.S. focal case, all four series on one chart
draw_us <- function() {
  par(mfrow = c(1, 1), mar = c(5, 4, 4, 1))
  d  <- panel2[panel2$iso == "USA", ]
  yc <- c("fd", "ca", "inv", "sav"); cl <- c("darkred", "red", "orange3", "blue")
  plot(NA, xlim = range(d$year), ylim = pad_up(range(unlist(d[yc]), na.rm = TRUE), 0.25),
       xlab = "Year", ylab = "% of GDP",
       main = "U.S.: fiscal balance, current account, investment, national saving")
  for (k in seq_along(yc)) lines(d$year, d[[yc[k]]], col = cl[k], lwd = 2)
  abline(h = 0, lty = 3)
  legend("top", c("Fiscal balance", "Current account", "Investment", "National saving"),
         col = cl, lty = 1, lwd = 2, bty = "n", cex = 0.8, ncol = 2)
}
both("graph9_US_focus", draw_us, 9, 6)

par(mfrow = c(1, 1), mar = c(5, 4, 4, 2))
cat("\nAdd-on done. Saved: twin_deficits_addon_results.csv, twin_deficits_balanced_panel.csv",
    if (SAVE_PLOTS) ", graph6-9 PDFs" else "", "\n")