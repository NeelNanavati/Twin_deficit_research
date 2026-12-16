# =====================================================================
# TWIN DEFICITS - ADD-ON: PRIVATE SAVING + REAL EXCHANGE RATE
# Run AFTER the main script (it needs `panel`, `DIR`, `NW_LAG`, `LAST_ACTUAL`).
#
# Question: does the budget balance still explain the current account once
# we also account for private saving and the real exchange rate?
#
# DOWNLOAD FROM FRED (https://fred.stlouisfed.org/series/<ID>) -> "Download" -> CSV
# Save each file in DIR under its default name (<ID>.csv):
#   Real exchange rate (BIS real broad effective exchange rate, 2020 = 100):
#     RBUSBIS (U.S.)  RBDEBIS (Germany)  RBJPBIS (Japan)  RBCABIS (Canada)
#     RBFRBIS (France) RBGBBIS (UK)      RBITBIS (Italy)
#     -> BIS data start in 1994, so these models use 1994-2024.
#   U.S. private saving:
#     A126RC1A027NBEA  Gross private saving, annual, $ billions
#     GDPA             Gross domestic product, annual, $ billions
# Missing files are skipped. Monthly files are averaged to years automatically.
# =====================================================================

stopifnot(exists("panel"), exists("DIR"), exists("NW_LAG"))
library(sandwich); library(lmtest)

ID_MAP <- c(RBUSBIS = "USA", RBDEBIS = "DEU", RBJPBIS = "JPN", RBCABIS = "CAN",
            RBFRBIS = "FRA", RBGBBIS = "GBR", RBITBIS = "ITA")

# ---- 1. read FRED csv files ------------------------------------------
read_fred <- function(id) {
  f <- file.path(DIR, paste0(id, ".csv"))
  if (!file.exists(f)) return(NULL)
  x <- read.csv(f, stringsAsFactors = FALSE)
  d <- data.frame(year = as.integer(substr(x[[1]], 1, 4)),
                  v    = suppressWarnings(as.numeric(x[[2]])))   # "." (missing) becomes NA
  aggregate(v ~ year, data = d, FUN = mean)                      # monthly -> yearly average
}

# real exchange rate: 100 * log(index), so a 1-unit change = about a 1% change
reer_long <- do.call(rbind, lapply(names(ID_MAP), function(id) {
  d <- read_fred(id)
  if (is.null(d)) return(NULL)
  data.frame(iso = ID_MAP[[id]], year = d$year, reer = 100 * log(d$v))
}))
if (is.null(reer_long)) stop("No exchange-rate files (RB??BIS.csv) found in DIR.")
cat("Exchange-rate data found for:", paste(unique(reer_long$iso), collapse = ", "), "\n")

# U.S. private saving as % of GDP
ps <- read_fred("A126RC1A027NBEA"); gd <- read_fred("GDPA")
panel2 <- merge(panel[, setdiff(names(panel), "reer")], reer_long, by = c("iso", "year"), all.x = TRUE)
if (!is.null(ps) && !is.null(gd)) {
  m <- merge(ps, gd, by = "year", suffixes = c("_ps", "_gdp"))
  psave <- data.frame(iso = "USA", year = m$year, psave = 100 * m$v_ps / m$v_gdp)
  panel2 <- merge(panel2, psave, by = c("iso", "year"), all.x = TRUE)
  cat("U.S. private saving found.\n")
} else cat("U.S. private saving files not found - those models will be skipped.\n")

# ---- 2. helpers ------------------------------------------------------
nwfit <- function(f, d) {
  m <- lm(f, data = d)
  list(ct = coeftest(m, vcov. = NeweyWest(m, lag = NW_LAG, prewhite = FALSE)),
       r2 = summary(m)$adj.r.squared)
}
pick <- function(ct, v) if (v %in% rownames(ct)) ct[v, c(1, 4)] else c(NA, NA)

specs <- list(base   = ca ~ fd,
              saving = ca ~ fd + psave,
              exrate = ca ~ fd + reer,
              both   = ca ~ fd + psave + reer)

run_specs <- function(d, label) {          # d: one country, years in order
  need <- intersect(c("ca", "fd", "psave", "reer"), names(d))
  d <- d[order(d$year), ]
  d <- d[complete.cases(d[, need]), ]      # SAME years for every model
  dd <- data.frame(year = d$year[-1], sapply(d[, need], diff))   # year-to-year changes
  out <- list()
  for (s in names(specs)) {
    if (!all(all.vars(specs[[s]]) %in% need)) next
    for (type in c("levels", "changes")) {
      dat <- if (type == "levels") d else dd
      r <- nwfit(specs[[s]], dat)
      fdv <- pick(r$ct, "fd"); psv <- pick(r$ct, "psave"); rev <- pick(r$ct, "reer")
      out[[length(out) + 1]] <- data.frame(
        sample = label, years = paste(min(d$year), "-", max(d$year)), n = nrow(dat),
        model = s, data = type,
        fd_slope = fdv[1], fd_p = fdv[2],
        psave_coef = psv[1], psave_p = psv[2],
        reer_coef = rev[1], reer_p = rev[2],
        adj_R2 = r$r2, row.names = NULL)
    }
  }
  do.call(rbind, out)
}

# ---- 3. U.S.: all four models, same years ----------------------------
us_res <- run_specs(panel2[panel2$iso == "USA", ], "U.S.")
cat("\n######## U.S.: does the budget balance matter once we add controls? ########\n")
print(format(us_res, digits = 3), row.names = FALSE)

# ---- 4. All countries: budget balance with / without exchange rate ----
isos2 <- unique(reer_long$iso)
allc <- do.call(rbind, lapply(isos2, function(i) {
  r <- run_specs(panel2[panel2$iso == i, c("iso", "year", "ca", "fd", "reer")], i)
  r[r$model %in% c("base", "exrate"), ]
}))
cat("\n######## ALL COUNTRIES: budget-balance slope without / with exchange rate ########\n")
print(format(allc[, c("sample", "years", "n", "model", "data", "fd_slope", "fd_p", "reer_coef", "reer_p")],
             digits = 3), row.names = FALSE)

write.csv(rbind(us_res, allc[allc$sample != "USA", ]),
          file.path("results", "twin_deficits_controls_results.csv"), row.names = FALSE)

# ---- 5. U.S. picture: current account, budget balance, private saving ----
u <- panel2[panel2$iso == "USA", ]
cols_ <- c("ca", "fd", "psave")[c("ca", "fd", "psave") %in% names(u)]
if (length(cols_) > 0) {
  par(mfrow = c(1, 1), mar = c(5, 4, 4, 2))
  matplot(u$year, u[, cols_], type = "l", lty = 1, lwd = 2, col = c("red", "black", "blue")[seq_along(cols_)],
          xlab = "Year", ylab = "% of GDP", main = "U.S.: current account, budget balance, private saving")
  abline(h = 0, lty = 3)
  legend("topright", c("Current account", "Budget balance", "Private saving")[seq_along(cols_)],
         col = c("red", "black", "blue")[seq_along(cols_)], lty = 1, lwd = 2, bty = "n")
}
