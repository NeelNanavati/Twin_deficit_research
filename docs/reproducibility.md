# Reproducing the G7 study

Run from the repository root in R. The main script uses relative paths and the bundled IMF WEO and BIS/FRED snapshots.

```r
install.packages(c('sandwich','lmtest','tseries'))
source('scripts/twin_deficits_FINAL.R')
```

The script writes the balanced panel and regression results. Preserve the committed snapshots before running if you want to compare outputs. The supplementary controls script requires additional broad REER and US saving inputs that are not bundled; inspect its input instructions before sourcing it in the same R session.

The committed results are the researcher's saved outputs; an independent clean-environment run has not been performed. The website displays saved estimates and descriptive charts, not newly estimated regression inference. The final manuscript and original exported G7 figures are not yet included.
