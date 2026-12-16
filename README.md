# Do Budget Deficits Still Drive Current Account Deficits?
### Evidence from the G7, 1993–2024

**Neel Nanavati | University of Illinois Chicago | ECON 399 Independent Study**  
Supervisor: Professor Paul Pieper | November 2026

## Research overview

Does a deterioration in government finances translate into a deterioration in the current account? This study examines all seven G7 economies, with the United States as the focal case, using a balanced panel of 224 country-year observations (217 first-difference observations).

## Key findings

- Only France and the United Kingdom show statistically significant positive fiscal–current account associations at the 5% level in the main specification.
- Estimated current account responses range from −0.06 to +0.27 percentage points of GDP per percentage-point improvement in the fiscal balance.
- Apparent post-2012 shifts in the United States, Canada and France lose significance after excluding 2009 and 2020. Pooled fixed-effects estimates do not support a post-2012 break.
- National saving rises by only 0.10–0.52 percentage points per percentage-point fiscal improvement; domestic investment rises by 0.10–0.27 points. Domestic adjustment substantially offsets external transmission.
- The US evidence is consistent with a weak relationship throughout the sample, rather than a strong relationship that recently disappeared.

## Empirical approach

Country-level first-difference regressions with contemporaneous and lagged real effective exchange rate changes; Newey–West HAC inference (lag 2); ADF tests; post-2012 interaction tests; crisis-year sensitivity; pooled country fixed effects with country-clustered inference; saving–investment decomposition.

## Data

IMF World Economic Outlook (October 2026): general government net lending/borrowing, current account, gross national saving and total investment, all as percentages of GDP. BIS narrow real effective exchange rate indices via FRED. Annual sample: 1993–2024.

## Interpretation and limitations

These are reduced-form associations, not identified causal fiscal effects. Annual samples are small, pooled inference has only seven country clusters, headline fiscal balances are endogenous to the business cycle, and the break date is imposed. National saving minus government net lending is a proxy including public investment, not a direct measure of private saving.

## Repository status

[Explore the G7 research website](https://neelnanavati.github.io/Twin_deficit_research/).

The G7 datasets, scripts and saved results are in `data/`, `scripts/` and `results/`. The main GitHub Pages website presents the G7 study. The original three-country website and analysis are retained in `website/legacy.html` and `archive/`. The final manuscript and original G7 figures are not yet hosted. Revised scripts have not been independently rerun.

[Original three-country study documentation](LEGACY_README.md)

## Citation

Nanavati, N. (2026). *Do Budget Deficits Still Drive Current Account Deficits? Evidence from the G7, 1993–2024.* ECON 399 Independent Study, University of Illinois Chicago.
