# Machine Performance Tool (ISO 22514-3)

An R Shiny app for machine performance studies (Pm / Pmk), following the procedure described in ISO 22514-3:2020, *Statistical methods in process management — Capability and performance — Part 3: Machine performance studies for measured data on discrete parts*.

Free and open source (MIT). A hosted version is available from [calibrationsupport.com](https://www.calibrationsupport.com).

## Quick start

Install R, then in R:

```r
install.packages(c("shiny", "bslib", "ggplot2", "svglite"))
shiny::runApp("path/to/this/folder")
```

`svglite` is optional. It draws sharp vector plots; without it the app falls back to bitmap plots.

The app opens with a demo dataset already analysed. Paste your own measurements (in production order) or upload a CSV, enter your specification limits, and click **Analyze**.

## What it does

| Step | Clause | What the app does |
|---|---|---|
| Pre-checks | 5 | Sample size (30 minimum, 100 usual), measurement resolution below 1/20 of the tolerance, optional measurement uncertainty checks |
| Run chart | 7.2 | Individuals chart limits from the moving range, with checks for points beyond the limits, runs of 9 on one side and 6 trending |
| Histogram | 7.3 | Classes built from the measurement resolution (7.3.4), fitted curve, summary statistics rounded per 7.3.3 |
| Probability plot | 7.4 | Normal probability scale with the fitted model, plus Anderson-Darling and Shapiro-Wilk tests |
| Distribution model | 7.5 | Fits candidate distributions and compares them (BIC, AIC, Anderson-Darling) |
| Indices | 7.6 | Pm, PmkU, PmkL and Pmk, with confidence intervals (8.2) and the estimated proportion out of specification |
| Acceptance check | 9 | Optional: compares agreed minimum values with the confidence interval, not just the point estimate |
| Report | 8.1 | Downloadable HTML report with the study information, results, plots and raw data |

## Demo and example data

**Built-in demo datasets** (buttons in the sidebar) are synthetic, generated for this tool:

| Demo | Characteristic | Limits | Shape |
|---|---|---|---|
| A | Shaft diameter, mm | L = 24.990, U = 25.010 | Normal |
| B | Radial runout, µm | U = 25 only | Right-skewed |
| C | Length from a 2-cavity mould, mm | L = 49.800, U = 50.200 | Bimodal |

**Example CSVs** in the `examples` folder show different Pm / Pmk situations. Upload one with **Upload CSV** and use **L = 10.006, U = 10.008**:

| File | Situation |
|---|---|
| `high-pm-high-pmk.csv` | Narrow spread, centred |
| `high-pm-low-pmk.csv` | Narrow spread, off centre |
| `low-pm-low-pmk.csv` | Wide spread |
| `low-pm-lowest-pmk.csv` | Wide spread, off centre |
| `heavy-skew.csv` | Strongly skewed |

## Notes on the method

**Normal data.** Indices use the sample mean and standard deviation (7.6.2), with the approximate confidence intervals from 8.2.2.

**Non-normal data.** The 0.135 %, 50 % and 99.865 % points are taken from a **fitted distribution**, as 7.6.1.1 requires. They are not read from the sorted data: with 100 parts, the sample's 0.135 % and 99.865 % points are simply its smallest and largest values.

**Distribution models.** ISO 22514-3 names only two: the normal distribution and an extreme value distribution (its Example 3). The app also offers lognormal, Weibull, the smallest extreme value and a mixture of two normals. These are allowed by the general wording of 7.5.1 and 7.6.1.1 but not named in the standard, and the app labels them that way. The "best fit" choice is a suggestion only: 7.3.2 also expects engineering knowledge and previous studies.

**Bimodal data.** The better fix is usually to find the cause (for example, different cavities or a mid-run adjustment) and analyse each set separately (7.5.2, 5.6). The mixture model is a fallback.

**Confidence intervals for non-normal models.** The standard gives no formula (8.2.3). The app uses a parametric bootstrap: it simulates samples from the fitted distribution, rounds them to the measurement resolution and refits. This method is not specified by the standard.

**Acceptance values.** Minimum Pm / Pmk values such as 1.67 are industry convention. Clause 9 leaves them to be agreed between supplier and customer.

## What changed in version 2

Version 1 had errors that could affect results:

1. **Non-normal (percentile) method.** Version 1 took the 0.135 % and 99.865 % points from the sorted data. With fewer than about 740 values these are just the minimum and maximum, so the indices depended on the two most extreme parts and could be wrong in either direction. On the standard's own example, Pm came out about 25 % too high. Version 2 fits a distribution (7.6.1.1).
2. **Example specification limits.** The built-in example used limits that do not match the standard's figures for that example, so its example indices were about 3 times too low.
3. **Example data.** Version 1 included a data table from the standard. Version 2 uses synthetic demo data instead.

Version 2 also adds the 7.3.3 rounding, 7.3.4 histogram classes, the 5.4 resolution and uncertainty checks, I-MR run chart limits, confidence intervals for non-normal models, the Clause 9 check, and the full 8.1 report.

Results from version 1's **normal** method (7.6.2) with your own limits are not affected, apart from the displayed rounding of the mean.

The companion LinkedIn article, [Implementing Successful Machine Performance Studies](https://www.linkedin.com/pulse/implementing-successful-machine-performance-studies-dan-lay-jr--6cyre/), was written for version 1. Its percentile example uses sample percentiles; this version uses a fitted distribution.

## Disclaimer

This tool implements calculation methods described in ISO 22514-3:2020 but is not affiliated with, endorsed by, or reviewed by ISO. It does not reproduce the standard. For authoritative guidance, consult the official document, available from [ISO](https://www.iso.org/) or your national standards body.

Provided as is, for educational and reference use, under the MIT License. Check important results independently before relying on them.

Calibration Support LLC · [calibrationsupport.com](https://www.calibrationsupport.com)
