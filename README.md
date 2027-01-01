# Machine Performance Tool (ISO 22514-3)
 
An R Shiny app for machine performance studies (Pm / Pmk), following the procedure described in ISO 22514-3:2020, *Statistical methods in process management — Capability and performance — Part 3: Machine performance studies for measured data on discrete parts*.
 
Free and open source (MIT). A hosted version is available from [calibrationsupport.com](https://www.calibrationsupport.com).
 
![Machine Performance Tool showing a histogram with fitted curve, specification limits and Pm / Pmk readouts](app-overview.png)
 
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
| Distribution | 7.5 | Fits the normal and extreme value distributions, picks the best fit and warns about poor fits |
| Indices | 7.6 | Pm, PmkU, PmkL and Pmk by the percentile method (7.6.1), with confidence intervals (8.2) and the estimated proportion out of specification |
| Acceptance check | 9 | Optional: compares agreed minimum values with the confidence interval, not just the point estimate |
| Report | 8.1 | Downloadable HTML report with the study information, results, plots and raw data |
 
## Demo and example data
 
**Built-in demo datasets** (buttons in the sidebar) are synthetic, generated for this tool:
 
| Demo | Characteristic | Limits | Shape |
|---|---|---|---|
| A | Shaft diameter, mm | L = 24.990, U = 25.010 | Normal |
| B | Radial runout, µm | U = 25 only | Right-skewed |
| C | Length from a 2-cavity mould, mm | L = 49.800, U = 50.200 | Bimodal (shows the poor-fit warning) |
 
**Example CSVs** in the `examples` folder show different Pm / Pmk situations. Upload one with **Upload CSV** and use **L = 10.006, U = 10.008**:
 
| File | Situation |
|---|---|
| `high-pm-high-pmk.csv` | Narrow spread, centred |
| `high-pm-low-pmk.csv` | Narrow spread, off centre |
| `low-pm-low-pmk.csv` | Wide spread |
| `low-pm-lowest-pmk.csv` | Wide spread, off centre |
| `heavy-skew.csv` | Strongly skewed (shows the poor-fit warning) |
 
## Notes on the method
 
**Percentile method.** The app uses the percentile method (7.6.1) for every dataset. It takes the 0.135 %, 50 % and 99.865 % points from a **fitted distribution**, as 7.6.1.1 requires, not from the sorted data: with 100 parts, the sample's 0.135 % and 99.865 % points are simply its smallest and largest values. For normal data the result matches the mean-and-standard-deviation formulas (7.6.2) to about five significant figures.
 
**Distributions.** The app fits the two distributions ISO 22514-3 uses: the normal distribution and the extreme value distribution (its Example 3), the latter in both right- and left-skewed forms. It uses the one that fits best (lowest BIC) and shows the comparison on the Model tab. Check that the choice makes sense for the characteristic: 7.3.2 also expects engineering knowledge and previous studies.
 
**Poor fits and bimodal data.** If even the best distribution fits poorly, the app warns you. This usually means bimodal or mixed data, for example from different cavities or a mid-run adjustment. 7.5.2 recommends finding the cause and analysing each set separately.
 
**Confidence intervals.** When the fitted distribution is normal, the app uses the approximate formulas from 8.2.2. For the extreme value distribution the standard gives no formula (8.2.3), so the app uses a parametric bootstrap: it simulates samples from the fitted distribution, rounds them to the measurement resolution and refits. This method is not specified by the standard.
 
**Acceptance values.** Minimum Pm / Pmk values such as 1.67 are industry convention. Clause 9 leaves them to be agreed between supplier and customer.
 
## Further reading
 
[Implementing Successful Machine Performance Studies](https://www.linkedin.com/pulse/implementing-successful-machine-performance-studies-dan-lay-jr--6cyre/) (LinkedIn) walks through sample size, the run chart, normality and skewed data. Note that its percentile example uses sample percentiles, while this app uses a fitted distribution as described above.
 
## Disclaimer
 
This tool implements calculation methods described in ISO 22514-3:2020 but is not affiliated with, endorsed by, or reviewed by ISO. It does not reproduce the standard. For authoritative guidance, consult the official document, available from [ISO](https://www.iso.org/) or your national standards body.
 
Provided as is, for educational and reference use, under the MIT License. Check important results independently before relying on them.
 
Calibration Support LLC · [calibrationsupport.com](https://www.calibrationsupport.com)
 
