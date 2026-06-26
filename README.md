# Polytomous IRT Analysis — R Shiny App

An interactive web application for polytomous Item Response Theory (IRT) analysis of Likert-type and ordered-response psychometric instruments. Built on the [`mirt`](https://cran.r-project.org/package=mirt) package, it covers the full item analysis workflow — from model fitting to reliability estimation — without requiring users to write any R code.

---

## Overview

Psychometric scale development with polytomous items (e.g., 0–4 Likert responses) typically requires running several analyses across multiple R packages, interpreting results in separate outputs, and manually cross-referencing plots and tables. This app consolidates that workflow into a single interface with six analytical tabs, switchable IRT models, and colour-coded diagnostic feedback.

It is intended for researchers developing or evaluating psychological scales, particularly those working with constructs that use graded or partial-credit response formats.

---

## Features

### IRT Models
- **Partial Credit Model (PCM)** — Rasch-family model with equal discrimination across items
- **Generalized Partial Credit Model (GPCM)** — extends PCM with item-specific discrimination parameters
- **Graded Response Model (GRM)** — cumulative logistic model suited to ordered rating scales

### Analytical Tabs

| Tab | What it shows |
|-----|--------------|
| **Person Abilities** | EAP ability estimates (θ) with SEs, histogram, Wright Map, and empirical reliability (Rxx) |
| **Item Parameters** | IRT parameter table (discrimination *a*, thresholds *b₁…bₖ*), threshold location plot, discrimination bar chart |
| **Item Diagnostics** | Item-total correlations (corrected, polyserial, or Pearson), colour-coded by strength; inter-item correlation heatmap |
| **Item Fit** | Infit and Outfit MSQ statistics with colour-coded acceptability (0.7–1.3), dot plot |
| **Item Characteristic Curves** | Category probability curves (ICC traces) for any selected item |
| **Model Diagnostics** | M2 overall model fit statistic; empirical reliability with benchmarked interpretation |

### Item-Total Correlation Methods
- **Corrected item-total** (part-whole corrected, via `psych::alpha`)
- **Polyserial** (appropriate for ordinal items against a continuous total, via `polycor`)
- **Pearson** (standard corrected correlation)

### Usability
- Upload any CSV; items are selected interactively via checkboxes
- All results update atomically after a single "Run Analysis" click
- Inline colour coding throughout (red / amber / green) for quick diagnostic screening
- Axis label scaling on the correlation heatmap remains legible up to ~40 items

---

## Requirements

- R ≥ 4.2.0
- The following packages (install once):

```r
install.packages(c(
  "shiny", "shinythemes", "mirt",
  "ggplot2", "DT",
  "dplyr", "tibble", "tidyr",
  "psych", "polycor"
))
```

Dependency pinning with [`renv`](https://rstudio.github.io/renv/) is recommended before deploying to a shared server.

---

## Installation & Usage

```r
# Clone the repository
# git clone https://github.com/<your-username>/irt-shiny-app.git

# From within R, run:
shiny::runApp("irt_app.R")
```

Or launch directly from the console if the file is in your working directory:

```r
source("irt_app.R")
```

### Data format

Upload a CSV file where:
- Each **row** is one respondent
- Each **column** is one item
- Responses are **consecutive integers starting at 0** (e.g., 0, 1, 2, 3, 4 for a five-point scale)
- The first row should be column headers (item names)

Missing values are handled by listwise deletion before model fitting. A minimum of 10 complete cases and 2 items is required.

**Example structure:**

```
item1, item2, item3, item4, item5
2, 3, 1, 4, 2
0, 1, 0, 2, 1
4, 4, 3, 3, 4
...
```

---

## Interpreting Key Outputs

### Ability Estimates (θ)
Person ability scores estimated via Expected A Posteriori (EAP) scoring. Higher θ indicates greater endorsement of the latent trait. Standard errors (SE_F1) reflect estimation precision for each individual.

### Wright Map
Overlays the distribution of person abilities (histogram) with item threshold locations (triangles). Good targeting is indicated when the two distributions substantially overlap. Gaps indicate regions of the trait continuum where measurement precision is limited.

### Item-Total Correlations
| Range | Interpretation |
|-------|---------------|
| r > 0.40 | Strong — item contributes well to scale coherence |
| 0.20 < r ≤ 0.40 | Moderate — acceptable, review item wording |
| r ≤ 0.20 | Weak — consider revision or removal |

Polyserial correlation is generally preferred for ordered polytomous items against a composite score; corrected item-total is the most conservative option.

### Infit / Outfit MSQ
| Range | Interpretation |
|-------|---------------|
| 0.7 – 1.3 | Acceptable fit |
| > 1.3 | Underfitting — item responses are noisier than the model predicts |
| < 0.7 | Overfitting — item responses are too predictable (may indicate local dependence) |

### Empirical Reliability (Rxx)
Computed as the proportion of observed θ variance that is true-score variance:

$$R_{xx} = \frac{\text{Var}(\hat{\theta}) - \overline{SE^2}}{\text{Var}(\hat{\theta})}$$

| Rxx | Benchmark |
|-----|-----------|
| ≥ 0.90 | Excellent |
| 0.80 – 0.89 | Good |
| 0.70 – 0.79 | Acceptable |
| < 0.70 | Marginal |

---

## Dependencies

| Package | Role |
|---------|------|
| [`mirt`](https://cran.r-project.org/package=mirt) | IRT model estimation (PCM, GPCM, GRM), ability scoring, fit statistics |
| [`shiny`](https://shiny.posit.co/) | Web application framework |
| [`shinythemes`](https://cran.r-project.org/package=shinythemes) | UI theme (flatly) |
| [`ggplot2`](https://ggplot2.tidyverse.org/) | All visualisations |
| [`DT`](https://cran.r-project.org/package=DT) | Interactive data tables |
| [`psych`](https://cran.r-project.org/package=psych) | Corrected item-total correlations via `alpha()` |
| [`polycor`](https://cran.r-project.org/package=polycor) | Polyserial and polychoric correlations |
| [`dplyr`](https://dplyr.tidyverse.org/) / [`tibble`](https://tibble.tidyverse.org/) / [`tidyr`](https://tidyr.tidyverse.org/) | Data wrangling |

---

## Citing mirt

If you use this app in published research, please cite the underlying estimation engine:

> Chalmers, R. P. (2012). mirt: A multidimensional item response theory package for the R environment. *Journal of Statistical Software*, *48*(6), 1–29. https://doi.org/10.18637/jss.v048.i06

---

## License

MIT License. See `LICENSE` for details.
