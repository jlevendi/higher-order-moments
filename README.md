# Illustrating the Importance of Higher-Order Moments

Companion repository for the paper "Illustrating the Importance of Higher-Order Moments."

## Overview

This repository contains all code and materials for a classroom exercise illustrating how small differences in variance, skewness, or kurtosis can produce large differences in outcomes under two hiring mechanisms: threshold hiring and tournament hiring.

## Companion Shiny Application

An interactive web application is available at:
**https://johndlevendis.shinyapps.io/higher-order-moments/**

Students can adjust distributional parameters and see the consequences immediately, with no software installation required.

## Repository Contents

| File | Description |
|------|-------------|
| `higher_order_moments.tex` | Paper source (LaTeX) |
| `higher_order_moments.pdf` | Compiled paper |
| `higher_order_moments_v2_5000.R` | Main simulation script (R) |
| `generate_graphs.R` | Generates all figures (R) |
| `higher_order_moments.do` | Simulation script (Stata) |
| `student_worksheet.tex` | Student worksheet (LaTeX) |
| `student_worksheet.pdf` | Compiled worksheet |
| `shiny_app/app.R` | Shiny application source |
| `graphs/` | All figures used in the paper |

## Requirements

**R packages:** `ggplot2`, `scales`, `patchwork` (for graph generation); `shiny` (for the app)

**Stata:** Version 15 or later (for the Stata script)

## Running the Simulation

In R:
```r
source("higher_order_moments_v2_5000.R")
```

To regenerate figures:
```r
source("generate_graphs.R")
```

## License

This work is licensed under a [Creative Commons Attribution 4.0 International License](https://creativecommons.org/licenses/by/4.0/).
