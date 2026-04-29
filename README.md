# Maternal haemorrhage red-cell availability ecological analysis

This repository contains minimal code and country-level derived input data used to reproduce the main analyses reported in the manuscript.

## Files

- `data/analysis_input.csv`: clean country-level derived analysis input.
- `data/analysis_input_template.csv`: empty template with required column names.
- `run_reproducible_analysis.R`: minimal R script for reproducing the main tabular outputs.
- `derived_summary_tables/`: manuscript-derived summary tables, where available.

## Data sources

The analysis uses publicly available country-level aggregate data from the World Health Organization Global Database on Blood Safety and the Global Burden of Disease Study Results Tool. No individual-level participant data are included.

## How to run

Place `run_reproducible_analysis.R` in the repository root, then run:

```r
source("run_reproducible_analysis.R")
```

Outputs will be written to the `output/` folder.

## Notes

Mismatch categories are defined using sample medians of reported red-cell units per 1000 population and maternal haemorrhage deaths per 1000 incident cases. These categories are descriptive strata rather than clinical thresholds.
