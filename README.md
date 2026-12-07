# AKR1B10-LIHC-GEO-TCGA-Analysis
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24935242.svg)](https://doi.org/10.5281/zenodo.24935242)

This repository contains the R scripts and analytical workflow used to identify and validate **AKR1B10** as a potential prognostic biomarker in hepatocellular carcinoma (HCC/LIHC). 

The analysis integrated **four independent GEO datasets** for screening, followed by external validation using the **TCGA-LIHC cohort**.

---

## 📊 Workflow Overview

The analytical pipeline is strictly divided into two phases, corresponding to the numbered R scripts in this repository:

### Phase 1: Biomarker Screening (GEO Datasets)
*   **01_geo_deg_volcano_plot.R**: Generated volcano plots to screen differentially expressed genes (DEGs) between tumor and normal samples across the GEO datasets.
*   **02_geo_lasso_coefficient_screening.R**: Performed LASSO regression to reduce the dimensionality of DEGs and select the most robust features.
*   **03_geo_univariate_and_multivariate_cox_analysis.R**: Conducted univariate and multivariate Cox regression analyses to identify independent prognostic genes.

### Phase 2: Independent Validation (TCGA Cohort)
*   **04_tcga_deg_expression_in_paired_samples.R**: Validated the differential expression of the target gene in paired tumor and adjacent normal tissues from the TCGA-LIHC cohort.
*   **05_tcga_km_curve_code.R**: Plotted Kaplan-Meier survival curves based on TCGA data to evaluate overall survival between high- and low-expression groups.
*   **06_tcga_prognostic_nomogram.R**: Constructed a prognostic nomogram integrating the expression of the target gene and clinical characteristics to predict patient survival.
*   **07_tcga_calibration_curve.R**: Plotted calibration curves to assess the predictive accuracy and clinical utility of the nomogram.

---

## 📁 Repository Structure

```text
├── data/                       # Raw or processed expression matrices (if applicable)
├── scripts/
│   ├── 01_geo_deg_volcano_plot.R
│   ├── 02_geo_lasso_coefficient_screening.R
│   ├── 03_geo_univariate_and_multivariate_cox_analysis.R
│   ├── 04_tcga_deg_expression_in_paired_samples.R
│   ├── 05_tcga_km_curve_code.R
│   ├── 06_tcga_prognostic_nomogram.R
│   └── 07_tcga_calibration_curve.R
├── figures/                    # Output figures (volcano plots, KM curves, nomograms, etc.)
└── README.md
