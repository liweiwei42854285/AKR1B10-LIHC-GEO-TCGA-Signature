# AKR1B10-LIHC-GEO-TCGA-Analysis

This repository contains the R scripts and analytical workflow used to identify and validate **AKR1B10** as a potential prognostic biomarker in hepatocellular carcinoma (HCC/LIHC). 

The analysis integrated **four independent GEO datasets** for screening, followed by external validation using the **TCGA-LIHC cohort**.

---

##  Workflow Overview

### 1. Screening Phase (GEO Datasets)
*   **Data Acquisition**: Four independent HCC/LIHC transcriptomic datasets were downloaded from the GEO database.
*   **Differential Expression**: Volcano plots were generated to screen differentially expressed genes (DEGs) between tumor and normal samples.
*   **Biomarker Identification**: LASSO regression and univariate/multivariate Cox regression analyses were performed to identify robust prognostic genes, ultimately identifying **AKR1B10**.

### 2. Validation Phase (TCGA Cohort)
*   **Survival Analysis**: Kaplan-Meier curves were plotted based on the TCGA-LIHC cohort to evaluate overall survival between high- and low-expression groups.
*   **Predictive Modeling**: A prognostic nomogram and calibration curve were constructed using TCGA clinical data to assess the clinical predictive value of AKR1B10.

---

##  Repository Structure

```text
├── data/                       # Raw or processed expression matrices (if applicable)
├── scripts/
│   ├── 01_GEO_data_preprocessing.R
│   ├── 02_GEO_volcano_plot_DEGs.R
│   ├── 03_GEO_LASSO_Cox_screening.R
│   ├── 04_TCGA_KM_survival_analysis.R
│   └── 05_TCGA_nomogram_calibration.R
├── figures/                    # Output figures (volcano plots, KM curves, nomograms, etc.)
└── README.md

---

##  Required R Packages

The following R packages are required to run the scripts:

- `limma` / `edgeR` (for differential expression)
- `glmnet` (for LASSO regression)
- `survival` / `survminer` (for Kaplan-Meier and Cox analysis)
- `rms` / `rmda` (for nomogram and calibration curve)
- `ggplot2` (for data visualization)

---

##  Usage

1. Clone this repository:
   ```bash
   git clone https://github.com/your_username/AKR1B10-LIHC-GEO-TCGA-Analysis.git
2. Install the required R packages.
3. Run the scripts in order:
```r
source("scripts/01_GEO_data_preprocessing.R")
source("scripts/02_GEO_volcano_plot_DEGs.R")
# ... continue with subsequent scripts
