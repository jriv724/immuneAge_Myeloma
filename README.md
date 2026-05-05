# Bone Marrow Immune Age (scRNA-seq)

This repository contains a lineage-aware framework for estimating immune system age from bone marrow single-cell RNA-seq data.

## Overview

Aging is associated with coordinated shifts in immune composition and function. Most existing immune aging models are trained on peripheral blood (PBMCs) and do not generalize well to bone marrow, where hematopoiesis and tumor–immune interactions occur.

Here, I develop a bone marrow–specific immune age model using large-scale single-cell datasets (~2.7M cells across multiple cohorts), with a focus on:

* lineage-specific aging signals (B, CD4T, CD8T, NK, monocytes)
* pseudobulk aggregation to reduce single-cell noise
* cross-cohort integration and normalization
* interpretable regression models for age prediction

## Approach

The pipeline follows a structured workflow:

1. **Data integration**

   * Multi-cohort bone marrow scRNA-seq datasets harmonized into a shared feature space
   * Standardized metadata (sample, dataset, stage, age)

2. **Pseudobulk construction**

   * Cells aggregated at the sample × lineage level
   * Reduces sparsity and improves signal stability

3. **Model training**

   * Lineage-specific regression models (glmnet / LASSO)
   * Predict chronological age from gene expression

4. **Calibration**

   * Models calibrated using normal bone marrow (NBM)
   * Residualization used to quantify “immune age acceleration”

5. **Evaluation**

   * Predicted vs chronological age
   * Stage-specific shifts (NBM → MGUS → SMM → NDMM → RRMM)
   * Survival associations (Cox models)

## Repository Structure

```text
docs/        Method descriptions and notes
scripts/     Core analysis pipeline (preprocessing → modeling → evaluation)
results/     Summary tables (metrics, sample summaries, statistics)
plots/       Figures for model evaluation and biological interpretation
```

## Data

Large-scale objects (AnnData, Seurat, pseudocell matrices) are not included in this repository.

Expected input format:

* counts stored in `layers['counts']` or equivalent
* metadata including:

  * `sample`
  * `dataset`
  * `cell_type` / lineage
  * `age_years`

## Key Outputs

* Lineage-specific immune age predictions
* Sample-level summaries
* Stage-associated shifts in immune aging
* Survival associations with immune age

## Notes

This repository is being cleaned and organized incrementally. The goal is to provide a reproducible framework for modeling immune aging in bone marrow and related disease contexts (e.g., multiple myeloma).

## Contact

Josh Rivera
Dana-Farber Cancer Institute / Harvard Medical School
