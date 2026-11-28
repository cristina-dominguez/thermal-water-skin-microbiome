# Skin microbiota–skin functionality correlations

This folder contains the R script used to investigate associations between skin bacterial taxa and skin physiological parameters in the Alhama de Aragón thermal spring water study.

## Script

- **`01_skin_functionality_microbiota_correlation.R`**: Performs Spearman correlation analyses between selected bacterial taxa and skin functionality parameters using phyloseq objects containing the corresponding metadata.

## Input files

The analysis requires two phyloseq objects containing skin microbiota data and skin physiological measurements in their sample metadata:

- `physeq_antebrazo_funcionalidad.rds`
- `physeq_cara_funcionalidad.rds`

The script allows the anatomical site to be selected (`forearm` or `face`) and automatically excludes the samples specified for each site.

## Analysis workflow

The script includes:

1. Phyloseq object loading and sample filtering.
2. Selection of the Control group.
3. CLR transformation of bacterial abundances at phylum, genus and species levels.
4. Spearman correlation analyses with skin physiological parameters.
5. False discovery rate (FDR) correction using the Benjamini–Hochberg method.
6. Generation of correlation heatmaps and export of statistical results.

The skin parameters include TEWL, hydration, biomechanical measurements (R0, R2 and R7), colorimetric measurements (L, a and b), erythema and melanin.

## Output files

Results are saved in separate directories for each anatomical site and include:

- Complete correlation results (`.csv`).
- Significant correlations after FDR correction (`.csv`).
- Correlation heatmaps (`.pdf`).

The script can be adapted to analyse other taxonomic groups or skin physiological parameters by modifying the corresponding configuration sections.
