# Metabolic pathway analysis

This folder contains the R script used to analyse the MetaCyc metabolic pathway abundance profiles predicted by PICRUSt2 in the Alhama de Aragón study.

The same workflow is intended for both anatomical sites:
- **Face**
- **Forearm**

Run the script separately for each site using the corresponding PICRUSt2-derived phyloseq object.

## Script

- `01_metabolic_pathway_analysis.R`: imports or loads a PICRUSt2 pathway phyloseq object and includes the downstream analyses and visualizations.

## Input data

The script requires a phyloseq object containing PICRUSt2-predicted pathway abundances and sample metadata. The object can be generated with `microbiomeMarker::import_picrust2()` or loaded from a previously saved `.rds` file.

The script currently contains an example input path pointing to the **face** dataset. Before analysing the forearm data, change the `readRDS()` path to the corresponding forearm phyloseq object.

## Site-specific settings

The script retains the original analysis code and sample identifiers. Before running it for each anatomical site, check and update the following settings:

1. **Input RDS file:** select the phyloseq object for the face or forearm.
2. **Excluded samples:** the current exclusion list contains the face samples `61634CA_quimeras` and `61634DC_quimeras`. For the forearm analysis, replace these with `61605AA_quimeras` and `61605DA_quimeras`.
3. **Participant ID extraction:** check that the regular expression used to derive `ID_sujeto` from sample names is compatible with the sample suffixes used at the selected anatomical site.
4. **Metadata:** the script uses metadata fields including `GRUPO`, `AGUAS`, and, in optional sections, `Age_gender`, `Country`, and `Gender`. Ensure that the relevant fields are present when running those sections.

The script currently filters the dataset to `GRUPO == "Control"`. Modify this filter only if a different study group is intended.

## Analysis workflow

The script includes the following analyses:

1. Filtering of pathway features and samples.
2. Read-count normalization to the minimum library size.
3. Export of the pathway abundance table to Excel.
4. CLR transformation and Aitchison-distance-based beta-diversity analysis.
5. NMDS ordination with paired sample connections and 95% confidence ellipses.
6. Paired dbRDA-based permutation testing, conditioning on participant identity.
7. Additional Bray–Curtis-based PERMANOVA.
8. LEfSe analysis to identify differentially abundant pathway features.
9. Alpha-diversity estimation (Observed, Chao1, Shannon and Simpson) and paired Wilcoxon comparisons.
10. Visualization of an individual pathway.
11. UpSet visualization of shared pathways across groups.
12. Optional exploratory analyses based on metadata variables and continent.

Some sections are exploratory or require additional objects/metadata that are not created within the script (for example, the test bar plot based on `df_summary` and `ruta_especifica`). Run or adapt those sections only when the required objects and metadata are available.

## Main output files

Depending on the sections executed, the script generates or displays:

- `phyloseq_picrust_otu_table.xlsx`: exported pathway abundance table.
- `Beta_diversity_CLR_NMDS.png`: NMDS plot based on Aitchison distances.
- `alpha.txt`: alpha-diversity indices.
- LEfSe marker tables and plots.
- Individual pathway plots and UpSet plots.

## Software and packages

The script uses R and the following packages:

- `microbiomeMarker`
- `phyloseq`
- `writexl`
- `dplyr`
- `tibble`
- `vegan`
- `microbiome`
- `ggplot2`
- `ggrepel`
- `permute`
- `grid`
- `tidyr`
- `ggpubr`
- `ggsignif`
- `ComplexUpset`
- `UpSetR`
- `ComplexHeatmap`

Install any missing packages before running the corresponding sections.

## Important note

PICRUSt2 provides **predicted functional profiles** inferred from marker-gene data; these are not direct measurements of microbial genes, metabolic activity or pathway expression. Interpret the results accordingly.
