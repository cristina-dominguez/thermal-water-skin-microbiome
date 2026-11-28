# 02. Taxonomic analysis

## Overview

This folder contains the R scripts used for the taxonomic analysis of skin microbiota samples from two anatomical sites: face and forearm.

The scripts are designed to investigate changes in bacterial community composition following balneotherapy and include phyloseq object generation, microbial diversity analysis, taxonomic composition characterization and comparisons of relative abundance between sampling time points.

All analyses can be performed independently for face and forearm samples.

## Scripts

### 1. `01_phyloseq_generation.R`

This script generates a phyloseq object from the taxonomic classification and ASV abundance table obtained from the sequencing pipeline.

It combines the feature table, taxonomic assignments and sample metadata into a single phyloseq object, which is subsequently used as the input for downstream taxonomic analyses.

### 2. `02_taxonomic_analysis.R`

This script performs the main taxonomic and microbial diversity analyses, including:

- **Taxonomic filtering and data preparation:** removal of specific samples and low-abundance ASVs, followed by relative abundance transformation.
- **Alpha diversity:** calculation of Observed, Chao1, Shannon and Simpson indices. Differences between sampling time points are evaluated using paired Wilcoxon signed-rank tests.
- **Beta diversity:** CLR transformation, calculation of Aitchison distances, NMDS ordination and paired dbRDA analysis, accounting for inter-individual variability.
- **Most abundant taxa:** identification and visualization of the ten most abundant bacterial taxa based on their mean relative abundance.

### 3. `03_relative_abundance_comparison.R`

This script allows the comparison of the relative abundance of a selected bacterial taxon between sampling time points (before and after balneotherapy).

The workflow includes:

1. Extraction of the relative abundance of the selected taxon from the phyloseq object.
2. Paired Wilcoxon signed-rank test to assess differences between sampling time points.
3. Calculation of mean relative abundance and standard deviation for each time point.
4. Generation of a bar plot displaying mean relative abundance, standard deviation and the corresponding p-value.

No multiple-testing correction is applied when only one bacterial taxon is selected for comparison.

The taxon of interest can be modified according to the research question.

## Input files

The following input files are required:

1. **QIIME 2 output files:** ASV abundance table (`table.qza`) and taxonomic assignments (`taxonomy.qza`).
2. **Sample metadata:** metadata file containing the relevant sample information and sampling time points.
3. **Phyloseq object (`.rds`):** generated using `01_phyloseq_generation.R` and subsequently used in the downstream analyses.

## Configuration and anatomical sites

The scripts can be used independently for face and forearm samples.

The corresponding input files and anatomical site must be selected or specified in each script. Specific sample exclusions are also implemented in the taxonomic analysis script.

## Taxonomic resolution

Taxonomic analyses can be adjusted to different taxonomic levels, depending on the research objective and the taxonomic information available in the dataset.

For example, taxonomic aggregation and relative abundance comparisons can be performed at the phylum, class, order, family, genus or species level by modifying the corresponding taxonomic rank and filtering variables in the scripts.

## Required R packages

The analyses require the following R packages:

- `phyloseq`
- `qiime2R`
- `microbiome`
- `MicEco`
- `vegan`
- `permute`
- `dplyr`
- `tidyr`
- `ggplot2`
- `ggpubr`

Make sure all required packages and their dependencies are installed before running the scripts.

## Output files

The scripts generate intermediate phyloseq objects, diversity indices, statistical results and graphical representations of microbial community composition.

All output files are saved in the working directory specified by the user.

## Notes

- All analyses are performed separately for face and forearm samples.
- Sample identifiers must be consistent across the ASV abundance table and metadata.
- Both baseline and post-balneotherapy samples must be retained for paired statistical analyses.
- Relative abundance comparisons are performed on the selected taxon and should be interpreted in the context of the compositional nature of microbiome data.
- Differential abundance analyses involving multiple taxa are addressed separately and are not included in these scripts.
