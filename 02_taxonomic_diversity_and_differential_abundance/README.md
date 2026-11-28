# 02. Taxonomic analysis

## Overview

This folder contains the R script used for the taxonomic analysis of skin microbiota samples from two anatomical sites: face and forearm.

The script performs alpha and beta diversity analyses and identifies the most abundant bacterial taxa in the samples. It is designed to be used independently for each anatomical site by loading the corresponding phyloseq object.

## Input files

Before running the script, the following files must be available:

1. A previously generated phyloseq object (`.rds`) containing the ASV abundance table and taxonomic assignments.
2. Sample metadata included in the phyloseq object, including sampling time point (`AGUAS`) and participant identification information.

The phyloseq objects are generated using the script available in the same folder structure or in the corresponding phyloseq generation section.

## Script configuration

### Anatomical site selection

The script can be used for both anatomical sites. The anatomical site must be specified at the beginning of the script:

- `site <- "face"` for facial samples.
- `site <- "forearm"` for forearm samples.

The corresponding phyloseq object must also be loaded.

### Sample exclusion

Specific samples are excluded from the analysis due to previously identified technical issues:

- **Forearm:** 61605AA and 61605DA.
- **Face:** 61634CA and 61634DC.

The exclusion is automatically selected according to the anatomical site specified in the script.

### Taxonomic filtering and data preparation

The following filtering steps are performed:

1. Removal of ASVs without an assigned species-level taxonomic classification (`Species = "NA NA"`).
2. Removal of low-abundance ASVs using `MicEco::ps_prune()`, retaining ASVs with at least 3 reads in at least 2 samples.
3. Transformation of absolute read counts into relative abundances for subsequent taxonomic composition analysis.
4. Removal of taxa with zero total abundance across all samples.

The filtered phyloseq object retains the original read counts, while a separate object contains relative abundance values.

## Analyses performed

### 1. Alpha diversity

Alpha diversity is assessed using four indices:

- Observed ASVs
- Chao1
- Shannon
- Simpson

Observed and Chao1 richness estimators are calculated after rarefaction, whereas Shannon and Simpson indices are calculated using non-rarefied data.

Differences between sampling time points (before and after balneotherapy) are assessed using paired Wilcoxon signed-rank tests.

### 2. Beta diversity

Beta diversity is evaluated using the following workflow:

1. Centred log-ratio (CLR) transformation of the ASV abundance table.
2. Calculation of Euclidean distances on CLR-transformed data (Aitchison distances).
3. Non-metric multidimensional scaling (NMDS) for visualization of microbial community structure.
4. Distance-based redundancy analysis (dbRDA), conditioning on participant identity, to assess differences between sampling time points while accounting for inter-individual variability.

Statistical significance is evaluated using 999 permutations restricted within participants.

### 3. Most abundant taxa

The ten most abundant bacterial species are identified based on their mean relative abundance across all samples.

Relative abundances are subsequently summarized by sampling time point and visualized using 100% stacked bar plots.

Taxonomic aggregation is performed at the species level. This can be modified to genus level if required.

## Output files

The script generates the following outputs:

| File | Description |
|---|---|
| `physeq_[site]_filtered.rds` | Filtered phyloseq object containing original read counts |
| `physeq_[site]_relative_abundance.rds` | Phyloseq object containing relative abundance values |
| `alpha_diversity_indices.txt` | Alpha diversity indices for each sample |
| `alpha_diversity_statistics.txt` | Paired statistical comparisons of alpha diversity |
| `alpha_diversity.pdf` | Alpha diversity visualization |
| `beta_diversity_NMDS.pdf` | NMDS ordination based on Aitchison distances |
| `beta_diversity_statistics.txt` | Paired dbRDA statistical results |
| `top10_species.txt` | List of the ten most abundant species |
| `top10_most_abundant_species.pdf` | Relative abundance composition of the ten most abundant species |

## Required R packages

The following R packages are required:

- `phyloseq`
- `microbiome`
- `MicEco`
- `vegan`
- `permute`
- `dplyr`
- `tidyr`
- `ggplot2`
- `ggpubr`

Make sure all required packages are installed before running the script.

## Notes

- The script must be executed separately for face and forearm samples.
- Sample metadata must be correctly assigned and sample identifiers must match the corresponding abundance table.
- Both baseline and post-balneotherapy samples must be retained for paired analyses.
- Relative abundance plots represent the composition of the ten selected species, normalized within this subset, rather than their contribution to the entire bacterial community.
- Differential abundance analysis between sampling time points is performed separately using the dedicated differential abundance analysis script.

