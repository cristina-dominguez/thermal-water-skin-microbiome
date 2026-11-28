
# ============================================================
# TAXONOMIC ANALYSIS OF SKIN MICROBIOTA
# Alpha diversity, beta diversity and most abundant taxa
#
# This script can be used for both anatomical sites:
# - Face
# - Forearm
#
# INPUT:
# Previously generated phyloseq object (.rds)
#
# OUTPUT:
# - Filtered phyloseq object
# - Relative abundance phyloseq object
# - Alpha diversity indices and plots
# - Beta diversity NMDS ordination and statistical analysis
# - Top 10 most abundant taxa
#
# ============================================================


# ============================================================
# 1. LOAD REQUIRED PACKAGES
# ============================================================

library(phyloseq)
library(microbiome)
library(MicEco)
library(vegan)
library(permute)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)


# ============================================================
# 2. LOAD THE PHYLOSEQ OBJECT
# ============================================================

# Select the anatomical site: "face" or "forearm"

site <- "forearm"

# Load the corresponding phyloseq object.
# Replace the filename according to the selected anatomical site.

physeq_table <- readRDS("physeq_forearm.rds")

# For face samples, use:
# physeq_table <- readRDS("physeq_face.rds")


# ============================================================
# 3. REMOVE SPECIFIC SAMPLES
# ============================================================

# Exclude samples identified as problematic during data processing.
# The excluded samples depend on the anatomical site.

if (site == "forearm") {

  excluded_samples <- c(
    "61605AA",
    "61605DA"
  )

} else if (site == "face") {

  excluded_samples <- c(
    "61634CA",
    "61634DC",
    "61637CA",
    "61637DC"
  )

} else {
  stop("Invalid anatomical site. Choose 'face' or 'forearm'.")
}

# Match sample IDs, including any suffixes such as "_quimeras"
samples_to_remove <- sample_names(physeq_table)[
  vapply(
    sample_names(physeq_table),
    function(x) any(startsWith(x, excluded_samples)),
    logical(1)
  )
]

# Display samples to be removed
print(samples_to_remove)

# Remove the specified samples
physeq_table <- prune_samples(
  !(sample_names(physeq_table) %in% samples_to_remove),
  physeq_table
)


# ============================================================
# 4. INITIAL CHECKS
# ============================================================

# Number of sequencing reads per sample
reads_per_sample <- sample_sums(physeq_table)
print(reads_per_sample)

# Total number of ASVs
ntaxa(physeq_table)

# Number of ASVs per sample
asvs_per_sample <- apply(
  as(otu_table(physeq_table), "matrix"),
  if (taxa_are_rows(physeq_table)) 2 else 1,
  function(x) sum(x > 0)
)

print(asvs_per_sample)


# ============================================================
# 5. SAMPLE METADATA PREPARATION
# ============================================================

# Extract sample metadata
metadata <- data.frame(sample_data(physeq_table))

metadata$SampleID <- rownames(metadata)

# Identify each participant by removing the sample-specific suffix.
# Adapt the regular expression if sample naming conventions change.

metadata$ID_sujeto <- sub(
  "(CA|DC|AA|DA)_quimeras$",
  "",
  metadata$SampleID
)

# Add participant identification to the phyloseq object
sample_data(physeq_table)$ID_sujeto <-
  metadata$ID_sujeto[
    match(sample_names(physeq_table), metadata$SampleID)
  ]

# Check the sampling time points
table(sample_data(physeq_table)$AGUAS)

# Check the paired sampling structure
metadata <- data.frame(sample_data(physeq_table))
metadata$SampleID <- rownames(metadata)

print(table(metadata$ID_sujeto, metadata$AGUAS))


# ============================================================
# 6. TAXONOMIC FILTERING
# ============================================================

# Remove ASVs without an assigned species-level taxonomic
# classification (Species = "NA NA").

physeq_table <- subset_taxa(
  physeq_table,
  Species != "NA NA"
)

# ============================================================
# 7. RELATIVE ABUNDANCE TRANSFORMATION
# ============================================================

# Convert absolute read counts into relative abundances
# for each sample.

phyt_bact <- transform_sample_counts(
  physeq_table,
  function(x) x / sum(x)
)

# phyt_bact contains relative abundance data,
# whereas physeq_table retains the original read counts.


# ============================================================
# 8. FINAL PHYLOSEQ OBJECT CHECKS
# ============================================================

# Check for taxa with zero abundance across all samples.

any(taxa_sums(physeq_table) == 0)

# Remove taxa with zero total abundance.
physeq_table <- prune_taxa(
  taxa_sums(physeq_table) > 0,
  physeq_table
)

# Repeat the check
any(taxa_sums(physeq_table) == 0)

# Check the final number of samples and taxa
nsamples(physeq_table)
ntaxa(physeq_table)

# Check the relative abundance object
any(taxa_sums(phyt_bact) == 0)

# Save the filtered phyloseq objects
saveRDS(
  physeq_table,
  paste0("physeq_", site, "_filtered.rds")
)

saveRDS(
  phyt_bact,
  paste0("physeq_", site, "_relative_abundance.rds")
)


# ============================================================
# 9. ALPHA DIVERSITY ANALYSIS
# ============================================================

# 9.1. Rarefaction
# Rarefaction is applied only for richness estimators.
# Shannon and Simpson are calculated using non-rarefied data.

set.seed(123)

physeq_raref <- rarefy_even_depth(
  physeq_table,
  rngseed = 123,
  verbose = FALSE
)


# 9.2. Calculate alpha diversity indices

# Shannon and Simpson (non-rarefied data)
alpha_no_raref <- estimate_richness(
  physeq_table,
  measures = c("Shannon", "Simpson")
)

# Observed and Chao1 (rarefied data)
alpha_raref <- estimate_richness(
  physeq_raref,
  measures = c("Observed", "Chao1")
)

# Combine indices
alpha_div <- cbind(
  alpha_no_raref,
  alpha_raref
)

alpha_div$SampleID <- rownames(alpha_div)

# Export alpha diversity indices
write.table(
  alpha_div,
  "alpha_diversity_indices.txt",
  row.names = FALSE,
  sep = "\t",
  quote = FALSE
)


# 9.3. Add sample metadata

metadata <- data.frame(sample_data(physeq_table))
metadata$SampleID <- rownames(metadata)

alpha_div <- merge(
  alpha_div,
  metadata,
  by = "SampleID"
)


# 9.4. Convert data to long format

alpha_long <- alpha_div %>%
  pivot_longer(
    cols = c("Observed", "Chao1", "Shannon", "Simpson"),
    names_to = "Index",
    values_to = "Value"
  )

alpha_long$AGUAS <- factor(
  alpha_long$AGUAS,
  levels = c("Antes", "Después")
)


# 9.5. Paired Wilcoxon statistical comparisons

alpha_stats <- alpha_long %>%
  select(ID_sujeto, AGUAS, Index, Value) %>%
  pivot_wider(
    names_from = AGUAS,
    values_from = Value
  ) %>%
  group_by(Index) %>%
  summarise(
    n_pairs = sum(complete.cases(Antes, Después)),
    p_value = if (n_pairs > 0) {
      wilcox.test(
        Antes,
        Después,
        paired = TRUE,
        exact = FALSE
      )$p.value
    } else {
      NA_real_
    },
    .groups = "drop"
  )

print(alpha_stats)

write.table(
  alpha_stats,
  "alpha_diversity_statistics.txt",
  row.names = FALSE,
  sep = "\t",
  quote = FALSE
)


# 9.6. Alpha diversity visualization

colours_fill <- c(
  "Antes" = "#A6CEE3",
  "Después" = "#FDBF6F"
)

colours_line <- c(
  "Antes" = "royalblue4",
  "Después" = "sienna3"
)

plot_alpha_diversity <- ggplot(
  alpha_long,
  aes(
    x = AGUAS,
    y = Value,
    fill = AGUAS,
    color = AGUAS
  )
) +
  geom_boxplot(
    alpha = 0.4,
    linewidth = 1,
    outlier.shape = NA,
    width = 0.6
  ) +
  geom_jitter(
    width = 0.15,
    size = 2,
    alpha = 0.7,
    shape = 21
  ) +
  facet_wrap(
    ~ Index,
    scales = "free_y",
    nrow = 2
  ) +
  scale_fill_manual(values = colours_fill) +
  scale_color_manual(values = colours_line) +
  labs(
    title = "Alpha diversity",
    x = NULL,
    y = "Diversity index",
    fill = NULL,
    color = NULL
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 18
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 12
    ),
    axis.title.y = element_text(
      face = "bold",
      size = 14
    ),
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    legend.position = "bottom",
    panel.grid = element_blank()
  )

print(plot_alpha_diversity)

ggsave(
  "alpha_diversity.pdf",
  plot = plot_alpha_diversity,
  width = 12,
  height = 8,
  dpi = 300,
  units = "in"
)


# ============================================================
# 10. BETA DIVERSITY ANALYSIS
# ============================================================

# 10.1. CLR transformation

physeq_clr <- microbiome::transform(
  physeq_table,
  "clr"
)


# 10.2. Aitchison distance calculation

otu_clr <- as(
  otu_table(physeq_clr),
  "matrix"
)

# Ensure samples are arranged in rows
if (taxa_are_rows(physeq_clr)) {
  otu_clr <- t(otu_clr)
}

beta_dist_clr <- dist(
  otu_clr,
  method = "euclidean"
)


# 10.3. Non-metric multidimensional scaling (NMDS)

set.seed(36)

beta_nmds_clr <- metaMDS(
  beta_dist_clr,
  k = 2,
  trymax = 100,
  autotransform = FALSE,
  trace = FALSE
)

# Check NMDS stress
beta_nmds_clr$stress


# 10.4. Prepare data for NMDS visualization

scores_nmds <- as.data.frame(
  vegan::scores(
    beta_nmds_clr,
    display = "sites"
  )
)

scores_nmds$SampleID <- rownames(scores_nmds)

metadata_plot <- data.frame(sample_data(physeq_clr))
metadata_plot$SampleID <- rownames(metadata_plot)

plot_data <- merge(
  scores_nmds,
  metadata_plot,
  by = "SampleID",
  sort = FALSE
)

# Preserve the original NMDS sample order
plot_data <- plot_data[
  match(scores_nmds$SampleID, plot_data$SampleID),
]

plot_data$AGUAS <- factor(
  plot_data$AGUAS,
  levels = c("Antes", "Después")
)


# 10.5. NMDS visualization

plot_beta_diversity <- ggplot(
  plot_data,
  aes(
    x = NMDS1,
    y = NMDS2,
    color = AGUAS
  )
) +
  geom_line(
    aes(group = ID_sujeto),
    color = "grey65",
    linewidth = 0.6,
    alpha = 0.8
  ) +
  geom_point(
    aes(shape = AGUAS),
    size = 3.5
  ) +
  stat_ellipse(
    aes(fill = AGUAS, group = AGUAS),
    type = "norm",
    level = 0.95,
    geom = "polygon",
    color = NA,
    alpha = 0.15
  ) +
  stat_ellipse(
    aes(group = AGUAS),
    type = "norm",
    level = 0.95,
    linewidth = 0.8
  ) +
  scale_color_manual(values = colours_line) +
  scale_fill_manual(values = colours_line) +
  scale_shape_manual(
    values = c(
      "Antes" = 16,
      "Después" = 17
    )
  ) +
  labs(
    title = "Beta diversity (Aitchison distance)",
    x = "NMDS1",
    y = "NMDS2",
    color = NULL,
    shape = NULL,
    fill = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    legend.position = "right"
  )

print(plot_beta_diversity)

ggsave(
  "beta_diversity_NMDS.pdf",
  plot = plot_beta_diversity,
  width = 8,
  height = 7,
  dpi = 300
)


# 10.6. Paired beta diversity statistical analysis

metadata_beta <- data.frame(sample_data(physeq_clr))
metadata_beta$SampleID <- rownames(metadata_beta)

# Align metadata with the distance matrix
metadata_beta <- metadata_beta[
  match(
    attr(beta_dist_clr, "Labels"),
    metadata_beta$SampleID
  ),
]

# Check metadata alignment
stopifnot(
  !anyNA(metadata_beta$ID_sujeto),
  !anyNA(metadata_beta$AGUAS),
  identical(
    metadata_beta$SampleID,
    attr(beta_dist_clr, "Labels")
  )
)

# Restrict permutations within participants
control_paired <- permute::how(
  nperm = 999,
  blocks = metadata_beta$ID_sujeto
)

# Distance-based redundancy analysis (dbRDA)
model_paired <- vegan::dbrda(
  beta_dist_clr ~ AGUAS + Condition(ID_sujeto),
  data = metadata_beta
)

set.seed(36)

permanova_paired <- anova(
  model_paired,
  permutations = control_paired,
  model = "reduced"
)

print(permanova_paired)

capture.output(
  permanova_paired,
  file = "beta_diversity_statistics.txt"
)


# ============================================================
# 11. MOST ABUNDANT TAXA
# ============================================================

# 11.1. Agglomerate ASVs at the species level.
# Change taxrank to "Genus" if genus-level analysis is required.

phy_species <- tax_glom(
  physeq_table,
  taxrank = "Species"
)


# 11.2. Calculate relative abundances

phy_species_rel <- transform_sample_counts(
  phy_species,
  function(x) x / sum(x)
)


# 11.3. Convert phyloseq object to a data frame

df_taxa <- psmelt(phy_species_rel)


# 11.4. Identify the 10 most abundant species

top10_species <- df_taxa %>%
  group_by(Species) %>%
  summarise(
    mean_abundance = mean(Abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_abundance)) %>%
  slice_head(n = 10) %>%
  pull(Species)

# Export the list of the 10 most abundant species
write.table(
  data.frame(Species = top10_species),
  "top10_species.txt",
  row.names = FALSE,
  sep = "\t",
  quote = FALSE
)


# 11.5. Calculate relative abundance by sampling time point

df_top10 <- df_taxa %>%
  filter(Species %in% top10_species)

df_top10_group <- df_top10 %>%
  group_by(AGUAS, Species) %>%
  summarise(
    mean_abundance = mean(Abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(AGUAS) %>%
  mutate(
    relative_abundance = mean_abundance /
      sum(mean_abundance) * 100
  ) %>%
  ungroup()

# Preserve species ordering
df_top10_group$Species <- factor(
  df_top10_group$Species,
  levels = top10_species
)


# 11.6. Stacked bar plot of the 10 most abundant species

plot_top10_taxa <- ggplot(
  df_top10_group,
  aes(
    x = AGUAS,
    y = relative_abundance,
    fill = Species
  )
) +
  geom_bar(
    stat = "identity",
    width = 0.7
  ) +
  scale_fill_manual(
    values = c(
      "#a6cee3", "#1f78b4", "#b2df8a", "#33a02c",
      "#fb9a99", "#e31a1c", "#fdbf6f", "#ff7f00",
      "#cab2d6", "#6a3d9a"
    )
  ) +
  labs(
    title = "Top 10 most abundant species",
    x = NULL,
    y = "Relative abundance (%)",
    fill = "Species"
  ) +
  scale_y_continuous(
    expand = c(0, 0),
    limits = c(0, 100)
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    legend.position = "right"
  )

print(plot_top10_taxa)

ggsave(
  "top10_most_abundant_species.pdf",
  plot = plot_top10_taxa,
  width = 9,
  height = 7,
  dpi = 300
)


# ============================================================
# END OF TAXONOMIC ANALYSIS
# ============================================================

