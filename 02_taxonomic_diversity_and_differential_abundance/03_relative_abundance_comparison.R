
# ============================================================
# RELATIVE ABUNDANCE COMPARISON OF A SELECTED TAXON
#
# This script compares the relative abundance of a selected
# bacterial taxon between sampling time points.
#
# The analysis can be performed at different taxonomic levels
# (e.g. Phylum, Class, Order, Family, Genus or Species).
#
# Statistical comparison: Paired Wilcoxon signed-rank test.
# ============================================================


# ============================================================
# 1. LOAD REQUIRED PACKAGES
# ============================================================

library(phyloseq)
library(dplyr)
library(tidyr)
library(ggplot2)


# ============================================================
# 2. LOAD THE PHYLOSEQ OBJECT
# ============================================================

# Load the filtered phyloseq object generated in the
# taxonomic analysis script.

physeq_table <- readRDS("physeq_forearm_filtered.rds")

# For facial samples, use the corresponding object:
# physeq_table <- readRDS("physeq_face_filtered.rds")


# ============================================================
# 3. SELECT THE TAXONOMIC LEVEL AND TAXON OF INTEREST
# ============================================================

# Specify the taxonomic rank to be analysed.
# Available options depend on the taxonomy table.

taxonomic_rank <- "Species"

# Specify the taxon to be compared.
# Replace this name according to the taxonomic rank selected.

taxon_name <- "Paracoccus_marcusii"


# ============================================================
# 4. EXTRACT RELATIVE ABUNDANCE
# ============================================================

# Agglomerate ASVs at the selected taxonomic level,
# calculate relative abundance and convert the object
# into a data frame.

df_taxon <- physeq_table %>%
  tax_glom(taxrank = taxonomic_rank) %>%
  transform_sample_counts(function(x) x / sum(x)) %>%
  psmelt() %>%
  filter(.data[[taxonomic_rank]] == taxon_name)

# Check the extracted data
print(df_taxon)

# Check sample distribution
table(df_taxon$AGUAS)


# ============================================================
# 5. PAIRED STATISTICAL COMPARISON
# ============================================================

# Prepare paired data using participant identification.
# ID_sujeto must be available in the phyloseq metadata.

df_paired <- df_taxon %>%
  select(ID_sujeto, AGUAS, Abundance) %>%
  pivot_wider(
    names_from = AGUAS,
    values_from = Abundance
  ) %>%
  filter(
    !is.na(Antes),
    !is.na(Después)
  )

# Perform paired Wilcoxon signed-rank test.
# No multiple-testing correction is applied because
# only one selected taxon is tested.

test <- wilcox.test(
  df_paired$Antes,
  df_paired$Después,
  paired = TRUE,
  exact = FALSE
)

pval <- signif(test$p.value, 3)

# Display statistical results
print(test)


# ============================================================
# 6. SUMMARY STATISTICS
# ============================================================

# Calculate mean relative abundance and standard deviation
# for each sampling time point.

df_summary <- df_taxon %>%
  group_by(AGUAS) %>%
  summarise(
    mean_abund = mean(Abundance, na.rm = TRUE),
    sd_abund = sd(Abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    ymax = mean_abund + sd_abund
  )

# Ensure the correct order of sampling time points

df_summary$AGUAS <- factor(
  df_summary$AGUAS,
  levels = c("Antes", "Después")
)

df_summary <- df_summary %>%
  arrange(AGUAS)


# ============================================================
# 7. PLOT CONFIGURATION
# ============================================================

# Define colours for the sampling time points

fill_cols <- c(
  "Antes" = "#A6CEE3",
  "Después" = "#FDBF6F"
)

line_cols <- c(
  "Antes" = "royalblue4",
  "Después" = "sienna3"
)


# ============================================================
# 8. SIGNIFICANCE BRACKET POSITIONING
# ============================================================

# Calculate dynamic positions for the significance bracket.

y_max <- max(df_summary$ymax, na.rm = TRUE)

# Height of the horizontal bracket
y_bracket_top <- y_max * 1.15

# Height of the vertical segments
y_bracket_bottom <- y_max * 1.05

# Position of the p-value label
y_text <- y_bracket_top + (y_max * 0.03)

# Horizontal bracket positions
x_left <- 1
x_right <- 2


# ============================================================
# 9. RELATIVE ABUNDANCE PLOT
# ============================================================

plot_taxon <- ggplot(
  df_summary,
  aes(
    x = AGUAS,
    y = mean_abund,
    fill = AGUAS,
    color = AGUAS
  )
) +

  # Mean relative abundance
  geom_col(
    width = 0.6,
    linewidth = 1.2
  ) +

  # Standard deviation error bars
  geom_errorbar(
    aes(
      ymin = mean_abund,
      ymax = ymax
    ),
    width = 0.2,
    color = "black",
    linewidth = 0.8
  ) +

  # Horizontal significance bracket
  annotate(
    "segment",
    x = x_left,
    xend = x_right,
    y = y_bracket_top,
    yend = y_bracket_top,
    linewidth = 0.8
  ) +

  # Left vertical segment
  annotate(
    "segment",
    x = x_left,
    xend = x_left,
    y = y_bracket_bottom,
    yend = y_bracket_top,
    linewidth = 0.8
  ) +

  # Right vertical segment
  annotate(
    "segment",
    x = x_right,
    xend = x_right,
    y = y_bracket_bottom,
    yend = y_bracket_top,
    linewidth = 0.8
  ) +

  # P-value annotation
  annotate(
    "text",
    x = (x_left + x_right) / 2,
    y = y_text,
    label = paste0("p = ", pval),
    size = 5,
    fontface = "italic"
  ) +

  scale_fill_manual(values = fill_cols) +
  scale_color_manual(values = line_cols) +

  scale_y_continuous(
    limits = c(0, y_text * 1.05),
    labels = scales::percent_format(accuracy = 0.01),
    expand = expansion(mult = c(0, 0.02))
  ) +

  labs(
    title = expression(italic("Paracoccus marcusii")),
    x = NULL,
    y = "Relative abundance (%)"
  ) +

  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(
      color = "black",
      face = "bold"
    ),
    axis.text.y = element_text(color = "black"),
    axis.line = element_line(linewidth = 0.8),
    legend.position = "none"
  )


# Display plot
print(plot_taxon)


# ============================================================
# 10. SAVE RESULTS
# ============================================================

# Save statistical results

write.table(
  data.frame(
    Taxon = taxon_name,
    Taxonomic_rank = taxonomic_rank,
    N_pairs = nrow(df_paired),
    P_value = test$p.value
  ),
  "relative_abundance_statistics.txt",
  row.names = FALSE,
  sep = "\t",
  quote = FALSE
)

# Save figure

ggsave(
  "relative_abundance_selected_taxon.pdf",
  plot = plot_taxon,
  width = 6,
  height = 6,
  dpi = 300
)


# ============================================================
# END OF RELATIVE ABUNDANCE COMPARISON
# ============================================================

