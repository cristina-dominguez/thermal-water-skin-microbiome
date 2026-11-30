
## ANALYSIS OF PICRUSt2 RESULTS ##

# This script can be used for both face and forearm pathway analyses.
# Before running it, update the input phyloseq RDS path and the sample
# exclusion IDs below so that they correspond to the anatomical site.
# Script generated on 07 May 2025


# Load libraries
library(microbiomeMarker)
library(phyloseq)

# Import PICRUSt2 outputs into a phyloseq object (microbiomeMarker format)

# To read the metadata. Important: the metadata must be saved in a tab-delimited text file.
#sam_tab <- "/home/laura/Escritorio/MicroBioScan/Analisis_completo_20012025/picrust2.metadata.tsv"

# Load the metabolic pathway abundance data obtained with PICRUSt2.
#feature_tab <- "/home/laura/Escritorio/MicroBioScan/Analisis_completo_20012025_picrust/pathways.out/path_abun_unstrat_descrip.tsv.gz"

# Generate the phyloseq object
#ps <- import_picrust2(feature_tab, sam_tab, trait = "PATHWAY")

# ALTERNATIVE: Load a phyloseq object previously generated from PICRUSt2 results.
# Select the face or forearm phyloseq RDS file here.
phyloseq_picrust <- readRDS("D:/CARUSO/Picrust2_cara/phyloseq_picrust_cara_13032026")

# Extract the row names from sample_data
nuevos_nombres <- rownames(sample_data(phyloseq_picrust))

# Assign them to the entire phyloseq object
sample_names(phyloseq_picrust) <- nuevos_nombres

## FILTERING ##
phyloseq_picrust <- subset_taxa(phyloseq_picrust, Species != "NA NA")
#physeq_table1 <-ps_prune(physeq_table, min.reads=5, min.samples=2) 

## Remove the site-specific samples listed below.
## Face: 61634CA_quimeras and 61634DC_quimeras.
## Forearm: replace these with 61605AA_quimeras and 61605DA_quimeras.
phyloseq_picrust <- prune_samples(
  !(sample_names(phyloseq_picrust) %in% c("61634CA_quimeras", 
                                      "61634DC_quimeras")),
  phyloseq_picrust
)

phyloseq_picrust <-  subset_samples (phyloseq_picrust, GRUPO == "Control")
phyt_bact <- transform_sample_counts(phyloseq_picrust, function(x) x / sum(x))
ps_picrust = phyloseq_picrust

##-----------------------------------------------------------
phyloseq_cambiado <- prune_taxa(
  taxa_names(phyloseq_picrust) != "PWY0-1337",
  phyloseq_picrust
)

ps_picrust= phyloseq_picrust
phyloseq_picrust


# 2. NORMALIZE THE NUMBER OF READS
# Check the number of sequences in each sample
secuencias_inicio= sample_sums(ps_picrust)
secuencias_inicio

# Calculate the minimum sequencing depth and define a function to normalize read counts.
total=min(sample_sums(ps_picrust))
total
standf = function(x, t=total) round(t*(x/sum(x)))
standf
physeq_normalizado = transform_sample_counts(ps_picrust, standf)
physeq_normalizado

# Check that samples have been normalized to approximately the minimum sequencing depth.
secuencias_normalizadas_min=sample_sums(physeq_normalizado)
secuencias_normalizadas_min

ps_picrust = physeq_normalizado

library(writexl)
library(dplyr)
library(tibble)
library(phyloseq)

# 1. Convert the otu_table into a matrix and then into a data frame
# Use as(..., "matrix") to correctly extract the data from the phyloseq object
otu_export <- as.data.frame(as(phyloseq_picrust@otu_table, "matrix")) %>%
  rownames_to_column(var = "ID_Feature") # You can use "OTU" or "KO_Pathway" here

# 2. Export to Excel
write_xlsx(otu_export, "phyloseq_picrust_otu_table.xlsx")

##-----------------------------------------------------------

# ============================================================
# BETA DIVERSITY: CLR + AITCHISON + NMDS + PAIRED PERMANOVA
# ============================================================

library(phyloseq)
library(vegan)
library(microbiome)
library(ggplot2)
library(ggrepel)
library(permute)
library(grid)


# ============================================================
# 1. IDENTIFY EACH PARTICIPANT
# ============================================================

metadata <- data.frame(sample_data(ps_picrust))

metadata$Muestra <- rownames(metadata)

# Extract the participant identifier by removing the sample suffix
metadata$ID_sujeto <- sub(
  "(CA|D)_quimeras$",
  "",
  metadata$Muestra
)

# Add ID_sujeto to the phyloseq object
sample_data(ps_picrust)$ID_sujeto <-
  metadata$ID_sujeto[
    match(sample_names(ps_picrust), metadata$Muestra)
  ]

# Retrieve the updated metadata
metadata <- data.frame(sample_data(ps_picrust))

metadata$Muestra <- rownames(metadata)


# ============================================================
# 2. CHECK THE PAIRED DESIGN
# ============================================================

# Check the number of samples per participant and time point
print(table(metadata$ID_sujeto, metadata$AGUAS))

# Check that all participants have samples from both time points
tabla_pareado <- table(metadata$ID_sujeto, metadata$AGUAS)

stopifnot(
  all(tabla_pareado[, c("Antes", "Después")] == 1)
)


# ============================================================
# 3. CLR TRANSFORMATION
# ============================================================

physeq_clr <- microbiome::transform(
  ps_picrust,
  transform = "clr"
)


# ============================================================
# 4. CALCULATE EUCLIDEAN DISTANCE ON CLR-TRANSFORMED DATA (AITCHISON)
# ============================================================

# Extract the transformed abundance table
otu_clr <- as(
  otu_table(physeq_clr),
  "matrix"
)

# Ensure that rows represent samples and columns represent taxa
if (taxa_are_rows(physeq_clr)) {
  otu_clr <- t(otu_clr)
}

# Calculate Euclidean distance on CLR-transformed data
# This is equivalent to Aitchison distance
beta_dist_clr <- dist(
  otu_clr,
  method = "euclidean"
)

# Inspect the distance matrix
print(beta_dist_clr)


# ============================================================
# 5. NMDS ORDINATION
# ============================================================

set.seed(36)

beta_nmds_clr <- metaMDS(
  beta_dist_clr,
  k = 2,
  trymax = 100,
  autotransform = FALSE,
  trace = FALSE
)

# Check the NMDS stress value
print(beta_nmds_clr$stress)


# ============================================================
# 6. EXTRACT NMDS COORDINATES
# ============================================================

scores_nmds <- as.data.frame(
  vegan::scores(
    beta_nmds_clr,
    display = "sites"
  )
)

scores_nmds$Muestra <- rownames(scores_nmds)


# ============================================================
# 7. RETRIEVE AND ALIGN METADATA
# ============================================================

metadata_plot <- data.frame(
  sample_data(physeq_clr)
)

metadata_plot$Muestra <- rownames(metadata_plot)

# Merge coordinates and metadata
plot_data <- merge(
  scores_nmds,
  metadata_plot,
  by = "Muestra",
  sort = FALSE
)

# Preserve the sample order used in the NMDS
plot_data <- plot_data[
  match(scores_nmds$Muestra, plot_data$Muestra),
]

# Define the order of the groups
plot_data$AGUAS <- factor(
  plot_data$AGUAS,
  levels = c("Antes", "Después")
)


# ============================================================
# 8. NMDS PLOT WITH PAIRED LINES AND 95% CONFIDENCE ELLIPSES
# ============================================================

b <- ggplot(
  plot_data,
  aes(
    x = NMDS1,
    y = NMDS2,
    color = AGUAS
  )
) +
  
  # ----------------------------------------------------------
# Grey lines connecting samples from the same participant
# ----------------------------------------------------------

geom_line(
  aes(group = ID_sujeto),
  color = "grey65",
  linewidth = 0.6,
  alpha = 0.8
) +
  
  # ----------------------------------------------------------
# Filled 95% confidence ellipses
# ----------------------------------------------------------

stat_ellipse(
  aes(
    group = AGUAS,
    fill = AGUAS
  ),
  type = "norm",
  level = 0.95,
  geom = "polygon",
  color = NA,
  alpha = 0.3
) +
  
  # ----------------------------------------------------------
# Ellipse outlines
# ----------------------------------------------------------

stat_ellipse(
  aes(group = AGUAS),
  type = "norm",
  level = 0.95,
  linewidth = 0.8,
  linetype = 1
) +
  
  # ----------------------------------------------------------
# Sample points
# ----------------------------------------------------------

geom_point(
  aes(shape = AGUAS),
  size = 3.5
) +
  
  # ----------------------------------------------------------
# Colours from the original script
# ----------------------------------------------------------

scale_color_manual(
  values = c(
    "Antes" = "steelblue3",
    "Después" = "darkorange2"
  )
) +
  
  scale_fill_manual(
    values = c(
      "Antes" = "steelblue3",
      "Después" = "darkorange2"
    )
  ) +
  
  # ----------------------------------------------------------
# Point shapes
# ----------------------------------------------------------

scale_shape_manual(
  values = c(
    "Antes" = 16,
    "Después" = 17
  )
) +
  
  # ----------------------------------------------------------
# Titles and labels
# ----------------------------------------------------------

labs(
  title = "Beta diversity",
  subtitle = paste0(
    "NMDS basada en distancias de Aitchison | Stress = ",
    round(beta_nmds_clr$stress, 3)
  ),
  x = "NMDS1",
  y = "NMDS2",
  color = NULL,
  fill = NULL,
  shape = NULL
) +
  
  # ----------------------------------------------------------
# Plot theme
# ----------------------------------------------------------

theme_classic(base_size = 14) +
  
  theme(
    axis.text.x = element_text(
      size = 8,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 8,
      color = "black"
    ),
    axis.title.x = element_text(
      size = 10,
      color = "black"
    ),
    axis.title.y = element_text(
      size = 10,
      color = "black"
    ),
    legend.text = element_text(size = 9),
    legend.title = element_blank(),
    legend.position = "right",
    legend.key.size = unit(0.5, "cm"),
    legend.key.width = unit(1, "cm"),
    plot.title = element_text(
      hjust = 0.5,
      size = 12,
      face = "bold"
    ),
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 10,
      color = "grey40"
    ),
    plot.title.position = "plot"
  )

# Display the plot
print(b)


# ============================================================
# 9. SAVE THE PLOT IN HIGH RESOLUTION
# ============================================================

ggsave(
  filename = "Beta_diversity_CLR_NMDS.png",
  plot = b,
  width = 9,
  height = 7,
  dpi = 600
)


# ============================================================
# 10. PAIRED PERMANOVA USING dbRDA
# ============================================================

# Align metadata with the distance matrix order
metadata_test <- data.frame(
  sample_data(physeq_clr)
)

metadata_test$Muestra <- rownames(metadata_test)

metadata_test <- metadata_test[
  match(
    attr(beta_dist_clr, "Labels"),
    metadata_test$Muestra
  ),
]

# Check alignment
stopifnot(
  !anyNA(metadata_test$ID_sujeto),
  !anyNA(metadata_test$AGUAS),
  identical(
    metadata_test$Muestra,
    attr(beta_dist_clr, "Labels")
  )
)

# Permutations restricted by participant
control_pareado <- permute::how(
  nperm = 999,
  blocks = metadata_test$ID_sujeto
)

# Paired model
modelo_pareado <- vegan::dbrda(
  beta_dist_clr ~ AGUAS + Condition(ID_sujeto),
  data = metadata_test
)

# Significance test
set.seed(36)

permanova_pareada <- anova(
  modelo_pareado,
  permutations = control_pareado,
  model = "reduced"
)

# Display results
print(permanova_pareada)


# ============================================================
# 11. MODEL R-squared
# ============================================================

print(RsquareAdj(modelo_pareado))

# Perform statistical analysis of beta diversity
# PERMANOVA test to assess differences in community composition between groups
library(vegan)

phy_bactotutable <- as(otu_table(physeq_normalizado), "matrix")
if (taxa_are_rows(physeq_normalizado)) {
  phy_bactotutable <- t(phy_bactotutable)
}
metadf <- data.frame(sample_data(physeq_normalizado))

beta.dist<-vegdist(phy_bactotutable, method='bray')
set.seed(36)
beta.dist<-adonis2(beta.dist~ AGUAS, data=metadf)
beta.dist #Para ver la tabla con el p-valor y el valor de R2.


# 4. LEfSe ANALYSIS
library(microbiomeMarker) 

set.seed(36)
mm_lefse <- run_lefse(physeq_normalizado,group= "AGUAS", taxa_rank = "Picrust_description", kw_cutoff = 0.05)
mm_lefse
# Access the marker table in mm_lefse
marker_table <- mm_lefse@marker_table
marker_table

plot <- plot_ef_bar(mm_lefse) +
  scale_fill_manual(values = c("sienna4","steelblue4")) +
  ggtitle("LEfSe")
plot


physeq_normalizado = ps_picrust

# 5. ALPHA DIVERSITY ANALYSIS
# 5.1. Calculate diversity indices using the normalized object

alfa_div <- estimate_richness(
  physeq_normalizado,
  measures = c("Observed", "Chao1", "Shannon", "Simpson")
)

# Save the table
write.table(
  alfa_div,
  "alpha.txt",
  row.names = TRUE,
  sep = "\t"
)

# 5.2. Add metadata

alfa_div$SampleID <- sub("^X", "", rownames(alfa_div))
metadata <- data.frame(sample_data(physeq_normalizado))
metadata$SampleID <- rownames(metadata)

alfa_div <- merge(alfa_div, metadata, by = "SampleID")

# 5.3. Convert to long format

library(tidyr)
library(dplyr)

alfa_long <- alfa_div %>%
  pivot_longer(
    cols = c(Observed, Chao1, Shannon, Simpson),
    names_to = "Index",
    values_to = "Value"
  )

# 5.4. Statistical comparisons

comparisons <- combn(unique(alfa_long$AGUAS), 2, simplify = FALSE)

# 5.5. Colours

colores_fill <- c(
  "Antes" = "#A6CEE6",
  "Después" = "#FDBF6F"
)

colores_line <- c(
  "Antes" = "royalblue4",
  "Después" = "sienna3"
)

# 5.6. Plot

plot_alpha_diversity <- ggplot(
  alfa_long,
  aes(
    x = AGUAS,
    y = Value,
    fill = AGUAS,
    color = AGUAS
  )
) +
  geom_boxplot(
    alpha = 0.9,
    size = 1.2,
    outlier.shape = NA,
    width = 0.6
  ) +
  geom_jitter(
    width = 0.15,
    size = 2,
    alpha = 0.7,
    shape = 21
  ) +
  stat_compare_means(
    comparisons = comparisons,
    test = "wilcox.test",
    paired = TRUE,
    label = "p.signif",
    hide.ns = FALSE,
    size = 5
  ) +
  facet_wrap(~Index, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = colores_fill) +
  scale_color_manual(values = colores_line) +
  labs(
    title = "Alpha diversity",
    x = NULL,
    y = "Diversity index",
    fill = "",
    color = ""
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.title.y = element_text(face = "bold", size = 14),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "bottom",
    legend.text = element_text(size = 12),
    panel.grid = element_blank()
  )

print(plot_alpha_diversity)

## ALPHA DIVERSITY STATISTICAL RESULTS ##

# Merge the alpha diversity table with the metadata for group classification
sampledf <- data.frame(physeq_normalizado@sam_data)
alfa_div$SampleID <- rownames(alfa_div)

# Create a Sample_ID column from the row names
sampledf$SampleID <- rownames(sampledf)
str(sampledf)

sampledf <- sampledf[order(sampledf$SampleID),]

# Change the Sample_ID format in sampledf
sampledf$SampleID <- gsub("-", ".", sampledf$SampleID)

# Wilcoxon test for non-parametric data; the paired argument is set to TRUE below.
resultado_prueba <- wilcox.test(Simpson~ AGUAS, data = alfa_div, paired=TRUE)
resultado_prueba


# 6. GENERATE A BOXPLOT FOR A SPECIFIC PATHWAY

library(phyloseq)
library(ggplot2)
library(ggpubr)
library(dplyr)

# Extract the abundance table
otu <- as.data.frame(otu_table(physeq_normalizado))

# If pathways are in columns, transpose the table
if(!taxa_are_rows(physeq_normalizado)){
  otu <- t(otu)
  otu <- as.data.frame(otu)
}

# Extract the selected pathway
ruta <- data.frame(
  SampleID = colnames(otu),
  P108_PWY = as.numeric(otu["UDPNAGSYN-PWY", ])
)

# Add metadata
metadata <- data.frame(sample_data(physeq_normalizado))
metadata$SampleID <- rownames(metadata)

ruta <- merge(ruta, metadata, by = "SampleID")

# Comparisons
comparisons <- combn(unique(ruta$AGUAS), 2, simplify = FALSE)

# Colours
colores_fill <- c(
  "Antes" = "#A6CEE3",
  "Después" = "#FDBF6F"
)

colores_line <- c(
  "Antes" = "royalblue4",
  "Después" = "sienna3"
)

# Plot
ggplot(
  ruta,
  aes(x = AGUAS,
      y = P108_PWY,
      fill = AGUAS,
      color = AGUAS)
) +
  geom_boxplot(
    alpha = 0.4,
    size = 1.2,
    outlier.shape = NA,
    width = 0.6
  ) +
  geom_jitter(
    width = 0.15,
    size = 2,
    alpha = 0.7,
    shape = 21
  ) +
  stat_compare_means(
    comparisons = comparisons,
    test = "wilcox.test",
    paired = TRUE,
    label = "p.signif",
    hide.ns = FALSE,
    size = 5
  ) +
  scale_fill_manual(values = colores_fill) +
  scale_color_manual(values = colores_line) +
  labs(
    title = "UDPNAGSYN-PWY",
    x = NULL,
    y = "Relative abundance"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title.y = element_text(face = "bold"),
    legend.position = "none"
  )

# 7. BAR PLOT FOR A SPECIFIC PATHWAY (TEST)
library(ggsignif)

# Manually define coordinates for the significance annotation
# Assume that the significance annotation will be placed just above the highest error bar
y_max <- max(df_summary$Media + df_summary$SD) * 1.05

plot_ruta_bar <- ggplot(df_summary, aes(x = Gender, y = Media, fill = Gender)) +
  geom_bar(stat = "identity", alpha = 0.7, width = 0.6, color = "black") +
  geom_errorbar(aes(ymin = Media - SD, ymax = Media + SD), width = 0.2) +
  geom_signif(
    comparisons = comparisons,
    annotations = "*",  # This can be left empty or calculated below
    y_position = y_max,
    tip_length = 0.01,
    textsize = 5,
    vjust = 0.5
  ) +
  labs(
    title = paste("Mean abundance of pathway", ruta_especifica),
    x = "Gender", y = "Mean abundance ± SD"
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11),
    legend.position = "none"
  ) +
  scale_fill_manual(values = c("darkolivegreen3", "mediumpurple1"))

# Display
print(plot_ruta_bar)



# 8. UPSET PLOT
install.packages("ComplexUpset")
library(ComplexUpset)
library(dplyr)

# Create a binary presence/absence table (1 if abundance is greater than zero)
otu_binaria <- otu_table(physeq_normalizado)
otu_binaria[otu_binaria > 0] <- 1

# If pathways are rows, transpose the table
if (taxa_are_rows(physeq_normalizado)) {
  otu_binaria <- t(otu_binaria)
}

# Add group information
metadata <- data.frame(sample_data(physeq_normalizado))

# Group by category (e.g. Age_gender)
grupos <- unique(metadata$Age_gender)

# Create a list to store pathways present in each group
rutas_por_grupo <- list()

for (grupo in grupos) {
  muestras_grupo <- rownames(metadata[metadata$Age_gender == grupo, ])
  rutas_presencia <- colSums(otu_binaria[muestras_grupo, , drop = FALSE]) > 0
  rutas_por_grupo[[grupo]] <- names(rutas_presencia[rutas_presencia])
}

# Check the total number of pathways
total_rutas <- length(colnames(otu_binaria))
cat("Total pathways:", total_rutas, "\n")

# Create a pathway presence/absence matrix by group
library(UpSetR)
library(ComplexHeatmap)  # Alternativa para visualización

# Convert to binary format by group
rutas_union <- unique(unlist(rutas_por_grupo))
matriz_rutas <- sapply(grupos, function(g) rutas_union %in% rutas_por_grupo[[g]])
rownames(matriz_rutas) <- rutas_union

# Visualize the results using an UpSet plot
library(ComplexUpset)
library(tibble)

# Convert to a tibble for the UpSet plot
df_upset <- as.data.frame(matriz_rutas + 0)
df_upset <- rownames_to_column(df_upset, "Ruta")

# Plot
upset(df_upset, intersect = grupos, name = "Shared pathways")



## IMPORTANT: REQUIRED FOR THE CONTINENT-LEVEL ANALYSIS
# Create a new column in the phyloseq object
# Temporarily convert sample_data to a data frame for editing
sample_data_df <- data.frame(sample_data(ps_picrust))

# Create the Continent column using the assignment rules below
sample_data_df$Continent <- with(sample_data_df, 
                                 ifelse(Country %in% c("USA"), "North America",
                                        ifelse(Country %in% c("Ecuador", "Brazil"), "South America",
                                               ifelse(Country %in% c("Japan", "Indonesia", "China", "Taiwan", "Turkey"), "Asia",
                                                      ifelse(Country %in% c("Italy", "Denmark"), "Europe", NA)))))

# Assign the modified data frame back to the phyloseq object
sample_data(ps_picrust) <- sample_data(sample_data_df)

# Check the results
table(sample_data(ps_picrust)$Continent)



# ADONIS TEST TO ASSESS VARIATION IN THE MICROBIOTA
library(vegan)

# Calculate the Bray-Curtis distance matrix
beta.dist.matrix <- vegdist(phy_bactotutable, method = "bray")

# Initialize a table to store the results
resultados <- data.frame(Variable = character(), R2 = numeric(), p = numeric(), stringsAsFactors = FALSE)

# Iterate over each variable
for (var in colnames(metadf)) {
  formula_text <- paste0("beta.dist.matrix ~ ", var)
  model <- adonis2(as.formula(formula_text), data = metadf)
  resultados <- rbind(resultados, data.frame(
    Variable = var,
    R2 = model$R2[1],
    p = model$`Pr(>F)`[1]
  ))
}

# Sort by descending R-squared
resultados <- resultados[order(-resultados$R2), ]
print(resultados)



# GENERATE A BAR PLOT OF THE MOST ABUNDANT METABOLIC PATHWAYS
# 1. EXTRACT THE ABUNDANCE MATRIX AND METADATA
library(phyloseq)
library(dplyr)
library(tidyr)
library(ggplot2)

# Convert abundance data to a data frame
otu_df <- as.data.frame(otu_table(physeq_normalizado))

# Ensure that rows represent samples
if (taxa_are_rows(physeq_normalizado)) {
  otu_df <- t(otu_df)
}

# Add a sample ID column
otu_df <- as.data.frame(otu_df)
otu_df$SampleID <- rownames(otu_df)

# Retrieve metadata
meta_df <- data.frame(sample_data(physeq_normalizado))
meta_df$SampleID <- rownames(meta_df)

# Merge the data
otu_meta <- merge(otu_df, meta_df, by = "SampleID")

# 2. GROUP BY CONTINENT AND CALCULATE THE MEAN FOR EACH PATHWAY
# Temporarily remove the SampleID and Continent columns
ruta_data <- otu_meta %>%
  select(-SampleID) %>%
  group_by(Continent) %>%
  summarise(across(where(is.numeric), mean)) %>%
  ungroup()

# Reshape the data so that pathways are in columns
ruta_long <- ruta_data %>%
  pivot_longer(-Continent, names_to = "Ruta", values_to = "Abundancia")

# 3. SELECT THE MOST ABUNDANT PATHWAYS
top_rutas <- ruta_long %>%
  group_by(Ruta) %>%
  summarise(Abundancia_total = sum(Abundancia)) %>%
  arrange(desc(Abundancia_total)) %>%
  slice_head(n = 10) %>%  # Change to 15 or 30 if preferred
  pull(Ruta)

ruta_filtrada <- ruta_long %>%
  filter(Ruta %in% top_rutas)

# 3. SELECT THE MOST ABUNDANT PATHWAYS (excluding "Reads", if present)
top_rutas <- ruta_long %>%
  filter(Ruta != "Reads") %>%  # <--- Esto elimina la fila no deseada
  group_by(Ruta) %>%
  summarise(Abundancia_total = sum(Abundancia)) %>%
  arrange(desc(Abundancia_total)) %>%
  slice_head(n = 10) %>%  # Change the number as needed
  pull(Ruta)

ruta_filtrada <- ruta_long %>%
  filter(Ruta %in% top_rutas)


# 4. PLOT THE RESULTS
ggplot(ruta_filtrada, aes(x = Continent, y = Abundancia, fill = Ruta)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_brewer(palette = "Set3") +  # 👈 aquí
  labs(
    title = "Most abundant metabolic pathways",
    x = "Continente",
    y = "Relative abundance",
    fill = "Functional pathway (PICRUSt2)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )
