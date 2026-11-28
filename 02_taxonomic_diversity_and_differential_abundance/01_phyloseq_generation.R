library(phyloseq)
library(qiime2R)

# ============================================================
# PHYLOSEQ OBJECT GENERATION
# ============================================================
# This script can be used for both anatomical sites:
# - Face
# - Forearm
#
# To process forearm samples, replace the face-specific input
# paths and output filename with the corresponding forearm
# paths and filenames, as indicated in the comments below.
# ============================================================

# --- Face samples ---

physeq <- qza_to_phyloseq(
  features = "path/to/face/table.qza",
  taxonomy = "path/to/face/taxonomy.qza"
)

metadata <- read.table(
  "path/to/metadata_face.tsv",
  header = TRUE,
  sep = "\t",
  row.names = 1,
  comment.char = "",
  quote = "",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

metadata <- metadata[sample_names(physeq), ]

sample_data(physeq) <- sample_data(metadata)

saveRDS(
  physeq,
  file = "physeq_face.rds"
)

# ============================================================
# FOREARM SAMPLES
# ============================================================
# To generate the phyloseq object for forearm samples, use the
# same procedure, replacing the paths above with:
#
# features = "path/to/forearm/table.qza"
# taxonomy = "path/to/forearm/taxonomy.qza"
# metadata file = "path/to/metadata_forearm.tsv"
# output file = "physeq_forearm.rds"
#
# Make sure that the sample IDs in the metadata file match
# those in the corresponding QIIME 2 feature table.
# ============================================================
