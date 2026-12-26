# 02_cholesterol_normalization.R
#
# Calculate cholesterol-related gene representation among
# conserved markers across datasets and cell populations.
#
# Input:
#   data/conserved_markers_revised.rds
#     Named list of data frames; gene symbols in row names.
#   data/cholesterol_genes.rds
#     Character vector of cholesterol-related gene symbols.
#
# Outputs:
#   results/cholesterol_normalization/
#
# Each dataset-cell-population list contributes one percentage.
# Cell-population means give equal weight to contributing datasets.

suppressPackageStartupMessages(library(dplyr))

# --------------------------------------------------------
# 1. CONFIGURATION
# --------------------------------------------------------

marker_file <- "data/conserved_markers_revised.rds"
cholesterol_file <- "data/cholesterol_genes.rds"
output_dir <- "results/cholesterol_normalization"

major_celltypes <- c(
  "Ast", "OLIGO", "Neuron", "OPC", "Microglia"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# --------------------------------------------------------
# 2. LOAD INPUT DATA
# --------------------------------------------------------

if (!file.exists(marker_file)) {
  stop("Marker file not found: ", marker_file)
}

if (!file.exists(cholesterol_file)) {
  stop("Cholesterol gene file not found: ", cholesterol_file)
}

marker_lists <- readRDS(marker_file)
cholesterol_genes <- unique(readRDS(cholesterol_file))

stopifnot(
  is.list(marker_lists),
  !is.null(names(marker_lists)),
  !anyDuplicated(names(marker_lists)),
  is.character(cholesterol_genes),
  length(cholesterol_genes) > 0
)

# --------------------------------------------------------
# 3. CALCULATE DATASET-LEVEL NORMALIZATION
# --------------------------------------------------------

normalization <- do.call(
  rbind,
  lapply(names(marker_lists), function(nm) {

    df <- marker_lists[[nm]]

    if (!is.data.frame(df)) {
      stop("Expected data frame: ", nm)
    }

    genes <- unique(rownames(df))

    total_markers <- length(genes)

    cholesterol_markers <- length(
      intersect(genes, cholesterol_genes)
    )

    # Undefined when no markers were retained
    normalized_rate <- if (total_markers > 0) {
      cholesterol_markers / total_markers
    } else {
      NA_real_
    }

    data.frame(
      Name = nm,
      TotalMarkers = total_markers,
      CholMarkers = cholesterol_markers,
      NormalizedRate = normalized_rate,
      NormalizedPercent = 100 * normalized_rate,
      stringsAsFactors = FALSE
    )
  })
)

rownames(normalization) <- NULL

# --------------------------------------------------------
# 4. EXTRACT DATASET AND CELL-POPULATION LABELS
# --------------------------------------------------------

# Supported list names include:
# GA_ecAD_OLIGO
# RF_accLBD_ConservedMarkers_OLIGO

normalization$CellType <- sub(
  "^.*_",
  "",
  normalization$Name
)

normalization$Dataset <- sub(
  "_[^_]+$",
  "",
  normalization$Name
)

normalization$Dataset <- sub(
  "_ConservedMarkers$",
  "",
  normalization$Dataset
)

stopifnot(
  !anyDuplicated(normalization[c("Dataset", "CellType")]),
  all(normalization$CholMarkers <= normalization$TotalMarkers)
)

# --------------------------------------------------------
# 5. SUMMARIZE BY CELL POPULATION
# --------------------------------------------------------

summarize_normalization <- function(df) {

  df %>%
    group_by(CellType) %>%
    summarise(
      N_Datasets = n(),
      N_ValidDatasets = sum(!is.na(NormalizedPercent)),

      TotalCholMarkers = sum(CholMarkers),
      TotalMarkers = sum(TotalMarkers),

      MeanCholMarkers = mean(CholMarkers),

      PooledPercent = if (
        sum(TotalMarkers) > 0
      ) {
        100 * sum(CholMarkers) / sum(TotalMarkers)
      } else {
        NA_real_
      },

      MeanNormalizedPercent = if (
        all(is.na(NormalizedPercent))
      ) {
        NA_real_
      } else {
        mean(NormalizedPercent, na.rm = TRUE)
      },

      MedianNormalizedPercent = if (
        all(is.na(NormalizedPercent))
      ) {
        NA_real_
      } else {
        median(NormalizedPercent, na.rm = TRUE)
      },

      .groups = "drop"
    ) %>%
    arrange(desc(MeanNormalizedPercent))
}

summary_all <- summarize_normalization(normalization)

normalization_major <- normalization %>%
  filter(CellType %in% major_celltypes)

summary_major <- summarize_normalization(normalization_major)

# --------------------------------------------------------
# 6. VALIDATE RESULTS
# --------------------------------------------------------

stopifnot(
  sum(normalization$TotalMarkers) ==
    sum(vapply(marker_lists, nrow, integer(1))),

  sum(normalization$CholMarkers) ==
    sum(vapply(marker_lists, function(df) {
      length(intersect(rownames(df), cholesterol_genes))
    }, integer(1)))
)

cat("Marker tables:", nrow(normalization), "\n")
cat("Cholesterol genes:", length(cholesterol_genes), "\n")
cat("Total marker occurrences:",
    sum(normalization$TotalMarkers), "\n")
cat("Cholesterol-marker occurrences:",
    sum(normalization$CholMarkers), "\n")

print(summary_major)

# --------------------------------------------------------
# 7. SAVE RESULTS
# --------------------------------------------------------

write.csv(
  normalization,
  file.path(output_dir, "dataset_level_all.csv"),
  row.names = FALSE
)

write.csv(
  normalization_major,
  file.path(output_dir, "dataset_level_major.csv"),
  row.names = FALSE
)

write.csv(
  summary_all,
  file.path(output_dir, "celltype_summary_all.csv"),
  row.names = FALSE
)

write.csv(
  summary_major,
  file.path(output_dir, "celltype_summary_major.csv"),
  row.names = FALSE
)

saveRDS(
  list(
    Dataset_Level_All = normalization,
    Dataset_Level_Major = normalization_major,
    Summary_All = summary_all,
    Summary_Major = summary_major
  ),
  file.path(output_dir, "normalization_results.rds")
)

message("Cholesterol normalization completed.")
