# 04_deg_direction_concordance.R
#
# Direction and concordance of cholesterol-related DEGs
# across disease-versus-control comparisons.
#
# INPUTS:
#   data/deg_lists.rds
#     Named list of Seurat DEG data frames.
#     Expected names: <comparison>_DEGs_<celltype>
#     Gene symbols must be stored as row names.
#
#   data/cholesterol_genes.rds
#     Character vector of cholesterol-related gene symbols.
#
# OUTPUTS:
#   results/deg_direction_concordance/
#
# ASSUMPTIONS:
#   ident.1 = disease; ident.2 = CTRL
#   Positive avg_log2FC = Up in disease
#   Negative avg_log2FC = Down in disease
#
# SIGNIFICANCE:
#   p_val_adj < 0.05
#   abs(avg_log2FC) > 0.25
#
# Concordance is calculated among significant DEG
# occurrences only. It does not represent agreement
# across all tested genes or independent studies.

# --------------------------------------------------------
# 1. CONFIGURATION
# --------------------------------------------------------

deg_file <- "data/deg_lists.rds"
cholesterol_file <- "data/cholesterol_genes.rds"

output_dir <- "results/deg_direction_concordance"

padj_cutoff <- 0.05
log2fc_cutoff <- 0.25

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# --------------------------------------------------------
# 2. LOAD INPUTS
# --------------------------------------------------------

input_files <- c(deg_file, cholesterol_file)

missing_files <- input_files[!file.exists(input_files)]

if (length(missing_files) > 0L) {
  stop(
    "Missing input files: ",
    paste(missing_files, collapse = ", ")
  )
}

deg_lists <- readRDS(deg_file)
cholesterol_genes <- unique(readRDS(cholesterol_file))

stopifnot(
  is.list(deg_lists),
  !is.null(names(deg_lists)),
  !anyDuplicated(names(deg_lists)),
  is.character(cholesterol_genes),
  length(cholesterol_genes) > 0L
)

# --------------------------------------------------------
# 3. EXTRACT SIGNIFICANT CHOLESTEROL DEGs
# --------------------------------------------------------

extract_deg_direction <- function(df, comparison_name) {

  if (!is.data.frame(df)) {
    stop("Expected data frame: ", comparison_name)
  }

  required_columns <- c(
    "avg_log2FC",
    "p_val_adj"
  )

  if (!all(required_columns %in% colnames(df))) {
    stop(
      "Missing DEG statistics in: ",
      comparison_name
    )
  }

  # Support empty DEG tables
  if (nrow(df) == 0L) {
    return(NULL)
  }

  # Reapply significance thresholds for consistency
  keep <- (
    !is.na(df$p_val_adj) &
    !is.na(df$avg_log2FC) &
    df$p_val_adj < padj_cutoff &
    abs(df$avg_log2FC) > log2fc_cutoff &
    rownames(df) %in% cholesterol_genes
  )

  df <- df[keep, , drop = FALSE]

  if (nrow(df) == 0L) {
    return(NULL)
  }

  genes <- rownames(df)

  data.frame(
    Comparison = comparison_name,
    Gene = genes,
    log2FC = df$avg_log2FC,
    AdjustedP = df$p_val_adj,
    Direction = ifelse(
      df$avg_log2FC > 0,
      "Up",
      "Down"
    ),
    stringsAsFactors = FALSE
  )
}

direction_rows <- lapply(
  names(deg_lists),
  function(nm) {
    extract_deg_direction(deg_lists[[nm]], nm)
  }
)

direction_detail <- do.call(
  rbind,
  direction_rows
)

if (is.null(direction_detail) ||
    nrow(direction_detail) == 0L) {
  stop("No significant cholesterol-related DEGs found.")
}

rownames(direction_detail) <- NULL

# --------------------------------------------------------
# 4. IDENTIFY COMPARISON AND CELL POPULATION
# --------------------------------------------------------

# Expected format:
# GA_ecAD_DEGs_OLIGO
# RF_accPDD_DEGs_Ast

if (!all(grepl("_DEGs_", direction_detail$Comparison))) {
  stop("Unexpected DEG list naming convention.")
}

direction_detail$CellType <- sub(
  "^.*_DEGs_",
  "",
  direction_detail$Comparison
)

direction_detail$ComparisonID <- sub(
  "_DEGs_.*$",
  "",
  direction_detail$Comparison
)

# Map multiple comparisons to their source dataset
dataset_mapping <- c(
  RF_accPD = "RF_accLBD",
  RF_accPDD = "RF_accLBD",
  QW_snPD = "QW_snPDPDD",
  QW_snPDD = "QW_snPDPDD",
  JX_puAD = "JX_puADPD",
  JX_puPD = "JX_puADPD",
  TK_snPD = "TK_snPDDLBD",
  TK_snDLBD = "TK_snPDDLBD"
)

direction_detail$Dataset <- direction_detail$ComparisonID

idx <- direction_detail$ComparisonID %in%
  names(dataset_mapping)

direction_detail$Dataset[idx] <- unname(
  dataset_mapping[direction_detail$ComparisonID[idx]]
)

# --------------------------------------------------------
# 5. CALCULATE DIRECTIONAL CONCORDANCE
# --------------------------------------------------------

# One row per cell population and gene
summary_keys <- unique(
  direction_detail[c("CellType", "Gene")]
)

concordance_rows <- lapply(
  seq_len(nrow(summary_keys)),
  function(i) {

    ct <- summary_keys$CellType[i]
    gene <- summary_keys$Gene[i]

    x <- direction_detail[
      direction_detail$CellType == ct &
        direction_detail$Gene == gene,
      ,
      drop = FALSE
    ]

    n_up <- sum(x$Direction == "Up")
    n_down <- sum(x$Direction == "Down")
    n_total <- n_up + n_down

    predominant <- if (n_up > n_down) {
      "Up"
    } else if (n_down > n_up) {
      "Down"
    } else {
      "Tie"
    }

    data.frame(
      CellType = ct,
      Gene = gene,
      N_Comparisons = n_total,
      N_Up = n_up,
      N_Down = n_down,
      ConcordancePercent =
        100 * max(n_up, n_down) / n_total,
      PredominantDirection = predominant,
      stringsAsFactors = FALSE
    )
  }
)

concordance_summary <- do.call(
  rbind,
  concordance_rows
)

concordance_summary <- concordance_summary[
  order(
    concordance_summary$CellType,
    -concordance_summary$N_Comparisons,
    -concordance_summary$ConcordancePercent,
    concordance_summary$Gene
  ),
  ,
  drop = FALSE
]

rownames(concordance_summary) <- NULL

# --------------------------------------------------------
# 6. BUILD DIRECTION MATRICES FOR HEATMAPS
# --------------------------------------------------------

#  1 = Up in disease
# -1 = Down in disease
#  0 = Not identified as significant DEG

celltypes <- unique(direction_detail$CellType)

direction_matrices <- vector(
  "list",
  length(celltypes)
)

names(direction_matrices) <- celltypes

for (ct in celltypes) {

  # All original comparison lists for this cell type
  comparison_names <- names(deg_lists)[
    grepl(paste0("_DEGs_", ct, "$"), names(deg_lists))
  ]

  ct_summary <- concordance_summary[
    concordance_summary$CellType == ct,
    ,
    drop = FALSE
  ]

  gene_order <- ct_summary$Gene

  mat <- matrix(
    0L,
    nrow = length(gene_order),
    ncol = length(comparison_names),
    dimnames = list(
      gene_order,
      comparison_names
    )
  )

  ct_detail <- direction_detail[
    direction_detail$CellType == ct,
    ,
    drop = FALSE
  ]

  for (i in seq_len(nrow(ct_detail))) {

    gene <- ct_detail$Gene[i]
    comparison <- ct_detail$Comparison[i]

    mat[gene, comparison] <- if (
      ct_detail$Direction[i] == "Up"
    ) 1L else -1L
  }

  # Verify recurrence counts
  stopifnot(
    all(
      rowSums(mat != 0L) ==
        ct_summary$N_Comparisons
    )
  )

  direction_matrices[[ct]] <- mat
}

# --------------------------------------------------------
# 7. VALIDATE RESULTS
# --------------------------------------------------------

stopifnot(
  all(direction_detail$Direction %in% c("Up", "Down")),

  all(
    concordance_summary$N_Comparisons ==
      concordance_summary$N_Up +
      concordance_summary$N_Down
  ),

  all(
    concordance_summary$ConcordancePercent >= 50 &
      concordance_summary$ConcordancePercent <= 100
  ),

  !anyDuplicated(
    direction_detail[c("Comparison", "Gene")]
  )
)

# --------------------------------------------------------
# 8. SAVE OUTPUTS
# --------------------------------------------------------

write.csv(
  direction_detail,
  file.path(output_dir, "deg_direction_detail.csv"),
  row.names = FALSE
)

write.csv(
  concordance_summary,
  file.path(output_dir, "deg_concordance_summary.csv"),
  row.names = FALSE
)

saveRDS(
  direction_matrices,
  file.path(output_dir, "deg_direction_matrices.rds")
)

saveRDS(
  list(
    Direction_Detail = direction_detail,
    Concordance_Summary = concordance_summary,
    Direction_Matrices = direction_matrices
  ),
  file.path(output_dir, "deg_direction_results.rds")
)

# --------------------------------------------------------
# 9. REPORT SUMMARY
# --------------------------------------------------------

cat("Significant cholesterol DEG occurrences:",
    nrow(direction_detail), "\n")

cat("Cell populations analyzed:",
    length(direction_matrices), "\n")

cat("\nDirection counts:\n")
print(table(direction_detail$CellType, direction_detail$Direction))

cat("\nTop recurrent genes per population:\n")

for (ct in names(direction_matrices)) {

  cat("\n", ct, "\n")

  print(
    head(
      concordance_summary[
        concordance_summary$CellType == ct,
      ],
      10
    ),
    row.names = FALSE
  )
}

message("DEG direction and concordance analysis completed.")
