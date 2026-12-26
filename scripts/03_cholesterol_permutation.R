# 03_cholesterol_permutation.R
#
# Cholesterol-related gene enrichment among conserved markers.
#
# INPUTS
#   data/conserved_markers_revised.rds
#     Named list of revised conserved-marker data frames.
#     Each table has gene symbols as row names.
#
#   data/cholesterol_genes.rds
#     Character vector of cholesterol-related genes.
#
#   data/sct_backgrounds.rds
#     Named list of full SCT gene universes, one per dataset.
#     Each element is a character vector of gene symbols.
#
# OUTPUTS
#   results/cholesterol_permutation/
#
# METHOD
#   Random gene sets matched to the conserved-marker list size
#   are sampled without replacement from the dataset-specific
#   SCT gene universe.
#
#   10,000 permutations per dataset-cell-population test.
#   One-sided empirical enrichment p-values.
#   Exact hypergeometric p-values.
#   Benjamini-Hochberg FDR correction across completed tests.
#
# This analysis evaluates gene-set overrepresentation.
# It does not measure cholesterol-metabolism activity.

# --------------------------------------------------------
# 1. CONFIGURATION
# --------------------------------------------------------

marker_file <- "data/conserved_markers_revised.rds"
cholesterol_file <- "data/cholesterol_genes.rds"
background_file <- "data/sct_backgrounds.rds"

output_dir <- "results/cholesterol_permutation"

major_celltypes <- c(
  "Ast", "OLIGO", "Neuron", "OPC", "Microglia"
)

n_perm <- 10000L
random_seed <- 123L

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# --------------------------------------------------------
# 2. LOAD INPUTS
# --------------------------------------------------------

input_files <- c(
  marker_file,
  cholesterol_file,
  background_file
)

missing_files <- input_files[!file.exists(input_files)]

if (length(missing_files) > 0L) {
  stop(
    "Missing input files: ",
    paste(missing_files, collapse = ", ")
  )
}

marker_lists <- readRDS(marker_file)
cholesterol_genes <- unique(readRDS(cholesterol_file))
sct_backgrounds <- readRDS(background_file)

stopifnot(
  is.list(marker_lists),
  is.list(sct_backgrounds),
  is.character(cholesterol_genes),
  length(cholesterol_genes) > 0L,
  !is.null(names(marker_lists)),
  !is.null(names(sct_backgrounds)),
  !anyDuplicated(names(marker_lists)),
  !anyDuplicated(names(sct_backgrounds)),
  n_perm > 0L
)

# --------------------------------------------------------
# 3. IDENTIFY DATASETS AND CELL POPULATIONS
# --------------------------------------------------------

marker_info <- data.frame(
  Name = names(marker_lists),
  stringsAsFactors = FALSE
)

marker_info$CellType <- sub(
  "^.*_",
  "",
  marker_info$Name
)

marker_info$Dataset <- sub(
  "_[^_]+$",
  "",
  marker_info$Name
)

# Support both:
# GA_ecAD_OLIGO
# RF_accLBD_ConservedMarkers_OLIGO

marker_info$Dataset <- sub(
  "_ConservedMarkers$",
  "",
  marker_info$Dataset
)

marker_info <- marker_info[
  marker_info$CellType %in% major_celltypes,
  ,
  drop = FALSE
]

stopifnot(
  nrow(marker_info) > 0L,
  !anyDuplicated(marker_info[c("Dataset", "CellType")]),
  all(marker_info$Dataset %in% names(sct_backgrounds))
)

# --------------------------------------------------------
# 4. PERMUTATION FUNCTION
# --------------------------------------------------------

permute_cholesterol <- function(
    marker_genes,
    background_genes,
    cholesterol_genes,
    n_perm = 10000L
) {

  marker_genes <- unique(marker_genes)
  background_genes <- unique(background_genes)
  cholesterol_genes <- unique(cholesterol_genes)

  if (!is.character(marker_genes) ||
      !is.character(background_genes) ||
      !is.character(cholesterol_genes)) {
    stop("All gene inputs must be character vectors.")
  }

  if (anyNA(marker_genes) ||
      anyNA(background_genes) ||
      anyNA(cholesterol_genes)) {
    stop("Gene inputs must not contain NA.")
  }

  if (length(background_genes) == 0L) {
    stop("SCT background is empty.")
  }

  if (length(n_perm) != 1L ||
      !is.finite(n_perm) ||
      n_perm < 1 ||
      n_perm != floor(n_perm)) {
    stop("n_perm must be a positive integer.")
  }

  missing_markers <- setdiff(
    marker_genes,
    background_genes
  )

  if (length(missing_markers) > 0L) {
    stop(
      "Markers absent from SCT background: ",
      paste(head(missing_markers, 10), collapse = ", ")
    )
  }

  N <- length(background_genes)

  K <- length(intersect(
    background_genes,
    cholesterol_genes
  ))

  n_markers <- length(marker_genes)

  observed <- length(intersect(
    marker_genes,
    cholesterol_genes
  ))

  if (K == 0L) {
    stop("No cholesterol genes in SCT background.")
  }

  if (n_markers > N) {
    stop("Marker list exceeds background size.")
  }

  # Theoretical expected overlap
  expected <- n_markers * K / N

  # Fold enrichment
  fold_enrichment <- if (expected > 0) {
    observed / expected
  } else {
    NA_real_
  }

  # Empty marker list: no enrichment evidence
  if (n_markers == 0L) {

    empirical_p <- 1
    exact_p <- 1

  } else {

    # Random gene sets matched to marker-list size
    random_counts <- replicate(
      n_perm,
      {
        sampled_genes <- sample(
          background_genes,
          size = n_markers,
          replace = FALSE
        )

        sum(sampled_genes %in% cholesterol_genes)
      }
    )

    # One-sided empirical enrichment p-value
    empirical_p <- (
      sum(random_counts >= observed) + 1
    ) / (n_perm + 1)

    # Exact hypergeometric enrichment p-value
    exact_p <- phyper(
      q = observed - 1,
      m = K,
      n = N - K,
      k = n_markers,
      lower.tail = FALSE
    )
  }

  data.frame(
    BackgroundGenes = N,
    BackgroundCholGenes = K,
    TotalMarkers = n_markers,
    ObservedChol = observed,
    ExpectedChol = expected,
    FoldEnrichment = fold_enrichment,
    EmpiricalP = empirical_p,
    ExactP = exact_p,
    N_Permutations = n_perm
  )
}

# --------------------------------------------------------
# 5. RUN PERMUTATIONS
# --------------------------------------------------------

set.seed(random_seed)

results <- vector("list", nrow(marker_info))

for (i in seq_len(nrow(marker_info))) {

  nm <- marker_info$Name[i]
  ds <- marker_info$Dataset[i]
  ct <- marker_info$CellType[i]

  message(
    "Processing ", i, "/", nrow(marker_info),
    ": ", ds, " | ", ct
  )

  marker_genes <- rownames(marker_lists[[nm]])

  background_genes <- sct_backgrounds[[ds]]

  res <- permute_cholesterol(
    marker_genes = marker_genes,
    background_genes = background_genes,
    cholesterol_genes = cholesterol_genes,
    n_perm = n_perm
  )

  res$Name <- nm
  res$Dataset <- ds
  res$CellType <- ct

  results[[i]] <- res
}

# --------------------------------------------------------
# 6. COMBINE RESULTS AND APPLY BH-FDR
# --------------------------------------------------------

permutation_final <- do.call(rbind, results)

rownames(permutation_final) <- NULL

permutation_final <- permutation_final[
  c(
    "Name",
    "Dataset",
    "CellType",
    "BackgroundGenes",
    "BackgroundCholGenes",
    "TotalMarkers",
    "ObservedChol",
    "ExpectedChol",
    "FoldEnrichment",
    "EmpiricalP",
    "ExactP",
    "N_Permutations"
  )
]

permutation_final$FDR <- p.adjust(
  permutation_final$EmpiricalP,
  method = "BH"
)

# --------------------------------------------------------
# 7. VALIDATE RESULTS
# --------------------------------------------------------

stopifnot(
  nrow(permutation_final) == nrow(marker_info),

  all(permutation_final$EmpiricalP >= 0 &
      permutation_final$EmpiricalP <= 1),

  all(permutation_final$ExactP >= 0 &
      permutation_final$ExactP <= 1),

  all(permutation_final$FDR >= 0 &
      permutation_final$FDR <= 1),

  all(permutation_final$ObservedChol <=
      permutation_final$TotalMarkers)
)

# --------------------------------------------------------
# 8. SUMMARIZE BY CELL POPULATION
# --------------------------------------------------------

summary_rows <- lapply(
  split(permutation_final, permutation_final$CellType),
  function(df) {

    data.frame(
      CellType = df$CellType[1],
      N_Datasets = nrow(df),

      TotalCholMarkers = sum(df$ObservedChol),

      MeanFold = if (all(is.na(df$FoldEnrichment))) {
        NA_real_
      } else {
        mean(df$FoldEnrichment, na.rm = TRUE)
      },

      MedianFold = if (all(is.na(df$FoldEnrichment))) {
        NA_real_
      } else {
        median(df$FoldEnrichment, na.rm = TRUE)
      },

      SigDatasets_P = sum(df$EmpiricalP < 0.05),
      SigDatasets_FDR = sum(df$FDR < 0.05),

      PercentSig_FDR = 100 * mean(df$FDR < 0.05)
    )
  }
)

permutation_summary <- do.call(
  rbind,
  summary_rows
)

rownames(permutation_summary) <- NULL

permutation_summary <- permutation_summary[
  order(-permutation_summary$MeanFold),
  ,
  drop = FALSE
]

# --------------------------------------------------------
# 9. SAVE RESULTS
# --------------------------------------------------------

write.csv(
  permutation_final,
  file.path(output_dir, "permutation_dataset_level.csv"),
  row.names = FALSE
)

write.csv(
  permutation_summary,
  file.path(output_dir, "permutation_celltype_summary.csv"),
  row.names = FALSE
)

saveRDS(
  list(
    Dataset_Level = permutation_final,
    CellType_Summary = permutation_summary
  ),
  file.path(output_dir, "permutation_results.rds")
)

# --------------------------------------------------------
# 10. REPORT SUMMARY
# --------------------------------------------------------

cat("\nCompleted tests:", nrow(permutation_final), "\n")
cat(
  "Total observed cholesterol-marker occurrences:",
  sum(permutation_final$ObservedChol), "\n"
)

cat("\nFDR-significant tests by cell population:\n")

print(
  table(
    permutation_final$CellType,
    permutation_final$FDR < 0.05
  )
)

cat("\nCell-population summary:\n")
print(permutation_summary, row.names = FALSE)

message("Cholesterol permutation analysis completed.")
