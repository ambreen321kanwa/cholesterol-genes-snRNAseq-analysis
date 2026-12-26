
# 01_conserved_marker_filtering.R
# Re-filter previously identified conserved-marker candidates.
#
# Input: named RDS list of data frames from Seurat FindConservedMarkers().
# Rows are genes; columns contain group-specific statistics:
#   <group>_p_val_adj, <group>_avg_log2FC,
#   <group>_pct.1, <group>_pct.2
#
# Criteria must be satisfied in every group:
#   adjusted p-value < 0.05
#   avg_log2FC > 0.25
#   pct.1 - pct.2 >= 0.10
#
# This script filters previously selected candidates; it does not
# rerun genome-wide marker discovery or recalculate adjusted p-values.

suppressPackageStartupMessages(library(openxlsx))

# ---- User configuration ----
input_file <- "data/conserved_markers_original.rds"
output_dir <- "results/conserved_marker_filtering"

padj_cutoff <- 0.05
log2fc_cutoff <- 0.25
specificity_cutoff <- 0.10

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}

original_markers <- readRDS(input_file)

stopifnot(
  is.list(original_markers),
  !is.null(names(original_markers)),
  !anyDuplicated(names(original_markers))
)

# ---- Filter one dataset-cell-population table ----
filter_conserved_markers <- function(df, table_name) {

  if (!is.data.frame(df)) {
    stop("Expected data frame: ", table_name)
  }

  groups <- sub(
    "_p_val_adj$", "",
    grep("_p_val_adj$", colnames(df), value = TRUE)
  )

  if (length(groups) == 0L) {
    stop("No genotype-specific adjusted p-values: ", table_name)
  }

  required <- unlist(lapply(groups, function(g) {
    paste0(g, c(
      "_p_val_adj", "_avg_log2FC", "_pct.1", "_pct.2"
    ))
  }))

  missing_columns <- setdiff(required, colnames(df))

  if (length(missing_columns) > 0L) {
    stop(
      "Missing columns in ", table_name, ": ",
      paste(missing_columns, collapse = ", ")
    )
  }

  if (nrow(df) == 0L) {
    return(list(
      filtered = df,
      summary = data.frame(
        Dataset_CellType = table_name,
        N_Groups = length(groups),
        Original = 0L,
        Pass_AdjustedP = 0L,
        Pass_Log2FC = 0L,
        Pass_Specificity = 0L,
        Revised = 0L
      )
    ))
  }

  adj_p <- as.matrix(
    df[, paste0(groups, "_p_val_adj"), drop = FALSE]
  )
  fc <- as.matrix(
    df[, paste0(groups, "_avg_log2FC"), drop = FALSE]
  )
  pct1 <- as.matrix(
    df[, paste0(groups, "_pct.1"), drop = FALSE]
  )
  pct2 <- as.matrix(
    df[, paste0(groups, "_pct.2"), drop = FALSE]
  )

  pass_p <- rowSums(
    is.finite(adj_p) & adj_p < padj_cutoff
  ) == length(groups)

  pass_fc <- rowSums(
    is.finite(fc) & fc > log2fc_cutoff
  ) == length(groups)

  delta_pct <- pct1 - pct2

  pass_specificity <- rowSums(
    is.finite(delta_pct) &
      delta_pct >= specificity_cutoff
  ) == length(groups)

  pass_all <- pass_p & pass_fc & pass_specificity

  list(
    filtered = df[pass_all, , drop = FALSE],
    summary = data.frame(
      Dataset_CellType = table_name,
      N_Groups = length(groups),
      Original = nrow(df),
      Pass_AdjustedP = sum(pass_p),
      Pass_Log2FC = sum(pass_fc),
      Pass_Specificity = sum(pass_specificity),
      Revised = sum(pass_all)
    )
  )
}

# ---- Process every table ----
results <- lapply(names(original_markers), function(nm) {
  filter_conserved_markers(original_markers[[nm]], nm)
})

names(results) <- names(original_markers)

revised_markers <- lapply(results, function(x) x$filtered)

filtering_summary <- do.call(
  rbind,
  lapply(results, function(x) x$summary)
)

rownames(filtering_summary) <- NULL

filtering_summary$RetentionPercent <- ifelse(
  filtering_summary$Original > 0,
  100 * filtering_summary$Revised /
    filtering_summary$Original,
  NA_real_
)

filtering_summary$RetentionPercent <- round(
  filtering_summary$RetentionPercent, 2
)

# ---- Validation ----
stopifnot(
  identical(names(original_markers), names(revised_markers)),
  all(vapply(names(original_markers), function(nm) {
    all(
      rownames(revised_markers[[nm]]) %in%
        rownames(original_markers[[nm]])
    )
  }, logical(1)))
)

# ---- Save outputs ----
saveRDS(
  revised_markers,
  file.path(output_dir, "conserved_markers_revised.rds")
)

write.csv(
  filtering_summary,
  file.path(output_dir, "filtering_summary.csv"),
  row.names = FALSE
)

openxlsx::write.xlsx(
  filtering_summary,
  file = file.path(output_dir, "filtering_summary.xlsx"),
  rowNames = FALSE,
  overwrite = TRUE
)

cat("Tables processed:", length(revised_markers), "\n")
cat("Original marker occurrences:",
    sum(filtering_summary$Original), "\n")
cat("Revised marker occurrences:",
    sum(filtering_summary$Revised), "\n")
cat("Overall retention (%):",
    round(100 * sum(filtering_summary$Revised) /
            sum(filtering_summary$Original), 2), "\n")
cat("Results saved in:", output_dir, "\n")
