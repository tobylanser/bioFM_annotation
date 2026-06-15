#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(limma)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  hit <- grep(paste0("^", name, "="), args, value = TRUE)
  if (length(hit) == 0) return(default)
  sub(paste0("^", name, "="), "", hit[[1]])
}

base_dir <- get_arg("--base", "/dartfs-hpc/rc/home/t/f007z2t/lamprey_annotation")
stats_csv <- get_arg("--stats", file.path(base_dir, "RESULTS/tables/human_indexed_similarity_stats.csv"))
out_prefix <- get_arg("--out-prefix", file.path(base_dir, "RESULTS/tables/human_indexed_cameraPR"))
min_genes <- as.integer(get_arg("--min-genes", "15"))
max_genes <- as.integer(get_arg("--max-genes", "500"))

lib_dirs <- c(
  file.path(base_dir, "R_libs"),
  file.path(base_dir, "SCRIPTS/R_libs"),
  .libPaths()
)
.libPaths(unique(lib_dirs[file.exists(lib_dirs)]))

if (!requireNamespace("msigdbr", quietly = TRUE)) {
  stop("Missing R package msigdbr. Install it in the project R_libs before running this script.")
}
suppressPackageStartupMessages(library(msigdbr))

load_msig <- function(collection, subcollection) {
  # Support both newer collection/subcollection names and older category APIs.
  msig <- tryCatch(
    msigdbr(species = "Homo sapiens", collection = collection, subcollection = subcollection),
    error = function(e) NULL
  )
  if (is.null(msig) || nrow(msig) == 0) {
    msig <- tryCatch(
      msigdbr(species = "Homo sapiens", category = collection, subcategory = subcollection),
      error = function(e) NULL
    )
  }
  if (is.null(msig) || nrow(msig) == 0) {
    stop(sprintf("No MSigDB rows for %s:%s", collection, subcollection))
  }
  msig
}

run_camera <- function(df, score_col, msig, collection_label) {
  scores <- as.numeric(df[[score_col]])
  names(scores) <- df$human_symbol
  keep <- is.finite(scores) & !is.na(names(scores)) & names(scores) != ""
  scores <- scores[keep]

  # cameraPR requires unique feature names.
  dup <- duplicated(names(scores))
  if (any(dup)) {
    stop(sprintf("Duplicate human symbols after collapse for %s", score_col))
  }

  gene_sets <- split(msig$gene_symbol, msig$gs_name)
  gene_sets <- lapply(gene_sets, unique)
  gene_sets <- gene_sets[
    vapply(gene_sets, function(x) {
      n <- sum(x %in% names(scores))
      n >= min_genes && n <= max_genes
    }, logical(1))
  ]
  if (length(gene_sets) == 0) {
    stop(sprintf("No valid gene sets for %s after size filter", collection_label))
  }

  idx <- ids2indices(gene_sets, names(scores))
  res <- cameraPR(scores, idx)
  res$Pathway <- rownames(res)
  res$Collection <- collection_label
  res$Statistic <- score_col
  res <- res[, c("Collection", "Statistic", "Pathway", "NGenes", "Direction", "PValue", "FDR")]
  rownames(res) <- NULL
  res
}

message("Reading ", stats_csv)
df <- read.csv(stats_csv, stringsAsFactors = FALSE)
required <- c("human_symbol", "max_lamprey", "mean_top5_lamprey", "delta_lamprey_vs_octopus")
missing <- setdiff(required, colnames(df))
if (length(missing) > 0) {
  stop(sprintf("Stats table lacks required columns: %s", paste(missing, collapse = ", ")))
}

collections <- list(
  REACTOME = load_msig("C2", "CP:REACTOME"),
  GO_BP = load_msig("C5", "GO:BP")
)
stats <- c("max_lamprey", "mean_top5_lamprey", "delta_lamprey_vs_octopus")

all_results <- list()
for (collection_name in names(collections)) {
  msig <- collections[[collection_name]]
  message(sprintf("Running %s with %d MSigDB rows", collection_name, nrow(msig)))
  per_collection <- lapply(stats, function(score_col) {
    res <- run_camera(df, score_col, msig, collection_name)
    message(sprintf("  %s / %s: %d pathways", collection_name, score_col, nrow(res)))
    res
  })
  out <- do.call(rbind, per_collection)
  out_path <- sprintf("%s_%s.csv", out_prefix, collection_name)
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  write.csv(out, out_path, row.names = FALSE)
  message("Wrote ", out_path)
  all_results[[collection_name]] <- out
}

combined <- do.call(rbind, all_results)
combined_path <- sprintf("%s_all.csv", out_prefix)
write.csv(combined, combined_path, row.names = FALSE)
message("Wrote ", combined_path)
