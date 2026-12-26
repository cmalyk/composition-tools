#!/usr/bin/env Rscript
# DIFF: marker scores per group with scrapper::scoreMarkers(), for one
# normalization (NORM node) and one clustering (CLUST node).
#
# Input matrix: the NORM node's normalized_h5 (log2-normalized, genes x cells,
# TENx), so delta.mean is a log2 fold change under that normalization.
#
# --groups truth     group by the DATA truth labels: the same cells in the same
#                    groups for every NORM arm, so differences between arms are
#                    the size-factor effect only (Q3 main comparison).
# --groups clusters  group by the CLUST labels: the markers a real analysis
#                    would report (includes any clustering differences).
#
# Output (long, gzipped TSV): one row per (group, gene) with
#   mean, detected                      per-group mean log-expression / detected fraction
#   <effect>_<summary>                  effect in {cohens_d, auc, delta_mean, delta_detected},
#                                       summary in {min, mean, median, max, min_rank}
# delta_mean_mean is the average log2 fold change against the other groups.

suppressPackageStartupMessages({
  library(HDF5Array)
  library(scrapper)
  library(data.table)
  library(obkit)
})

args <- cli_schema("src/common/schema/DIFF.json") |>
  cli_params(
    groups = cli_param("character", choices = c("truth", "clusters"))
  ) |>
  cli_outputs("markers_tsv") |>
  cli_parse()
print_cmdline()
print_args(args)

n_threads <- max(1L, suppressWarnings(as.integer(Sys.getenv("OMP_NUM_THREADS", "1"))),
                 na.rm = TRUE)

# --- expression: TENx genes x cells, as written by the NORM modules
x <- TENxMatrix(args$normalized_h5, group = "matrix")
x <- as(x, "dgCMatrix")
cell_ids <- colnames(x)
print_message(sprintf("matrix: %d genes x %d cells", nrow(x), ncol(x)))

# --- group labels, matched to the matrix columns by cell_id
lab <- if (args$groups == "truth") {
  tr <- fread(args$rawdata_clusters_truth, header = TRUE)
  setNames(as.character(tr$truths), tr$cell_id)
} else {
  cl <- fread(args$clusters_tsv, header = TRUE)
  setNames(as.character(cl$cluster), cl$cell_id)
}
g <- unname(lab[cell_ids])
keep <- !is.na(g)
print_message(sprintf("%d of %d cells have a %s label; %d groups",
                      sum(keep), length(keep), args$groups, length(unique(g[keep]))))
if (length(unique(g[keep])) < 2L) stop("need at least 2 groups for marker scoring")
x <- x[, keep, drop = FALSE]
g <- g[keep]

# --- marker scores
res <- scoreMarkers(x, groups = g, num.threads = n_threads)

effects <- c(cohens_d = "cohens.d", auc = "auc",
             delta_mean = "delta.mean", delta_detected = "delta.detected")
missing <- setdiff(effects, names(res))
if (length(missing)) {
  str(res, max.level = 2)
  stop("scoreMarkers() result lacks: ", paste(missing, collapse = ", "),
       " (check the installed scrapper version's return value)")
}

groups <- colnames(res$mean)
genes <- rownames(x)
tabs <- lapply(groups, function(grp) {
  dt <- data.table(group = grp, gene = genes,
                   mean = res$mean[, grp], detected = res$detected[, grp])
  for (nm in names(effects)) {
    eff <- as.data.frame(res[[effects[[nm]]]][[grp]])
    names(eff) <- paste0(nm, "_", gsub("\\.", "_", names(eff)))
    dt <- cbind(dt, eff)
  }
  dt
})
out <- rbindlist(tabs, use.names = TRUE, fill = TRUE)

fwrite(out, args$outputs[["markers_tsv"]], sep = "\t")
print_message(sprintf("wrote %d rows (%d groups x %d genes): %s",
                      nrow(out), length(groups), length(genes), args$outputs[["markers_tsv"]]))
