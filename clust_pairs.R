#!/usr/bin/env Rscript
# CLUST_X (gather, group_by DATA): ARI between clusterings of one dataset that
# differ only in the NORM module and/or the CLUST random seed.
#
# Pair types (column `differs_in`):
#   norm        same seed, different NORM          -> the Q2 effect
#   seed        same NORM, different seed          -> chance baseline
#   norm+seed   different NORM and seed            -> both together
# A norm-ARI close to the seed-ARI means the normalization changes the
# clustering no more than rerunning Leiden with another seed does.
#
# Everything about a member (files, modules, parameters) comes from its gather
# record (src/fanin.R), never from its output path.

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(obkit)
})
source("src/fanin.R")

args <- cli_schema("src/common/schema/CLUST_X.json") |>
  cli_outputs("cluster_pairs_tsv") |>
  cli_parse()
print_cmdline()
print_args(args)
if (is.null(args$from_files)) stop("CLUST_X is a gather: --from-files is required")

members <- manifest_members(args$from_files, "clusters_tsv")
members <- Filter(function(m) m$lineage[[length(m$lineage)]]$stage == "CLUST", members)
if (length(members) < 2L) stop("fewer than 2 CLUST members in ", args$from_files)
print_message(sprintf("%d clusterings", length(members)))

# adjusted Rand index (Hubert & Arabie 1985) from the contingency table
ari <- function(a, b) {
  tab <- table(a, b)
  comb2 <- function(n) n * (n - 1) / 2
  n <- sum(tab)
  sum_ij <- sum(comb2(tab))
  sum_a <- sum(comb2(rowSums(tab)))
  sum_b <- sum(comb2(colSums(tab)))
  expected <- sum_a * sum_b / comb2(n)
  maximum <- (sum_a + sum_b) / 2
  if (maximum == expected) return(NA_real_)
  (sum_ij - expected) / (maximum - expected)
}

# one member -> what identifies it: every lineage node as "module + parameters",
# with NORM and the CLUST random_seed pulled out separately
describe <- function(m) {
  lin <- m$lineage
  parts <- character(0)
  norm <- NA_character_
  seed <- NA_character_
  for (e in lin) {
    p <- e$parameters
    if (e$stage == "NORM") {
      norm <- paste0(e$module, if (!is.null(e$params)) paste0(".", e$params) else "")
      next
    }
    if (e$stage == "CLUST" && !is.null(p$random_seed)) {
      seed <- as.character(p$random_seed)
      p$random_seed <- NULL
    }
    pj <- if (length(p)) as.character(toJSON(p[order(names(p))], auto_unbox = TRUE)) else ""
    parts <- c(parts, paste(e$stage, e$module, pj, sep = "|"))
  }
  list(key = paste(parts, collapse = " / "), norm = norm, seed = seed)
}

info <- lapply(members, describe)
labels <- lapply(members, function(m) {
  d <- fread(m$files$clusters_tsv, header = TRUE)
  setNames(as.character(d$cluster), d$cell_id)
})

rows <- list()
for (i in seq_along(members)) for (j in seq_along(members)) {
  if (j <= i) next
  a <- info[[i]]; b <- info[[j]]
  if (a$key != b$key) next                       # differ elsewhere: not comparable
  d_norm <- !identical(a$norm, b$norm)
  d_seed <- !identical(a$seed, b$seed)
  if (!d_norm && !d_seed) next
  cells <- intersect(names(labels[[i]]), names(labels[[j]]))
  la <- labels[[i]][cells]; lb <- labels[[j]][cells]
  base <- member_lineage_cols(members[[i]], "clust")
  base <- base[!names(base) %in% c("norm", "clust_random_seed")]
  rows[[length(rows) + 1L]] <- c(base, list(
    differs_in = if (d_norm && d_seed) "norm+seed" else if (d_norm) "norm" else "seed",
    norm_a = a$norm, norm_b = b$norm, seed_a = a$seed, seed_b = b$seed,
    n_cells = length(cells),
    n_clusters_a = length(unique(la)), n_clusters_b = length(unique(lb)),
    ari = ari(la, lb)
  ))
}

if (!length(rows)) stop("no comparable pairs: check that NORM arms share every downstream setting")
out <- rbindlist(lapply(rows, as.data.table), use.names = TRUE, fill = TRUE)
fwrite(out, args$outputs[["cluster_pairs_tsv"]], sep = "\t")
print_message(sprintf("wrote %d pairs: %s", nrow(out), args$outputs[["cluster_pairs_tsv"]]))
