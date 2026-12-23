#!/usr/bin/env Rscript
# kNN module (Seurat-backed) for omnibenchmark: Seurat::FindNeighbors on an embedding.
#
# One entrypoint, two stages: NNG (--embedding_tsv -> neighbors_h5) and NNG_C
# (--corrected_tsv -> neighbors_corrected_h5), as the sibling kNN modules.
#
# Output (src/write_neighbors.R), what Seurat produces and nothing else:
#   distances       the k-nearest-neighbour graph (each cell's n_neighbors - 1
#                   neighbours, itself excluded), weighted by Euclidean distance in
#                   the embedding. Seurat returns the neighbour sets, not their
#                   distances, alongside the SNN graph; the distances are recomputed
#                   for those pairs in `write`, so the search runs once.
#   connectivities  Seurat's shared-nearest-neighbour graph: the Jaccard index of
#                   the neighbour sets, each cell itself included, pruned below
#                   --prune_snn, diagonal 1. What FindClusters clusters on in a
#                   default Seurat workflow.
#
# --n_neighbors is Seurat's k.param: it counts the cell itself, like scanpy's
# n_neighbors. The other parameters default to FindNeighbors' own values: annoy
# with 50 trees, prune.SNN = 1/15. --n_dims picks the first PCs (0, the default:
# all the embedding has; Seurat's own default is 1:10).
# --random_seed is part of the stage's contract but does not change the graph:
# FindNeighbors takes no seed and Seurat's annoy index is deterministic.
#
# Phases (obkit-events.jsonl): load (TSV -> matrix), knn (FindNeighbors), write.

suppressPackageStartupMessages({
  library(Matrix)
  library(rhdf5)
  library(Seurat)
  library(data.table)
  library(obkit)
})

source("src/write_neighbors.R")

argv <- commandArgs(trailingOnly = TRUE)
stage <- if ("--corrected_tsv" %in% argv) "NNG_C" else "NNG"
input_id  <- c(NNG = "embedding_tsv", NNG_C = "corrected_tsv")[[stage]]
output_id <- c(NNG = "neighbors_h5", NNG_C = "neighbors_corrected_h5")[[stage]]

args <- cli_schema(sprintf("src/common/schema/%s.json", stage)) |>
  cli_params(
    n_neighbors = "integer",   # neighbourhood size, the cell itself included (k.param)
    random_seed = "integer",
    nn_method   = cli_param("character", default = "annoy", choices = c("annoy", "rann")),
    n_trees     = cli_param("integer", default = 50L),      # annoy trees
    prune_snn   = cli_param("numeric", default = 1 / 15),   # SNN edges below this are removed
    n_dims      = cli_param("integer", default = 0L)        # first PCs to use (0: all)
  ) |>
  cli_outputs(output_id) |>
  cli_parse(argv)

main <- function() {
  print_cmdline()
  print_args(args)

  out <- args$outputs[[output_id]]
  logger_init(dir = dirname(out))   # obkit-events.jsonl next to the output
  set.seed(args$random_seed)

  # attrs are evaluated after the block, so they can use what it created
  with_logger_phase("load", {
    t <- fread(args[[input_id]], sep = "\t")
    emb <- as.matrix(t[, -1, with = FALSE])
    storage.mode(emb) <- "double"
    rownames(emb) <- as.character(t[[1]])
    if (args$n_dims > 0) emb <- emb[, seq_len(min(args$n_dims, ncol(emb))), drop = FALSE]
  }, attrs = list(n_cells = nrow(emb), n_dims = ncol(emb)))

  graphs <- with_logger_phase("knn", {
    FindNeighbors(emb, k.param = args$n_neighbors, nn.method = args$nn_method,
                  n.trees = args$n_trees, annoy.metric = "euclidean",
                  prune.SNN = args$prune_snn, compute.SNN = TRUE, verbose = FALSE)
  }, attrs = list(n_neighbors = args$n_neighbors, nn_method = args$nn_method))

  with_logger_phase("write", {
    dist <- knn_distances(graphs$nn, emb)
    write_neighbors(out, rownames(emb), dist, graphs$snn)
    print_message(sprintf("  wrote: %s (%d kNN edges, %d SNN edges)",
                          out, length(dist@x), length(graphs$snn@x)))
  }, attrs = list(path = out, distances_nnz = length(dist@x),
                  connectivities_nnz = length(graphs$snn@x)))
}

if (sys.nframe() == 0L) {
  main()
}
