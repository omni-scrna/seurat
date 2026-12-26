#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(rhdf5)
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(obkit)
})

# read_graph(), write_labels()
source("src/io.R")
# flavor_algorithm_id(): map a --flavor name to a Seurat FindClusters algorithm id.
source("src/flavor.R")

args <- cli_schema("src/common/schema/CLUST.json") |>
  cli_params(
    flavor      = cli_param("character", choices = names(FLAVOR_ALGORITHMS)),
    resolution  = "numeric",
    random_seed = "integer",
    n_iter      = cli_param("integer", default = 10L)   # Seurat's default; igraph's own is 2
  ) |>
  cli_outputs("clusters_tsv") |>
  cli_parse()

# logging
print_cmdline()
print_args(args)
output_file <- args$outputs[["clusters_tsv"]]
logger_init(dir = dirname(output_file))   # obkit-events.jsonl next to the output: load, cluster, write


# Reproducibility
set.seed(args$random_seed)

# Load neighbors graph into Seurat Object. Cluster on the connectivities graph
# (UMAP-style affinities); the distances graph is the flat root layout.
with_logger_phase("load", {
  neighbors_graph <- as.Graph(read_graph(args$neighbors_h5)$connectivities)
  if (args$flavor != "leiden_igraph") {   # which works on the graph itself
    so <- CreateSeuratObject(counts = neighbors_graph, assay = "RNA")
    so@graphs$neighbors <- neighbors_graph
  }
})

print_message(sprintf("Neighbors graph dimensions: %d x %d",
                      nrow(neighbors_graph), ncol(neighbors_graph)))


# Map the requested --flavor to a Seurat FindClusters algorithm id (errors if
# --flavor is missing or unknown).
algorithm_seurat_id <- flavor_algorithm_id(args$flavor)


# Run clustering
with_logger_phase("cluster", {
  clusters <- if (args$flavor == "leiden_igraph") {
    leiden_igraph(neighbors_graph, args$resolution, args$random_seed, args$n_iter)
  } else {
    FindClusters(
      so,
      algorithm = algorithm_seurat_id,
      resolution = args$resolution,
      graph.name = "neighbors",
      random.seed = args$random_seed,
      n.iter = args$n_iter,
      verbose = TRUE
    )$seurat_clusters
  }
}, attrs = list(flavor = args$flavor, resolution = args$resolution, n_iter = args$n_iter))

print_message(sprintf("Running clustering .. algorithm: %s ID: %s",
                      args$flavor, algorithm_seurat_id))

# Extract clusters matrix
m_clusters <- data.frame(cell_id = colnames(neighbors_graph),
                         cluster = as.character(clusters))

print_message(sprintf("Cluster matrix dimensions: %d x %d",
                      nrow(m_clusters), ncol(m_clusters)))


# Save cluster matrix as .tsv
with_logger_phase("write", write_labels(m_clusters, output_file))
