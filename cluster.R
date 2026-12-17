#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(HDF5Array)
  library(rhdf5)
  library(Seurat)
  library(Matrix)
  library(obkit)
})

# read_neighbors(): load a CSR neighbors graph from a *_neighbors.h5 file.
source("src/read_neighbors.R")
# flavor_algorithm_id(): map a --flavor name to a Seurat FindClusters algorithm id.
source("src/flavor.R")

args <- cli_schema("src/common/schema/CLUST.json") |>
  cli_params(
    flavor      = cli_param("character", choices = names(FLAVOR_ALGORITHMS)),
    resolution  = "numeric",
    random_seed = "integer"
  ) |>
  cli_outputs("clusters_tsv") |>
  cli_parse()

# logging
print_cmdline()
print_args(args)


# Reproducibility
set.seed(args$random_seed)

# Load neighbors graph into Seurat Object. Cluster on the connectivities graph
# (UMAP-style affinities); the distances graph is the flat root layout.
neighbors_mat <- read_neighbors(args$neighbors_h5, group = "connectivities")

neighbors_graph <- as.Graph(neighbors_mat)

print_message(sprintf("Neighbors graph dimensions: %d x %d", 
                      nrow(neighbors_graph), ncol(neighbors_graph)))

so <- CreateSeuratObject(
  counts = neighbors_graph,
  assay = "RNA"
)

so@graphs$neighbors <- neighbors_graph


# Map the requested --flavor to a Seurat FindClusters algorithm id (errors if
# --flavor is missing or unknown).
algorithm_seurat_id <- flavor_algorithm_id(args$flavor)


# Run clustering
so <- FindClusters(
  so,
  algorithm = algorithm_seurat_id,
  resolution = args$resolution,
  graph.name = "neighbors",
  random.seed = args$random_seed,
  verbose = TRUE
)

print_message(sprintf("Running clustering .. algorithm: %s ID: %s",
                      args$flavor, algorithm_seurat_id))

# Extract clusters matrix
m_clusters <- data.frame(cell_id = colnames(so),
                         cluster = as.character(so$seurat_clusters))

print_message(sprintf("Cluster matrix dimensions: %d x %d",
                      nrow(m_clusters), ncol(m_clusters)))


# Save cluster matrix as .tsv
output_file <- args$outputs[["clusters_tsv"]]

print_message(sprintf("Writing to: %s", output_file))

write.table(
  m_clusters,
  file = output_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(file.info(output_file)[, c("size", "ctime")])
