# What one stage passes to the next, under the names the sibling modules use. A driver that runs
# the stages in one R process (sc-brrr's fuser) swaps these for an in-memory handoff, so a stage
# must read and write these artifacts only through them. Writers take (object, path).
#
# Depends on Matrix, rhdf5 and data.table; callers attach them.

# Seurat's own threads (kNN search, SNN, ScaleData) default to 1 whatever the machine: take the
# job's share instead (snakemake exports OMP_NUM_THREADS). The graph is the same with 1, 4 or 8.
if (requireNamespace("Seurat", quietly = TRUE))
  Seurat::setThreads(as.integer(Sys.getenv("OMP_NUM_THREADS", "1")), verbose = FALSE)

source("src/read_neighbors.R")
source("src/write_neighbors.R")

.write_tsv <- function(m, path, id_name) {
  dt <- data.table(rownames(m), m)
  setnames(dt, c(id_name, colnames(m)))
  fwrite(dt, path, sep = "\t", quote = FALSE)
  print_message(sprintf("  wrote: %s", path))
}

# embedding: cells x k matrix, cell ids as rownames, PC1..PCk as colnames
write_embeddings <- function(E, path) .write_tsv(E, path, "cell_id")
read_embeddings <- function(path) {
  t <- fread(path, sep = "\t")   # first column = cell ids
  E <- as.matrix(t[, -1, with = FALSE])
  storage.mode(E) <- "double"
  rownames(E) <- as.character(t[[1]])
  E
}

write_loadings <- function(V, path) .write_tsv(V, path, "gene_id")

# graph: list(distances, connectivities), sparse cells x cells matrices with cell ids as dimnames
write_graph <- function(g, path) {
  write_neighbors(path, rownames(g$connectivities), g$distances, g$connectivities)
  print_message(sprintf("  wrote: %s (%d kNN edges, %d SNN edges)",
                        path, length(g$distances@x), length(g$connectivities@x)))
}
# connectivities only: clustering reads nothing else
read_graph <- function(path) list(connectivities = read_neighbors(path, group = "connectivities"))

# labels: data.frame(cell_id, cluster)
write_labels <- function(labels, path) {
  write.table(labels, path, sep = "\t", quote = FALSE, row.names = FALSE)
  print_message(sprintf("  wrote: %s", path))
}
