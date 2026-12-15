#!/usr/bin/env Rscript
# PCA module (Seurat-backed) for omnibenchmark.
#
# Solvers:
#   approximate — Seurat::RunPCA(approx = TRUE)  [IRLBA]
#   exact       — Seurat::RunPCA(approx = FALSE) [full SVD]
#
# Phases (obkit-events.jsonl):
#   load      h5 -> dgCMatrix -> Seurat object (everything that gets the input
#             into the framework's expected in-memory form).
#   densify   ScaleData(do.scale = FALSE) — allocates a dense
#             (n_genes × n_cells) double matrix in the `scale.data` layer
#             because that's what RunPCA reads from. This is the memory
#             elephant for Seurat: ~n_genes * n_cells * 8 bytes.
#   pca       RunPCA (IRLBA or full SVD).
#   write     TSV serialization.
#
# Mean-center only (do.scale = FALSE) to match scanpy/scrapper/rapids,
# which don't divide by per-gene std. Seurat's default ScaleData does both.

suppressPackageStartupMessages({
  library(Matrix)
  library(HDF5Array)
  library(Seurat)
  library(data.table)
  library(obkit)
})

args <- cli_schema("src/common/schema/PCA.json") |>
  cli_params(
    solver       = cli_param("character", choices = c("approximate", "exact")),
    n_components = "integer",
    random_seed  = "integer"
  ) |>
  cli_outputs("embedding_tsv", "loadings_tsv") |>
  cli_parse()


run_pca <- function(so, X, args) {
  # so: Seurat object with `counts` + `data` layers populated from X.
  # X:  the same gene-by-cell sparse dgCMatrix (for gene/cell ids + PCA features).
  set.seed(args$random_seed)

  approx <- switch(args$solver,
    approximate = TRUE,
    exact       = FALSE,
    stop("unknown solver: ", args$solver)
  )

  so <- with_logger_phase("densify", {
    ScaleData(so, features = rownames(X), do.scale = FALSE, verbose = FALSE)
  }, attrs = list(do_scale = FALSE,
                  dense_bytes_est = as.numeric(nrow(X)) * as.numeric(ncol(X)) * 8))

  so <- with_logger_phase("pca", {
    RunPCA(so,
           features = rownames(X),
           npcs = args$n_components,
           approx = approx,
           seed.use = args$random_seed,
           verbose = FALSE)
  }, attrs = list(solver = args$solver, approx = approx,
                  n_components = args$n_components))

  dimred    <- so[["pca"]]
  embedding <- Embeddings(dimred)           # (n_cells, n_components)
  loadings  <- Loadings(dimred)             # (n_genes, n_components)
  rownames(embedding) <- colnames(X)
  colnames(embedding) <- paste0("PC", seq_len(ncol(embedding)))
  rownames(loadings)  <- rownames(X)
  colnames(loadings)  <- paste0("PC", seq_len(ncol(loadings)))

  list(embedding = embedding, loadings = loadings)
}

main <- function() {
  print_cmdline()
  print_args(args)

  out_pcas     <- args$outputs[["embedding_tsv"]]
  out_loadings <- args$outputs[["loadings_tsv"]]
  logger_init(dir = dirname(out_pcas))   # obkit-events.jsonl next to the outputs

  # attrs are evaluated after the block, so they can use what it created
  with_logger_phase("load", {
    # TENxMatrix is lazy/disk-backed; as(., dgCMatrix) materializes it
    # in memory. CreateSeuratObject + SetAssayData wrap the sparse matrix
    # in Seurat's container — sparse-pointer-cheap but allocates metadata
    # (cell IDs as factor levels, etc.). All three steps are "ingest into
    # framework-native form" so they belong in `load`.
    m_lazy <- TENxMatrix(args$normalized_selected_h5, group = "matrix")
    m_mem  <- as(m_lazy, "dgCMatrix")
    so     <- CreateSeuratObject(counts = m_mem)
    so     <- SetAssayData(so, layer = "data", new.data = m_mem)
  }, attrs = list(n_genes = nrow(m_mem), n_cells = ncol(m_mem),
                  nnz = as.integer(length(m_mem@x))))
  print_message(sprintf("  matrix (genes x cells): %d x %d\n", nrow(m_mem), ncol(m_mem)))

  res <- run_pca(so, m_mem, args)
  print_message(sprintf("  embedding: %d x %d, loadings: %d x %d\n",
                        nrow(res$embedding), ncol(res$embedding),
                        nrow(res$loadings),  ncol(res$loadings)))

  with_logger_phase("write", {
    fwrite(data.frame(cell_id = rownames(res$embedding), res$embedding), out_pcas,
           sep = "\t", quote = FALSE, row.names = FALSE)
    fwrite(data.frame(gene_id = rownames(res$loadings), res$loadings), out_loadings,
           sep = "\t", quote = FALSE, row.names = FALSE)
    print_message(sprintf("  wrote: %s\n  wrote: %s", out_pcas, out_loadings))
  }, attrs = list(pcas = out_pcas, loadings = out_loadings))
}

if (sys.nframe() == 0L) {
  main()
}
