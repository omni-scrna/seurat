suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(rhdf5)
})

test_that("Leiden: igraph uses the edge weights", {
  # every cell is linked to every other: only the weights show the two groups
  ids <- paste0("c", 1:10); same <- outer(1:10 <= 5, 1:10 <= 5, "==")
  w <- matrix(ifelse(same, 1, 0.05), 10, dimnames = list(ids, ids)); diag(w) <- 1
  cl <- FindClusters(as.Graph(as(w, "CsparseMatrix")), algorithm = 4, leiden_method = "igraph", n.iter = 2,
                     resolution = 1, random.seed = 1, verbose = FALSE)[[1]]
  expect_equal(outer(as.character(cl), as.character(cl), "=="), same)
})

test_that("igraph converts a sparse graph without cells x cells memory (igraph/rigraph#2626)", {
  # 200,000 cells: a dense index would need 160 GB or more, so a broken igraph fails here at once
  n <- 2e5
  m <- sparseMatrix(i = 2:n, j = 1:(n - 1), x = 1, dims = c(n, n))
  g <- igraph::graph_from_adjacency_matrix(m, mode = "lower", weighted = TRUE, diag = FALSE)
  expect_equal(igraph::ecount(g), n - 1)
})

test_that("cluster.R passes --leiden_method and --n_iter on, and writes one label per cell in the graph's order", {
  graph <- normalizePath("fixtures/data_neighbors.h5")
  old <- setwd("../..")
  on.exit(setwd(old))
  run <- function(...) {
    dir <- tempfile("cluster"); dir.create(dir); out <- file.path(dir, "x_clusters.tsv")
    log <- system2(file.path(R.home("bin"), "Rscript"),
                   c("cluster.R", "--neighbors_h5", graph, "--flavor", "leiden", "--resolution", "0.5",
                     "--random_seed", "1", ..., "--output_dir", dir, "--name", "x",
                     "--output", paste0("clusters_tsv=", out)), stdout = TRUE, stderr = TRUE)
    expect_true(file.exists(out), info = paste(tail(log, 5), collapse = "\n"))
    data.table::fread(out)
  }
  source("src/io.R")
  snn <- as.Graph(read_graph(graph)$connectivities)
  got <- run("--leiden_method", "igraph", "--n_iter", "2")
  want <- FindClusters(snn, algorithm = 4, leiden_method = "igraph", n.iter = 2, resolution = 0.5,
                       random.seed = 1, verbose = FALSE)[[1]]
  expect_identical(got$cell_id, colnames(snn))
  expect_identical(as.character(got$cluster), as.character(want))
})
