suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
})
source("../../src/flavor.R")

test_that("leiden_igraph gives what FindClusters gives with leiden_method = 'igraph'", {
  set.seed(1)
  centre <- rep(1:6, each = 40)
  emb <- matrix(rnorm(240 * 5, sd = 0.8), ncol = 5) + 2 * cbind(centre, centre %% 2, centre %% 3, 0, 0)
  rownames(emb) <- paste0("c", seq_len(nrow(emb)))
  snn <- FindNeighbors(emb, k.param = 10, nn.method = "rann", verbose = FALSE)$snn
  for (seed in 1:3) {
    want <- FindClusters(snn, algorithm = 4, leiden_method = "igraph", resolution = 1, n.iter = 2,
                         random.seed = seed, verbose = FALSE)[[1]]
    got <- leiden_igraph(snn, resolution = 1, random_seed = seed, n_iter = 2)
    expect_gt(length(unique(got)), 1)
    expect_identical(as.character(got), as.character(want))
    expect_identical(names(got), colnames(snn))
  }
})

test_that("leiden_igraph uses the edge weights", {
  # every cell is linked to every other: only the weights show the two groups
  ids <- paste0("c", 1:10); same <- outer(1:10 <= 5, 1:10 <= 5, "==")
  w <- matrix(ifelse(same, 1, 0.05), 10, dimnames = list(ids, ids)); diag(w) <- 1
  cl <- leiden_igraph(SeuratObject::as.Graph(as(w, "CsparseMatrix")), resolution = 1, random_seed = 1, n_iter = 2)
  expect_identical(names(cl), ids)
  expect_equal(unname(outer(cl, cl, "==")), same)
})

test_that("cluster.R --flavor leiden_igraph writes one label per cell, in the graph's order", {
  out <- file.path(tempfile("cluster"), "x_clusters.tsv")
  dir.create(dirname(out))
  graph <- normalizePath("fixtures/data_neighbors.h5")
  old <- setwd("../..")
  on.exit(setwd(old))
  log <- system2(file.path(R.home("bin"), "Rscript"),
                 c("cluster.R", "--neighbors_h5", graph, "--flavor", "leiden_igraph", "--resolution", "0.5",
                   "--random_seed", "1", "--n_iter", "2", "--output_dir", dirname(out), "--name", "x",
                   "--output", paste0("clusters_tsv=", out)), stdout = TRUE, stderr = TRUE)
  expect_true(file.exists(out), info = paste(tail(log, 5), collapse = "\n"))
  labels <- data.table::fread(out)
  expect_identical(labels$cell_id, as.character(rhdf5::h5read(graph, "cell_ids")))
  expect_gt(length(unique(labels$cluster)), 1)
})
