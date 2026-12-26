suppressPackageStartupMessages({
  library(rhdf5)
  library(Matrix)
  library(data.table)
  library(obkit)
})

# src/io.R sources its siblings from the module root, as the entrypoints do
old <- setwd("../.."); source("src/io.R"); setwd(old)

# a driver may hand over the object itself: reading the file must give the same thing
test_that("embeddings: what is read is what was written", {
  E <- matrix(c(0.1, -2, 3.5, 1e-7, 5, 6), nrow = 3, dimnames = list(c("c1", "c2", "c3"), c("PC1", "PC2")))
  path <- tempfile(fileext = ".tsv")
  write_embeddings(E, path)
  expect_equal(read_embeddings(path), E, tolerance = 1e-14)
  expect_identical(readLines(path, 1), "cell_id\tPC1\tPC2")
})

test_that("graph: the connectivities read are the ones written", {
  ids <- c("c1", "c2", "c3")
  snn <- sparseMatrix(i = c(1, 2, 3, 1, 2), j = c(1, 2, 3, 2, 1), x = c(1, 1, 1, 0.3, 0.3),
                      dims = c(3, 3), dimnames = list(ids, ids))
  d <- sparseMatrix(i = 1:3, j = c(2, 3, 1), x = c(0.5, 1, 2), dims = c(3, 3), dimnames = list(ids, ids))
  path <- tempfile(fileext = ".h5")
  write_graph(list(distances = d, connectivities = snn), path)
  expect_equal(read_graph(path)$connectivities, snn)
})
