# flavor_algorithm_id() is defined in src/flavor.R. test_dir() runs with the
# module root as the working directory.
suppressPackageStartupMessages({library(Matrix); library(Seurat)})   # leiden_igraph()
source("../../src/flavor.R")

test_that("each flavor maps to its Seurat algorithm id", {
  expect_identical(flavor_algorithm_id("louvain_original"), 1L)
  expect_identical(flavor_algorithm_id("louvain_multilevel_refinement"), 2L)
  expect_identical(flavor_algorithm_id("slm"), 3L)
  expect_identical(flavor_algorithm_id("leiden"), 4L)
})

test_that("the returned id is an unnamed integer scalar", {
  id <- flavor_algorithm_id("slm")
  expect_type(id, "integer")
  expect_length(id, 1L)
  expect_null(names(id))
})

test_that("every mapped id is one Seurat::FindClusters accepts (1-4)", {
  expect_setequal(unname(FLAVOR_ALGORITHMS), 1:4)
})

test_that("--flavor is required: missing/NA value errors", {
  expect_error(flavor_algorithm_id(NA_character_), "--flavor must be one of")
  expect_error(flavor_algorithm_id(character(0)), "--flavor must be one of")
})

test_that("unknown flavor errors and lists the valid choices", {
  expect_error(flavor_algorithm_id("louvain"), "louvain_original")   # native alias is not a flavor
  expect_error(flavor_algorithm_id("bogus"), "--flavor must be one of")
})

test_that("leiden_igraph uses the edge weights", {
  # every cell is linked to every other: only the weights show the two groups
  ids <- paste0("c", 1:10); same <- outer(1:10 <= 5, 1:10 <= 5, "==")
  w <- matrix(ifelse(same, 1, 0.05), 10, dimnames = list(ids, ids)); diag(w) <- 1
  cl <- leiden_igraph(SeuratObject::as.Graph(as(w, "CsparseMatrix")), resolution = 1, random_seed = 1, n_iter = 2)
  expect_identical(names(cl), ids)
  expect_equal(unname(outer(cl, cl, "==")), same)
})
