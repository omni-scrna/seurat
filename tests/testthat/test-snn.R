suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
})

.toy <- function(n = 60, d = 5) {
  set.seed(1)
  m <- rbind(matrix(rnorm(n / 3 * d, 0, 0.3), ncol = d), matrix(rnorm(n / 3 * d, 4, 0.3), ncol = d),
             matrix(rnorm(n / 3 * d, 8, 0.3), ncol = d))
  rownames(m) <- paste0("c", seq_len(nrow(m)))
  m
}

test_that("Seurat's SNN is the Jaccard index of neighbour sets, itself included, pruned at 1/15", {
  # what knn.R writes as /connectivities
  emb <- .toy()
  g <- FindNeighbors(emb, k.param = 10, nn.method = "rann", prune.SNN = 1 / 15, verbose = FALSE)
  nn <- as(g$nn, "dgCMatrix")
  sets <- lapply(seq_len(nrow(nn)), function(i) which(nn[i, ] != 0))
  want <- outer(seq_along(sets), seq_along(sets), Vectorize(function(i, j)
    length(intersect(sets[[i]], sets[[j]])) / length(union(sets[[i]], sets[[j]]))))
  want[want < 1 / 15] <- 0
  expect_equal(unname(as.matrix(g$snn)), want, tolerance = 1e-6)
  expect_true(all(diag(as.matrix(g$snn)) == 1))
})
