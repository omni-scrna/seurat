# Map a clustering --flavor name to the integer algorithm id that
# Seurat::FindClusters() accepts natively (1 = original Louvain, 2 = Louvain with
# multilevel refinement, 3 = SLM, 4 = Leiden). Seurat only takes these integers
# (plus "louvain"/"leiden" aliases), so the readable names are ours; the ids are
# Seurat's fixed public enum. --flavor is required: a missing/unknown value errors.
FLAVOR_ALGORITHMS <- c(
  louvain_original              = 1L,
  louvain_multilevel_refinement = 2L,
  slm                           = 3L,
  leiden                        = 4L,
  leiden_igraph                 = 4L    # run by leiden_igraph() below, not by FindClusters()
)

flavor_algorithm_id <- function(flavor) {
  id <- unname(FLAVOR_ALGORITHMS[flavor])
  if (length(id) != 1L || is.na(id)) {
    stop("--flavor must be one of: ", paste(names(FLAVOR_ALGORITHMS), collapse = ", "))
  }
  id
}

# What FindClusters(algorithm = 4, leiden_method = "igraph") computes: igraph's Leiden, modularity on the
# weighted graph, then Seurat's merging of single-cell clusters. It is not called that way because it converts
# the graph with mode = "lower", whose check for missing values (igraph 2.3.4) indexes a dense cells x cells
# matrix: minutes at 50,000 cells. The SNN graph is symmetric, so mode = "max" gives the same graph at once.
# (FindClusters' default, leidenbase, does not pass the edge weights on.)
leiden_igraph <- function(snn, resolution, random_seed, n_iter) {
  g <- igraph::graph_from_adjacency_matrix(as(snn, "dgCMatrix"), mode = "max", weighted = TRUE, diag = FALSE)
  ids <- Seurat::RunLeiden(g, leiden_method = "igraph", resolution.parameter = resolution,
                           random.seed = random_seed, n.iter = n_iter)
  names(ids) <- colnames(snn)
  getFromNamespace("GroupSingletons", "Seurat")(ids = ids, SNN = snn, verbose = FALSE)
}
