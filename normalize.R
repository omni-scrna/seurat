#!/usr/bin/env Rscript
# Seurat-based normalization module for omnibenchmark.
#
# Supported flavor values:
#   sctransformv2      

suppressPackageStartupMessages({
    library(Seurat)
    library(anndataR)
    library(HDF5Array)
    library(future)
    library(obkit)
})

ob <- cli_schema("src/common/schema/NORM.json") |>
  cli_params(
    flavor      = cli_param("character", choices = c("sctransformv2")),
    random_seed = "integer"
  ) |>
  cli_outputs("normalized_h5")
args <- cli_parse(ob)

# logging
print_cmdline()
print_args(args)

if (!requireNamespace("glmGamPoi", quietly = TRUE)) {
  stop("glmGamPoi is required for SCTransform(method = 'glmGamPoi')")
}

run_normalize <- function(args) {
  options(future.globals.maxSize = 4 * 1024^3)
  plan(sequential)

  so <- read_h5ad(args$rawdata_h5ad, as = "Seurat")
  DefaultAssay(so) <- "RNA"
  cellids <- readLines(gzfile(args$filtered_cellids))
  featureids <- readLines(gzfile(args$filtered_featureids))
  so <- subset(so, cells = cellids, features = featureids)
  cat(sprintf("  dim(so) after filtering: %d x %d\n", nrow(so), ncol(so)))

  if (args$flavor == "sctransformv2") {
    set.seed(args$random_seed)
    so <- SCTransform(so, vst.flavor = "v2", method = "glmGamPoi", 
                      assay = "RNA", new.assay.name = "SCT",
                      verbose = FALSE, return.only.var.genes = FALSE,
                      min_cells = 5)
    m <- GetAssayData(so, assay = "SCT", layer = "data")
    # layer = "data" for log1p(corrected UMI)
    # layer = "scale.data" for Pearson residuals
    rna_features <- rownames(so[["RNA"]])
    sct_features <- rownames(m)

    stopifnot(length(rna_features) == nrow(m))
    stopifnot(identical(gsub("_", "-", rna_features, fixed = TRUE), sct_features))
    rownames(m) <- rna_features
  } else {
    stop("Unsupported flavor: ", args$flavor)
  }

  return(m)
}

main <- function() {
  m <- run_normalize(args)
  cat("dimension (before variance filtering):", dim(m), "\n")
  rv <- rowVars(m)<1e-10
  m <- m[!rv,]
  cat("dimension (after variance filtering):", dim(m), "\n")
  out <- args$outputs[["normalized_h5"]]
  cat("output_file:", out, "\n")
  stopifnot(all(rowVars(m)>1e-10))  # assertion that all features written have non-zero variance
  writeTENxMatrix(m, out, group = "matrix")
  cat(sprintf("  wrote: %s\n", out))
  print(file.info(out)[, c("size", "ctime")])
}

if (sys.nframe() == 0L) {
  main()
}
