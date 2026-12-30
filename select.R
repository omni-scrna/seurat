#!/usr/bin/env Rscript
# Seurat-based HVG selection module for omnibenchmark.
#
# Supported flavor values:
#   seurat_vst       — per-dataset VST (FindVariableFeatures)
#   seurat_vst_batch — per-batch VST aggregated with SelectIntegrationFeatures
#   mixhvg           — mixture of HVG methods (scran, scran_pos, seuratv1) via
#                      mixhvg::FindVariableFeaturesMix on raw counts
#                      (https://github.com/RuzhangZhao/mixhvg)

suppressPackageStartupMessages({
  library(Seurat)
  library(anndataR)
  library(data.table)
  library(HDF5Array)
  library(yaml)
  library(obkit)
})

args <- cli_schema("src/common/schema/FEAT.json") |>
  cli_params(
    flavor          = cli_param("character",
                                choices = c("seurat_vst", "seurat_vst_batch", "mixhvg")),
    number_selected = "integer"   # number of features to keep
  ) |>
  cli_outputs("normalized_selected_h5") |>
  cli_parse()

# logging
print_cmdline()
print_args(args)


# from properties input, get batch variable (only seurat_vst_batch needs it;
# checked in that branch, so datasets without a batch still run the others)
props <- yaml::read_yaml(args$properties_info)
args$batch_variable <- props$batch_var


run_select <- function(args, norm_features) {
  so <- read_h5ad(args$rawdata_h5ad, as = "Seurat")
  cellids <- readLines(gzfile(args$filtered_cellids))
  featureids <- readLines(gzfile(args$filtered_featureids))
  so <- subset(so, cells = cellids, features = intersect(featureids, norm_features))
  print_message(sprintf("  dim(so) after filtering: %d x %d", nrow(so), ncol(so)))

  if (args$flavor == "seurat_vst") {
    so <- FindVariableFeatures(so, selection.method = "vst",
      nfeatures = args$number_selected)
    sel_feats <- VariableFeatures(so)

  } else if (args$flavor == "seurat_vst_batch") {
    batch_col <- args$batch_variable
    if (is.null(batch_col) || batch_col == "") {
      stop("batch_var is required in properties_info for flavor 'seurat_vst_batch'")
    }
    batches <- unique(so[[batch_col, drop = TRUE]])
    print_message(sprintf("  batches: %s", paste(batches, collapse = ", ")))
    seurat_list <- lapply(batches, function(b) {
      cells_b <- colnames(so)[so[[batch_col, drop = TRUE]] == b]
      sub_so <- subset(so, cells = cells_b)
      FindVariableFeatures(sub_so, selection.method = "vst",
                           nfeatures = args$number_selected)
    })
    sel_feats <- SelectIntegrationFeatures(
      seurat_list,
      nfeatures = args$number_selected
    )
  } else if (args$flavor == "mixhvg") {
    suppressPackageStartupMessages(library(mixhvg))
    counts <- LayerData(so, layer = "counts")
    sel_feats <- FindVariableFeaturesMix(counts,
      method.names = c("scran", "scran_pos", "seuratv1"),
      nfeatures = args$number_selected)
  } else {
    stop("Unsupported flavor: ", args$flavor)
  }
  sel_feats
}

main <- function() {
  m <- TENxMatrix(args$normalized_h5, group = "matrix")
  m <- as(m, "dgCMatrix")

  sel_feats <- run_select(args, norm_features = rownames(m))

  missing_feats <- setdiff(sel_feats, rownames(m))
  if (length(missing_feats) > 0) {
    stop(sprintf("sel_feats contains %d gene(s) not present in normalized_h5: %s",
                 length(missing_feats), paste(head(missing_feats, 5), collapse = ", ")))
  }

  out <- args$outputs[["normalized_selected_h5"]]
  print_message(sprintf("output_file: %s", out))
  m <- m[sel_feats,]
  stopifnot(all(rowVars(m)>1e-10))  # assertion that all features written have non-zero variance
  writeTENxMatrix(m, out, group = "matrix", level = 0)
  print_message(sprintf("  wrote: %s", out))
  print(file.info(out)[, c("size", "ctime")])
}

if (sys.nframe() == 0L) {
  main()
}
