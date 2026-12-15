#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(Seurat)
  library(anndataR)
  library(data.table)
  library(yaml)
  library(rhdf5)
  library(HDF5Array)
  library(obkit)
})
cat("OK\n")
