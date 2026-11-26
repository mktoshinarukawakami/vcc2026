#!/usr/bin/env Rscript
# Phase 3.5 #4 (jiang): convert one Seurat .rds pathway object to a
# Python-readable triplet (matrix.mtx + genes.tsv + barcodes.tsv +
# meta.data.csv), so the rest of the pipeline never needs R again.
#
# Deliberately uses ONLY SeuratObject (not full Seurat) — readRDS() +
# @assays/@meta.data slot access work fine without the visualization/
# dim-reduction machinery, and SeuratObject has far fewer/lighter
# dependencies (Matrix, sp — no ggplot2/igraph/RcppAnnoy/...).
#
# Usage: Rscript scripts/jiang_rds_to_mtx.R <input.rds> <output_dir>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: jiang_rds_to_mtx.R <input.rds> <output_dir>")
in_path <- args[1]
out_dir <- args[2]

.libPaths("/tmp/r_libs")
suppressPackageStartupMessages(library(SeuratObject))
suppressPackageStartupMessages(library(Matrix))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("reading", in_path, "...\n")
obj <- readRDS(in_path)

counts <- obj@assays$RNA@counts  # dgCMatrix, genes (rows) x cells (cols)
cat("counts:", paste(dim(counts), collapse = " x "), class(counts)[1], "\n")

cat("writing matrix.mtx...\n")
Matrix::writeMM(counts, file.path(out_dir, "matrix.mtx"))

writeLines(rownames(counts), file.path(out_dir, "genes.tsv"))
writeLines(colnames(counts), file.path(out_dir, "barcodes.tsv"))

cat("writing meta.data.csv...\n")
md <- obj@meta.data
md$cell_barcode <- rownames(md)
write.csv(md, file.path(out_dir, "meta_data.csv"), row.names = FALSE)

cat("done:", nrow(md), "cells x", nrow(counts), "genes\n")
