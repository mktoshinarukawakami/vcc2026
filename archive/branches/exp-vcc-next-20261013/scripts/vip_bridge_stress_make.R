#!/usr/bin/env Rscript
# Synthetic objects for the bridge exporter's multi-chunk memory stress test (never touches the VIP RDS).
#
#   T1  small matrix (2000 genes x 1500 cells, Poisson 0.3) with an independent reference (LayerData +
#       Matrix::summary triplets + write.csv) -- run with a tiny chunk so every vector loops > 100 times.
#   H1  heap-scaled matrix built from a closed formula, so the exported files can be checked exactly without
#       any reference dump: 20000 genes x <nc> cells, 5000 entries per cell,
#         cell j (0-based): i = 4*(0:4999) + (j %% 4);  x (global entry k, 0-based) = (k %% 7) + 1;  p = 5000*j.
#       Its R heap (~12 B x nnz) makes R's GC trigger far away, as in the real run, so uncollected chunk copies
#       would show up as RSS growth; the stress cap is set to the loaded heap + the real run's ~2.5 GiB headroom.
# saveRDS(compress = FALSE) for speed. Usage: Rscript scripts/vip_bridge_stress_make.R <root> <H1 n_cells>

args <- commandArgs(trailingOnly = TRUE)
root <- args[1]; nc_h <- as.integer(args[2])
.libPaths(c("/home/user/vcc_exp/.r-lib", .libPaths()))
suppressPackageStartupMessages({ library(Matrix); library(SeuratObject) })
set.seed(20261014)

ref_dump <- function(obj, case, export) {
  d <- file.path(root, case); rd <- file.path(d, "reference")
  dir.create(rd, recursive = TRUE, showWarnings = FALSE)
  for (e in export) {
    mm <- LayerData(obj, assay = e[1], layer = e[2])
    ed <- file.path(rd, paste0(e[1], "__", e[2])); dir.create(ed, showWarnings = FALSE)
    s <- summary(mm)
    write.csv(data.frame(i = s$i, j = s$j, x = s$x), file.path(ed, "triplets.csv"), row.names = FALSE)
    writeLines(as.character(dim(mm)), file.path(ed, "dim.txt"))
    writeLines(rownames(mm), file.path(ed, "features.txt"))
    writeLines(colnames(mm), file.path(ed, "cells.txt"))
  }
  write.csv(obj@meta.data, file.path(rd, "meta.csv"), row.names = TRUE)
}

# ---- T1 ----
ng <- 2000; nc <- 1500
m <- Matrix(matrix(as.numeric(rpois(ng * nc, 0.3)), ng, nc,
                   dimnames = list(sprintf("TG%04d", 1:ng), sprintf("TC%05d-1", 1:nc))), sparse = TRUE)
m <- as(as(as(m, "dMatrix"), "generalMatrix"), "CsparseMatrix")
tg <- sample(c(sprintf("TGT%d", 1:20), "NO-TARGET"), nc, replace = TRUE)
md <- data.frame(gene = tg, guide = paste0(tg, "_g1"), sample = "A", row.names = colnames(m), stringsAsFactors = FALSE)
t1 <- CreateSeuratObject(counts = m, assay = "RNA", meta.data = md, project = "stressT1")
dir.create(file.path(root, "T1"), recursive = TRUE, showWarnings = FALSE)
saveRDS(t1, file.path(root, "T1", "object.rds"), compress = FALSE)
ref_dump(t1, "T1", list(c("RNA", "counts")))
writeLines('{"case": "T1", "expect_fail": false, "export": ["RNA__counts"], "skip_rna": []}',
           file.path(root, "T1", "reference", "expected.json"))
cat("T1 nnz", length(m@x), "\n")
rm(t1, m); invisible(gc())

# ---- H1 (formula) ----
ng <- 20000L; per <- 5000L
n <- as.numeric(per) * nc_h
stopifnot(n < 2^31 - 1)
i <- rep.int(seq.int(0L, by = 4L, length.out = per), nc_h)
i <- i + rep(as.integer((0:(nc_h - 1L)) %% 4L), each = per)
x <- as.numeric(rep_len(1:7, n))
p <- as.integer(seq(0, by = per, length.out = nc_h + 1))
genes <- sprintf("HG%05d", 1:ng); cells <- sprintf("HC%06d-1", 1:nc_h)
h <- new("dgCMatrix", i = i, p = p, x = x, Dim = c(ng, nc_h), Dimnames = list(genes, cells))
rm(i, x, p); invisible(gc())
tg <- rep_len(c(sprintf("HT%d", 1:50), "NO-TARGET"), nc_h)
md <- data.frame(gene = tg, guide = paste0(tg, "_g1"), sample = "A", row.names = cells, stringsAsFactors = FALSE)
h1 <- CreateSeuratObject(counts = h, assay = "RNA", meta.data = md, project = "stressH1")
rm(h); invisible(gc())
dir.create(file.path(root, "H1"), recursive = TRUE, showWarnings = FALSE)
saveRDS(h1, file.path(root, "H1", "object.rds"), compress = FALSE)
writeLines(sprintf('{"case": "H1", "n_genes": %d, "n_cells": %d, "per_cell": %d, "nnz": %.0f, "formula": "i=4*r+(j%%4); x=(k%%7)+1; p=5000*j"}',
                   ng, nc_h, per, n), file.path(root, "H1", "formula.json"))
cat("H1 nnz", n, "object.size GiB", round(as.numeric(object.size(h1)) / 2^30, 3), "\n")
