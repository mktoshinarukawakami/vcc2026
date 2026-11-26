#!/usr/bin/env Rscript
# Synthetic SeuratObject v5 cases for testing scripts/vip_rds_bridge_export.R before the real RDS is touched.
# Reference values are written through an INDEPENDENT route (SeuratObject accessors LayerData + Matrix::summary
# triplets + write.csv), never through the exporter's slot/LogMap path, so the Python comparison is meaningful.
#
#   S1  RNA Assay5 single `counts` layer (dgCMatrix, one empty cell, one large count 70000), GDO Assay5 counts,
#       meta.data with gene / guide / sample incl. NO-TARGET, auto nCount_RNA / nFeature_RNA     -> must PASS
#   S2  RNA Assay5 split into counts.A / counts.B plus data.A / data.B (data must NOT be exported),
#       layer-specific cell maps, GDO as a v3 Assay                                             -> must PASS
#   N1  S1 with the RNA counts layer swapped to a dgTMatrix                                      -> must FAIL (stop, no final dir)
# (The stage script also runs S1 under a 100M cap as N2, which must be killed and leave no final dir.)
#
# Usage: Rscript scripts/vip_bridge_synthetic_make.R <root_dir>
# Output: <root>/<case>/object.rds and <root>/<case>/reference/{expected.json, meta.csv, <assay>__<layer>/...}

args <- commandArgs(trailingOnly = TRUE)
root <- args[1]
.libPaths(c("/home/user/vcc_exp/.r-lib", .libPaths()))
suppressPackageStartupMessages({ library(Matrix); library(SeuratObject) })
set.seed(20261014)

ng <- 50; nc <- 40
genes <- c("MT-CO1", "HLA-A", "RPL3", sprintf("GENE%02d", 4:ng))
cells <- sprintf("CELL%03d-1", 1:nc)
vals <- rpois(ng * nc, lambda = 0.6)
vals[c(5, 333, 1500)] <- c(70000, 123, 4096)
m <- Matrix(matrix(as.numeric(vals), ng, nc, dimnames = list(genes, cells)), sparse = TRUE)
m <- as(as(as(m, "dMatrix"), "generalMatrix"), "CsparseMatrix")
m[, 7] <- 0                                   # empty cell
m <- drop0(m)
stopifnot(class(m)[1] == "dgCMatrix", sum(m[, 7]) == 0)

tg <- c(rep(c("TGT1", "TGT2", "TGT3"), length.out = nc - 6), rep("NO-TARGET", 6))
tg <- tg[sample(nc)]
gd <- paste0(tg, "_g", sample(1:2, nc, replace = TRUE))
md <- data.frame(gene = tg, guide = gd, sample = rep(c("A", "B"), each = nc / 2), row.names = cells,
                 stringsAsFactors = FALSE)
gfeat <- sort(unique(gsub("_", "-", gd)))
gm <- Matrix(0, length(gfeat), nc, dimnames = list(gfeat, cells), sparse = TRUE)
for (j in seq_len(nc)) gm[match(gsub("_", "-", gd[j]), gfeat), j] <- sample(30:80, 1)
gm[1, 3] <- gm[1, 3] + 1                       # a background guide UMI
gm <- as(as(as(gm, "dMatrix"), "generalMatrix"), "CsparseMatrix")

write_ref <- function(obj, case, export, skip, expect_fail) {
  d <- file.path(root, case); rd <- file.path(d, "reference")
  dir.create(rd, recursive = TRUE, showWarnings = FALSE)
  saveRDS(obj, file.path(d, "object.rds"))
  for (e in export) {
    mm <- LayerData(obj, assay = e[1], layer = e[2])        # accessor route (reference only)
    ed <- file.path(rd, paste0(e[1], "__", e[2])); dir.create(ed, showWarnings = FALSE)
    s <- summary(mm)
    write.csv(data.frame(i = s$i, j = s$j, x = s$x), file.path(ed, "triplets.csv"), row.names = FALSE)
    writeLines(as.character(dim(mm)), file.path(ed, "dim.txt"))
    writeLines(rownames(mm), file.path(ed, "features.txt"))
    writeLines(colnames(mm), file.path(ed, "cells.txt"))
  }
  write.csv(obj@meta.data, file.path(rd, "meta.csv"), row.names = TRUE)
  js <- sprintf('{"case": "%s", "expect_fail": %s, "export": [%s], "skip_rna": [%s]}', case, tolower(expect_fail),
                paste(sprintf('"%s__%s"', vapply(export, `[`, "", 1), vapply(export, `[`, "", 2)), collapse = ", "),
                paste(sprintf('"%s"', skip), collapse = ", "))
  writeLines(js, file.path(rd, "expected.json"))
  cat(case, "written; RNA class", class(obj@assays$RNA)[1], "; GDO class", class(obj@assays$GDO)[1], "\n")
}

# S1
s1 <- CreateSeuratObject(counts = m, assay = "RNA", meta.data = md, project = "synthS1")
s1[["GDO"]] <- CreateAssay5Object(counts = gm)
stopifnot(class(s1@assays$RNA)[1] == "Assay5", s1$nCount_RNA[7] == 0)
write_ref(s1, "S1", list(c("RNA", "counts"), c("GDO", "counts")), character(0), FALSE)

# S2
s2 <- CreateSeuratObject(counts = m, assay = "RNA", meta.data = md, project = "synthS2")
LayerData(s2, assay = "RNA", layer = "data") <- log1p(m)
s2[["RNA"]] <- split(s2[["RNA"]], f = s2$sample)
s2[["GDO"]] <- CreateAssayObject(counts = gm)
cat("S2 RNA layers:", Layers(s2[["RNA"]]), "\n")
write_ref(s2, "S2", list(c("RNA", "counts.A"), c("RNA", "counts.B"), c("GDO", "counts")), c("data.A", "data.B"), FALSE)

# N1: unexpected matrix class in the RNA counts layer
n1 <- s1
lys <- slot(n1@assays[["RNA"]], "layers")
lys$counts <- as(lys$counts, "TsparseMatrix")
slot(n1@assays[["RNA"]], "layers", check = FALSE) <- lys
stopifnot(class(slot(n1@assays[["RNA"]], "layers")$counts)[1] == "dgTMatrix")
write_ref(n1, "N1", list(), character(0), TRUE)
