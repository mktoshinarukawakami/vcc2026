#!/usr/bin/env Rscript
# Worktree-local R library for the VIP filtered-object audit: installs ONLY Matrix and SeuratObject (plus their
# CRAN dependencies) from source into /home/user/vcc_exp/.r-lib, then records the environment.
# Full Seurat is NOT installed (only if readRDS / accessors fail with SeuratObject, after recording the failure).
#
# Usage: Rscript scripts/vip_r_setup.R install   # install into .r-lib (no-op for packages already present)
#        Rscript scripts/vip_r_setup.R record    # write r_session_info.txt + r_packages.tsv

lib <- "/home/user/vcc_exp/.r-lib"
out <- "/home/user/vcc_exp/experiments/vip_k562_family_bulk"
repo <- "https://cloud.r-project.org"
mode <- commandArgs(trailingOnly = TRUE)[1]
dir.create(lib, showWarnings = FALSE, recursive = TRUE)
.libPaths(c(lib, .libPaths()))

if (identical(mode, "install")) {
  need <- c("Matrix", "SeuratObject")
  have <- rownames(installed.packages(lib.loc = lib))
  todo <- setdiff(need, have)
  if (length(todo)) install.packages(todo, lib = lib, repos = repo, Ncpus = 4)
  stopifnot(packageVersion("Matrix", lib.loc = lib) >= "1.6.4")
  suppressPackageStartupMessages({ library(Matrix); library(SeuratObject) })
  cat("Matrix", as.character(packageVersion("Matrix")), "SeuratObject", as.character(packageVersion("SeuratObject")), "\n")
} else if (identical(mode, "record")) {
  suppressPackageStartupMessages({ library(Matrix); library(SeuratObject) })
  sink(file.path(out, "r_session_info.txt"))
  cat("R.version.string:", R.version.string, "\n")
  cat("packageVersion Matrix:", as.character(packageVersion("Matrix")), "\n")
  cat("packageVersion SeuratObject:", as.character(packageVersion("SeuratObject")), "\n")
  cat(".libPaths():\n"); print(.libPaths())
  cat("repos:", repo, "\n\n")
  print(sessionInfo())
  sink()
  ip <- installed.packages(lib.loc = lib, fields = c("Repository", "Packaged"))
  tsv <- data.frame(package = ip[, "Package"], version = ip[, "Version"], libpath = ip[, "LibPath"],
                    repository = ip[, "Repository"], built = ip[, "Built"], row.names = NULL)
  write.table(tsv[order(tsv$package), ], file.path(out, "r_packages.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  cat("wrote r_session_info.txt and r_packages.tsv (", nrow(tsv), "packages in", lib, ")\n")
} else stop("usage: vip_r_setup.R install|record")
