#!/usr/bin/env Rscript
# D1: load-only test of the official VIP K562 genome_wide_filtered.rds.
#
# Loads Matrix + SeuratObject, readRDS, and records only: class, object version, assay names, layer names,
# cell / gene counts, metadata column names, counts layer class + dim + sparse-ness, and peak RSS (VmHWM).
# NO value scan of counts (no integer / non-negative check), no target or control tallies, no str()/summary(),
# no as.matrix / NormalizeData / ScaleData / UpdateSeuratObject / conversion / pseudobulk.
#
# Output is written to <out_json>.tmp with a completion sentinel as the last field; the launcher
# (scripts/vip_capped_stage.sh) renames it only after exit code, OOM and swap checks pass.
# Run only under the hard memory cap. Usage: Rscript scripts/vip_rds_load_only.R <rds> <out_json>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: vip_rds_load_only.R <rds> <out_json>")
rds <- args[1]; out_json <- args[2]
.libPaths(c(Sys.getenv("VIP_R_LIB", "/home/user/vcc_exp/.r-lib"), .libPaths()))

vm <- function() {  # VmHWM = peak RSS so far, VmRSS = current, in GiB
  s <- readLines("/proc/self/status")
  v <- grep("^(VmHWM|VmRSS):", s, value = TRUE)
  setNames(as.list(round(as.numeric(sub("^\\w+:\\s*(\\d+).*", "\\1", v)) / 1024^2, 4)), sub(":.*", "", v))
}
json_str <- function(s) paste0('"', gsub("\n", "\\\\n", gsub('(["\\\\])', "\\\\\\1", s)), '"')
json_scalar <- function(v) {
  if (is.na(v)) return("null")
  if (is.character(v)) return(json_str(v))
  if (is.logical(v)) return(if (v) "true" else "false")
  if (is.numeric(v)) return(if (is.finite(v)) format(v, digits = 15, scientific = FALSE, trim = TRUE) else "null")
  json_str(as.character(v))
}
to_json <- function(x, ind = 0) {
  pad <- strrep(" ", ind)
  if (is.null(x)) return("null")
  if (is.factor(x)) x <- as.character(x)
  if (!is.list(x) && !is.null(names(x))) x <- as.list(x)
  if (is.list(x)) {
    if (length(x) && !is.null(names(x)) && all(names(x) != "")) {
      it <- vapply(names(x), function(k) paste0(pad, " ", json_str(k), ": ", to_json(x[[k]], ind + 1)), "")
      return(paste0("{\n", paste(it, collapse = ",\n"), "\n", pad, "}"))
    }
    return(paste0("[", paste(vapply(x, to_json, "", ind = ind + 1), collapse = ", "), "]"))
  }
  if (length(x) == 1) return(json_scalar(x))
  paste0("[", paste(vapply(x, json_scalar, ""), collapse = ", "), "]")
}

res <- list(stage = "D1_load_only", script = "scripts/vip_rds_load_only.R", input = normalizePath(rds),
            r_version = R.version.string)
t0 <- Sys.time()
suppressPackageStartupMessages({ library(Matrix); library(SeuratObject) })
res$packages <- list(Matrix = as.character(packageVersion("Matrix")),
                     SeuratObject = as.character(packageVersion("SeuratObject")))
res$mem_gib <- list(after_library = vm())
cat("readRDS ...\n")
obj <- readRDS(rds)
res$readRDS_seconds <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
res$mem_gib$after_readRDS <- vm()
cat("readRDS done in", res$readRDS_seconds, "s; VmHWM", res$mem_gib$after_readRDS$VmHWM, "GiB\n")

res$class <- class(obj)
res$object_version <- tryCatch(as.character(slot(obj, "version")), error = function(e) NA_character_)
res$assays <- Assays(obj)
res$default_assay <- DefaultAssay(obj)
res$layers <- lapply(setNames(Assays(obj), Assays(obj)), function(a)
  list(assay_class = class(obj[[a]])[1], layers = tryCatch(Layers(obj[[a]]), error = function(e) NA_character_)))
res$n_cells <- ncol(obj)
res$n_genes_default_assay <- nrow(obj)
res$meta_column_names <- colnames(slot(obj, "meta.data"))
cnt <- tryCatch(LayerData(obj, assay = "RNA", layer = "counts"), error = function(e) NULL)
res$counts_layer_found <- !is.null(cnt)
if (!is.null(cnt)) {
  res$counts_class <- class(cnt)[1]
  res$counts_dim <- dim(cnt)
  res$counts_is_sparse <- is(cnt, "sparseMatrix")
}
rm(cnt)
res$mem_gib$end <- vm()
res$elapsed_seconds <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
res$completion_sentinel <- "VIP_D1_LOAD_ONLY_COMPLETE"
writeLines(to_json(res), paste0(out_json, ".tmp"))
cat("VIP_D1_LOAD_ONLY_COMPLETE; VmHWM", res$mem_gib$end$VmHWM, "GiB\n")
