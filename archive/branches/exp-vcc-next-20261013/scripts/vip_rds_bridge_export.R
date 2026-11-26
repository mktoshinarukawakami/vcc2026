#!/usr/bin/env Rscript
# VIP bridge export: readRDS once, then dump the raw sparse slots and metadata of the Seurat object to plain
# binary / text files that Python can memory-map. No analysis happens in R.
#
# Access is by S4 slot only (obj@assays, obj@meta.data, obj@active.ident, obj@project.name, obj@version;
# Assay5 @layers/@cells/@features/@meta.data; LogMap via slot(.Data) + rownames/colnames). NOT used:
# LayerData, GetAssayData, Layers, Cells, Features, FetchData, obj[["..."]], obj$..., NormalizeData, ScaleData,
# JoinLayers, UpdateSeuratObject, as.matrix, writeMM, sparse products, rowSums/colSums, pseudobulk, any value
# scan (min/max/is.finite/integer checks/nnzero) -- all value checks are done later in Python on the files.
#
# Matrices: dgCMatrix only. Per matrix (matrices/<assay>__<layer>/): dim.bin (int32 x2), p.bin (int32),
# i.bin (int32, zero-based), x.bin (float64), all little-endian; features.txt, cells.txt (names from the
# assay's feature/cell LogMap for that layer; only their counts are checked against Dim), matrix_manifest.json.
# RNA: counts / counts.* layers only (no data / scale.data). Other assays (guide capture): sparse counts
# layers only; dense layers are skipped and recorded. Any other matrix class -> report and stop (no conversion).
# x / i are written in chunks of 2e7 entries with an integer while-loop (no full-length copy, no big seq_len);
# each chunk copy is rm()-ed and gc() runs after every writeBin and after every vector (fix for the run 1 OOM).
#
# Everything goes to <out_tmp_dir>; the stage script renames it to the final directory only after its checks.
# Step markers go to stderr (flushed): READ_START, READ_COMPLETE, DIRECT_SLOT_DISCOVERY_COMPLETE,
# METADATA_EXPORT_COMPLETE, RNA_COUNTS_EXPORT_START, RNA_COUNTS_EXPORT_COMPLETE, GUIDE_EXPORT_COMPLETE,
# MANIFEST_COMPLETE, BRIDGE_COMPLETE.
# Usage: Rscript scripts/vip_rds_bridge_export.R <input.rds> <out_tmp_dir>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: vip_rds_bridge_export.R <input.rds> <out_tmp_dir>")
rds <- args[1]; out <- args[2]
.libPaths(c(Sys.getenv("VIP_R_LIB", "/home/user/vcc_exp/.r-lib"), .libPaths()))
CH <- as.integer(Sys.getenv("VIP_BRIDGE_CHUNK", "20000000"))  # override only for the synthetic multi-chunk test
if (.Platform$endian != "little") stop("this exporter assumes a little-endian host")

vm <- function() {
  s <- readLines("/proc/self/status")
  v <- grep("^(VmHWM|VmRSS):", s, value = TRUE)
  setNames(round(as.numeric(sub("^\\w+:\\s*(\\d+).*", "\\1", v)) / 1024^2, 3), sub(":.*", "", v))
}
mark <- function(tag) {
  m <- vm()
  cat(sprintf("STEP %s %s VmRSS_GiB=%.3f VmHWM_GiB=%.3f\n", tag, format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
              m[["VmRSS"]], m[["VmHWM"]]), file = stderr())
  flush(stderr()); flush.console()
}
json_str <- function(s) paste0('"', gsub("\t", "\\\\t", gsub("\n", "\\\\n", gsub('(["\\\\])', "\\\\\\1", s))), '"')
json_scalar <- function(v) {
  if (is.na(v)) return("null")
  if (is.character(v)) return(json_str(v))
  if (is.logical(v)) return(if (v) "true" else "false")
  if (is.numeric(v)) return(if (is.finite(v)) format(v, digits = 15, scientific = FALSE, trim = TRUE) else "null")
  json_str(as.character(v))
}
to_json <- function(x, ind = 0) {   # small lists only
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
fsz <- function(p) as.numeric(file.size(p))

CG_CURRENT <- local({  # this process's cgroup memory.current (the capped scope); NA outside a cgroup v2 scope
  l <- grep("^0::", readLines("/proc/self/cgroup"), value = TRUE)
  if (length(l)) file.path("/sys/fs/cgroup", sub("^0::/?", "", l[1]), "memory.current") else NA_character_
})
cg_current_gib <- function() if (!is.na(CG_CURRENT) && file.exists(CG_CURRENT)) as.numeric(readLines(CG_CURRENT)) / 2^30 else NA_real_

write_chunked <- function(vec_owner, slotname, path, size, label) {
  # writes slot(vec_owner, slotname) in chunks of CH entries; the slot vector itself is never copied whole.
  # Each chunk copy is removed and collected right after writeBin (run 1 OOM: with a ~19.5 GiB heap R's GC
  # trigger is far away, so uncollected chunk copies accumulated). One CHUNK progress line per chunk (stderr).
  n <- length(slot(vec_owner, slotname))
  nch <- ceiling(n / CH)
  con <- file(path, "wb")
  t0 <- Sys.time()
  s <- 1L; k <- 0L
  while (s <= n) {
    e <- as.integer(min(as.numeric(n), as.numeric(s) + CH - 1))
    chunk <- slot(vec_owner, slotname)[s:e]
    writeBin(chunk, con, size = size, endian = "little")
    rm(chunk)
    invisible(gc())
    k <- k + 1L
    cat(sprintf("CHUNK vector=%s k=%d/%d pct=%.2f rss_gib=%.4f cg_current_gib=%.4f elapsed_s=%.2f\n", label, k, nch,
                100 * e / n, vm()[["VmRSS"]], cg_current_gib(), as.numeric(difftime(Sys.time(), t0, units = "secs"))),
        file = stderr())
    flush(stderr())
    s <- e + 1L
  }
  close(con)
  cat(sprintf("CHUNK_LOOP_END vector=%s chunks=%d chunk_object_exists=%s\n", label, k, exists("chunk", inherits = FALSE)),
      file = stderr())
  flush(stderr())
  invisible(gc())
  n
}

logmap_names <- function(lm, layer) {
  # names of one layer from a SeuratObject LogMap: rownames where the layer's column is TRUE
  d <- slot(lm, ".Data")
  rn <- rownames(lm); cn <- colnames(lm)
  if (is.null(dim(d))) dim(d) <- c(length(rn), length(cn))
  k <- which(cn == layer)
  if (length(k) != 1) stop(sprintf("layer %s not found exactly once in LogMap columns", layer))
  rn[d[, k]]
}

export_dgc <- function(m, assay, layer, feats, cells, root) {
  cls <- class(m)[1]
  if (cls != "dgCMatrix") stop(sprintf("unexpected matrix class %s in %s/%s: not converted, stopping", cls, assay, layer))
  d <- slot(m, "Dim")
  if (length(feats) != d[1] || length(cells) != d[2])
    stop(sprintf("%s/%s: Dim %d x %d but %d feature / %d cell names", assay, layer, d[1], d[2], length(feats), length(cells)))
  nnz <- length(slot(m, "x"))
  p_last <- slot(m, "p")[d[2] + 1L]
  if (p_last != nnz || length(slot(m, "i")) != nnz) stop(sprintf("%s/%s: p[ncol] / length(i) != length(x)", assay, layer))
  if (typeof(slot(m, "x")) != "double" || typeof(slot(m, "i")) != "integer" || typeof(slot(m, "p")) != "integer")
    stop(sprintf("%s/%s: unexpected slot storage types", assay, layer))
  dir <- file.path(root, "matrices", paste0(assay, "__", layer))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  con <- file(file.path(dir, "dim.bin"), "wb"); writeBin(d, con, size = 4L, endian = "little"); close(con)
  con <- file(file.path(dir, "p.bin"), "wb"); writeBin(slot(m, "p"), con, size = 4L, endian = "little"); close(con)
  invisible(gc())
  write_chunked(m, "i", file.path(dir, "i.bin"), 4L, paste0(assay, "__", layer, "/i"))
  write_chunked(m, "x", file.path(dir, "x.bin"), 8L, paste0(assay, "__", layer, "/x"))
  writeLines(feats, file.path(dir, "features.txt"))
  writeLines(cells, file.path(dir, "cells.txt"))
  exp_sz <- list(dim.bin = 8, p.bin = 4 * (as.numeric(d[2]) + 1), i.bin = 4 * as.numeric(nnz), x.bin = 8 * as.numeric(nnz))
  act_sz <- lapply(setNames(names(exp_sz), names(exp_sz)), function(f) fsz(file.path(dir, f)))
  if (!identical(unlist(exp_sz), unlist(act_sz))) stop(sprintf("%s/%s: written file sizes differ from expected", assay, layer))
  man <- list(source_assay = assay, source_layer = layer, source_matrix_class = cls, shape = as.numeric(d),
              nnz = as.numeric(nnz), endianness = "little", index_base = 0, layout = "CSC (dgCMatrix): column j holds i[p[j]:p[j+1]]",
              dtypes = list(dim = "int32", p = "int32", i = "int32", x = "float64"),
              files = list(dim = "dim.bin", p = "p.bin", i = "i.bin", x = "x.bin", features = "features.txt", cells = "cells.txt"),
              expected_sizes = exp_sz, actual_sizes = act_sz,
              n_feature_names = length(feats), n_cell_names = length(cells),
              names_source = "assay feature/cell LogMap (slot .Data + rownames/colnames)")
  writeLines(to_json(man), file.path(dir, "matrix_manifest.json"))
  list(dir = file.path("matrices", paste0(assay, "__", layer)), shape = as.numeric(d), nnz = as.numeric(nnz), class = cls)
}

assay_layers <- function(a) {
  # list(layer name -> list(matrix, features, cells)) for Assay5 (layers + LogMaps) or v3 Assay (counts slot)
  ac <- class(a)[1]
  if (ac == "Assay5") {
    lys <- slot(a, "layers")
    return(lapply(setNames(names(lys), names(lys)), function(L)
      list(m = lys[[L]], f = logmap_names(slot(a, "features"), L), c = logmap_names(slot(a, "cells"), L))))
  }
  if (ac == "Assay") {
    m <- slot(a, "counts")
    return(list(counts = list(m = m, f = rownames(m), c = colnames(m))))
  }
  stop(sprintf("unexpected assay class %s", ac))
}

main <- function() {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  suppressPackageStartupMessages({ library(Matrix); library(SeuratObject) })
  t0 <- Sys.time()
  mark("READ_START")
  obj <- readRDS(rds)
  mark("READ_COMPLETE")
  read_s <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)

  # ---- direct slot discovery (no accessor, no value access) ----
  ocls <- class(obj)[1]
  if (ocls != "Seurat") stop(sprintf("unexpected object class %s", ocls))
  assays <- slot(obj, "assays")
  info <- list(object_class = class(obj), object_version = as.character(slot(obj, "version")),
               project_name = slot(obj, "project.name"), object_slots = slotNames(obj),
               assay_names = names(assays), assays = list())
  for (an in names(assays)) {
    a <- assays[[an]]
    ai <- list(class = class(a)[1], slots = slotNames(a))
    if (class(a)[1] == "Assay5") {
      lys <- slot(a, "layers")
      ai$layers <- lapply(setNames(names(lys), names(lys)), function(L) list(class = class(lys[[L]])[1], dim = as.numeric(dim(lys[[L]]))))
      ai$cells_logmap_layers <- colnames(slot(a, "cells"))
      ai$features_logmap_layers <- colnames(slot(a, "features"))
      ai$n_cells_logmap <- length(rownames(slot(a, "cells")))
      ai$n_features_logmap <- length(rownames(slot(a, "features")))
    } else if (class(a)[1] == "Assay") {
      ai$layers <- lapply(setNames(c("counts", "data", "scale.data"), c("counts", "data", "scale.data")),
                          function(L) list(class = class(slot(a, L))[1], dim = as.numeric(dim(slot(a, L)))))
    }
    info$assays[[an]] <- ai
  }
  osl <- intersect(c("reductions", "graphs", "neighbors", "commands", "misc", "tools", "images"), slotNames(obj))
  info$other_slots <- lapply(setNames(osl, osl), function(s) names(slot(obj, s)))
  mark("DIRECT_SLOT_DISCOVERY_COMPLETE")

  # ---- metadata ----
  md_dir <- file.path(out, "metadata"); dir.create(md_dir, showWarnings = FALSE)
  md <- slot(obj, "meta.data")
  saveRDS(md, file.path(md_dir, "meta.data.rds"), compress = FALSE)
  writeLines(rownames(md), file.path(md_dir, "meta_rownames.txt"))
  cols <- list()
  for (k in seq_along(md)) {
    nm <- names(md)[k]; v <- md[[k]]; f <- sprintf("col_%02d", k)
    if (is.numeric(v)) {
      con <- file(file.path(md_dir, paste0(f, ".f64")), "wb"); writeBin(as.double(v), con, size = 8L, endian = "little"); close(con)
      cols[[nm]] <- list(class = class(v)[1], file = paste0(f, ".f64"), dtype = "float64", n = length(v))
    } else {
      writeLines(as.character(v), file.path(md_dir, paste0(f, ".txt")))
      con <- file(file.path(md_dir, paste0(f, ".na.u8")), "wb"); writeBin(as.integer(is.na(v)), con, size = 1L); close(con)
      cols[[nm]] <- list(class = class(v)[1], file = paste0(f, ".txt"), na_mask = paste0(f, ".na.u8"),
                         dtype = "utf8 lines", n = length(v),
                         levels = if (is.factor(v)) levels(v) else NULL)
    }
  }
  rm(v)
  idn <- slot(obj, "active.ident")
  saveRDS(idn, file.path(md_dir, "active.ident.rds"), compress = FALSE)
  writeLines(as.character(idn), file.path(md_dir, "active_ident.txt"))
  writeLines(names(idn), file.path(md_dir, "active_ident_names.txt"))
  for (an in names(assays)) {
    a <- assays[[an]]
    if (class(a)[1] == "Assay5") {
      saveRDS(slot(a, "meta.data"), file.path(md_dir, paste0("assay_", an, "_meta.data.rds")), compress = FALSE)
      saveRDS(slot(a, "cells"), file.path(md_dir, paste0("assay_", an, "_cells_logmap.rds")), compress = FALSE)
      saveRDS(slot(a, "features"), file.path(md_dir, paste0("assay_", an, "_features_logmap.rds")), compress = FALSE)
    } else if (class(a)[1] == "Assay") {
      saveRDS(slot(a, "meta.features"), file.path(md_dir, paste0("assay_", an, "_meta.features.rds")), compress = FALSE)
    }
  }
  info$metadata <- list(n_rows = nrow(md), columns = cols, active_ident_levels = levels(idn), files_dir = "metadata")
  rm(md, idn)
  invisible(gc())   # small temporary vectors from the column conversions
  mark("METADATA_EXPORT_COMPLETE")

  # ---- RNA raw counts ----
  if (!("RNA" %in% names(assays))) stop("no RNA assay")
  mark("RNA_COUNTS_EXPORT_START")
  rl <- assay_layers(assays[["RNA"]])
  exp_rna <- grep("^counts(\\..+)?$", names(rl), value = TRUE)
  if (!length(exp_rna)) stop("RNA assay has no counts / counts.* layer")
  info$matrices <- list()
  for (L in exp_rna) info$matrices[[paste0("RNA__", L)]] <- export_dgc(rl[[L]]$m, "RNA", L, rl[[L]]$f, rl[[L]]$c, out)
  info$skipped_layers <- list(RNA = setdiff(names(rl), exp_rna))
  rm(rl)
  mark("RNA_COUNTS_EXPORT_COMPLETE")

  # ---- other assays (guide capture): sparse counts layers only ----
  for (an in setdiff(names(assays), "RNA")) {
    gl <- assay_layers(assays[[an]])
    skipped <- character(0)
    for (L in names(gl)) {
      cl <- class(gl[[L]]$m)[1]
      if (!grepl("^counts(\\..+)?$", L)) { skipped <- c(skipped, L); next }
      if (cl == "matrix" || cl == "array") { skipped <- c(skipped, paste0(L, " (dense, not exported)")); next }
      info$matrices[[paste0(an, "__", L)]] <- export_dgc(gl[[L]]$m, an, L, gl[[L]]$f, gl[[L]]$c, out)
    }
    info$skipped_layers[[an]] <- skipped
    rm(gl)
  }
  mark("GUIDE_EXPORT_COMPLETE")

  # ---- object manifest (file list with sizes) ----
  info$input <- normalizePath(rds)
  info$readRDS_seconds <- read_s
  info$chunk_entries <- CH
  info$r_version <- R.version.string
  info$packages <- list(Matrix = as.character(packageVersion("Matrix")), SeuratObject = as.character(packageVersion("SeuratObject")))
  fl <- list.files(out, recursive = TRUE)
  info$files <- lapply(setNames(fl, fl), function(f) fsz(file.path(out, f)))
  info$completion_sentinel <- "BRIDGE_COMPLETE"
  writeLines(to_json(info), file.path(out, "object_manifest.json"))
  mark("MANIFEST_COMPLETE")
  gc()
  mark("BRIDGE_COMPLETE")
}

tryCatch(main(), error = function(e) {
  cat("BRIDGE_ERROR", conditionMessage(e), "\n", file = stderr()); flush(stderr())
  quit(save = "no", status = 2)
})
