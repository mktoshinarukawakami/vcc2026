#!/usr/bin/env Rscript
# D2: smoke audit of the official VIP K562 genome_wide_filtered.rds (no model computation, no pseudobulk).
#
# Records: class/version, assays/layers (+ GDO guide-capture assay), @commands/@misc/@tools names, raw counts
# class/dim/nnz, sparse slot structure (p/i/x/Dim/Dimnames), NaN/Inf/NA, non-negativity, integer-likeness
# (measured max |x - round(x)|, threshold 1e-8), per-cell UMI / genes vs nCount_RNA / nFeature_RNA, gene
# identifiers, every metadata column, perturbation / guide / fingerprint-quality column candidates, every
# control-like label level with its cell count, true-NTC candidate library sizes, exact VCC 300 overlap.
# Small side tables (perturbation labels, guides, feature names, NTC barcodes) are written for the VCC /
# gene-axis mapping done in Python (scripts/vip_capped_validate.py).
#
# All value checks on counts@x / counts@i run in chunks of 2e7 entries: no full-length logical vector, no
# dense copy. NOT used: as.matrix, NormalizeData, ScaleData, UpdateSeuratObject, DietSeurat, SaveH5Seurat,
# str(), summary(), conversion, pseudobulk.
#
# Every output is written as <name>.tmp; the JSON's last field is the completion sentinel. The launcher
# (scripts/vip_capped_stage.sh) renames the .tmp files only after exit code / OOM / swap / JSON checks pass.
# Run only under the hard memory cap. Usage: Rscript scripts/vip_rds_smoke.R <rds> <pert_counts.csv> <out_dir>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("usage: vip_rds_smoke.R <rds> <pert_counts.csv> <out_dir>")
rds <- args[1]; vcc_csv <- args[2]; out_dir <- args[3]
.libPaths(c(Sys.getenv("VIP_R_LIB", "/home/user/vcc_exp/.r-lib"), .libPaths()))
CHUNK <- 2e7

vm <- function() {  # VmHWM = peak RSS so far, VmRSS = current, in GiB
  s <- readLines("/proc/self/status")
  v <- grep("^(VmHWM|VmRSS):", s, value = TRUE)
  setNames(as.list(round(as.numeric(sub("^\\w+:\\s*(\\d+).*", "\\1", v)) / 1024^2, 4)), sub(":.*", "", v))
}
json_str <- function(s) paste0('"', gsub("\t", "\\\\t", gsub("\n", "\\\\n", gsub('(["\\\\])', "\\\\\\1", s))), '"')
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
q <- function(v) as.list(setNames(quantile(v, c(0, .01, .05, .25, .5, .75, .95, .99, 1), names = FALSE, na.rm = TRUE),
                                  c("min", "p01", "p05", "p25", "median", "p75", "p95", "p99", "max")))
tmp <- function(name) file.path(out_dir, paste0(name, ".tmp"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

res <- list(stage = "D2_smoke", script = "scripts/vip_rds_smoke.R", input = normalizePath(rds),
            r_version = R.version.string, chunk_entries = CHUNK)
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

# ---- structure ----
res$class <- class(obj)
res$object_version <- tryCatch(as.character(slot(obj, "version")), error = function(e) NA_character_)
res$assays <- Assays(obj)
res$default_assay <- DefaultAssay(obj)
res$assay_info <- lapply(setNames(Assays(obj), Assays(obj)), function(a) {
  x <- obj[[a]]
  list(class = class(x)[1], layers = tryCatch(Layers(x), error = function(e) NA_character_), dim = dim(x),
       feature_examples = head(rownames(x), 6))
})
res$reductions <- Reductions(obj)
res$graphs <- Graphs(obj)
res$commands <- names(slot(obj, "commands"))
res$misc_names <- names(slot(obj, "misc"))
res$tools_names <- names(slot(obj, "tools"))
md <- slot(obj, "meta.data")
res$n_cells_meta <- nrow(md)
res$meta_columns <- lapply(md, function(c) {
  o <- list(class = class(c)[1], n_unique = length(unique(c)), n_na = sum(is.na(c)),
            examples = head(as.character(unique(c)), 6))
  if (is.numeric(c)) o$quantiles <- q(c)
  o
})

# ---- raw counts layer: class, sparse slot structure ----
cnt <- tryCatch(LayerData(obj, assay = "RNA", layer = "counts"), error = function(e) NULL)
if (is.null(cnt)) stop("RNA counts layer not found")
n <- length(cnt@x)
dm <- dim(cnt)
p <- cnt@p
res$counts <- list(class = class(cnt)[1], is_sparse = is(cnt, "sparseMatrix"), dim = dm, nnz = n,
                   density = n / prod(as.numeric(dm)), slot_names = slotNames(cnt),
                   x_typeof = typeof(cnt@x), i_typeof = typeof(cnt@i), p_typeof = typeof(p),
                   object_size_gib = round(as.numeric(object.size(cnt)) / 2^30, 4))
dp <- diff(p)
imin <- .Machine$integer.max; imax <- -1L
for (s in seq(1, n, by = CHUNK)) {
  e <- min(n, s + CHUNK - 1)
  ii <- cnt@i[s:e]
  imin <- min(imin, ii); imax <- max(imax, ii)
  rm(ii)
}
res$counts$structure <- list(p_length_ok = length(p) == dm[2] + 1, p_first_zero = p[1] == 0,
                             p_last_eq_nnz = p[length(p)] == n, p_nondecreasing = all(dp >= 0),
                             i_min = imin, i_max = imax, i_in_range = imin >= 0 && imax <= dm[1] - 1,
                             dimnames_present = !is.null(rownames(cnt)) && !is.null(colnames(cnt)),
                             factors_slot_length = length(cnt@factors))
# ---- raw counts values (chunked) ----
mn <- Inf; mx <- -Inf; maxdev <- 0; nonint <- 0; n_nan <- 0; n_inf <- 0; n_na <- 0; zstored <- 0; n_neg <- 0
for (s in seq(1, n, by = CHUNK)) {
  e <- min(n, s + CHUNK - 1)
  xx <- cnt@x[s:e]
  n_nan <- n_nan + sum(is.nan(xx))
  n_inf <- n_inf + sum(is.infinite(xx))
  n_na <- n_na + sum(is.na(xx) & !is.nan(xx))
  xx <- xx[is.finite(xx)]
  if (length(xx)) {
    mn <- min(mn, xx); mx <- max(mx, xx)
    d <- abs(xx - round(xx))
    maxdev <- max(maxdev, d)
    nonint <- nonint + sum(d > 1e-8)
    zstored <- zstored + sum(xx == 0)
    n_neg <- n_neg + sum(xx < 0)
    rm(d)
  }
  rm(xx)
}
res$counts$values <- list(x_min = mn, x_max = mx, n_nan = n_nan, n_inf = n_inf, n_na = n_na,
                          n_negative = n_neg, non_negative = n_neg == 0,
                          max_abs_dev_from_integer = maxdev, n_dev_gt_1e8 = nonint,
                          integer_like = maxdev <= 1e-8, n_explicit_zero = zstored)
lib <- colSums(cnt)
res$counts$per_cell_umi <- q(lib)
res$counts$per_cell_genes <- q(dp)
res$counts$colnames_equal_meta_rownames <- identical(colnames(cnt), rownames(md))
mi <- match(colnames(cnt), rownames(md))
if ("nCount_RNA" %in% names(md)) res$counts$max_abs_diff_colSums_vs_nCount_RNA <- max(abs(lib - md$nCount_RNA[mi]))
if ("nFeature_RNA" %in% names(md)) res$counts$max_abs_diff_nnzcol_vs_nFeature_RNA <- max(abs(dp - md$nFeature_RNA[mi]))
g <- rownames(cnt)
res$genes <- list(n = length(g), n_duplicated = sum(duplicated(g)), n_ensg_like = sum(grepl("^ENSG\\d+", g)),
                  n_with_dot_version = sum(grepl("^ENSG\\d+\\.\\d+$", g)),
                  examples_first = head(g, 8), examples_last = tail(g, 5))
writeLines(g, tmp("vip_filtered_features.txt"))
res$mem_gib$after_counts_checks <- vm()

# ---- perturbation / guide / quality metadata ----
cn <- names(md)
res$column_candidates <- list(
  perturbation = cn[grepl("(?i)(^gene$|target|pert|knock|kd)", cn, perl = TRUE)],
  guide = cn[grepl("(?i)(guide|sgrna|grna|protospacer|gdo)", cn, perl = TRUE)],
  fingerprint_quality = cn[grepl("(?i)(fingerprint|qual|qc|pass|filter|keep|score|percent|mito|^mt|ribo|doublet|ncount|nfeature)", cn, perl = TRUE)],
  batch_sample = cn[grepl("(?i)(sample|batch|lane|gem|orig|library|run)", cn, perl = TRUE)])
for (k in intersect(c("gene", "guide", "sample", "orig.ident"), cn)) {
  tb <- sort(table(as.character(md[[k]])), decreasing = TRUE)
  res$label_tables[[k]] <- list(n_unique = length(tb), top20 = as.list(head(tb, 20)), cells_per_value = q(as.numeric(tb)))
}
if (all(c("gene", "guide") %in% cn)) {
  gg <- as.character(md$gene); gu <- as.character(md$guide)
  res$guide_info <- list(multi_separator_cells = sum(grepl("[,;|+]|--", gu)), guide_examples = head(unique(gu), 10),
                         guides_per_gene = q(as.numeric(tapply(gu, gg, function(v) length(unique(v))))),
                         genes_per_guide_max = max(tapply(gg, gu, function(v) length(unique(v)))))
  tb <- table(paste(gu, gg, sep = "\r"))  # observed (guide, gene) pairs only; no dense guide x gene table
  pr <- do.call(rbind, strsplit(names(tb), "\r", fixed = TRUE))
  gt <- data.frame(guide = pr[, 1], gene = pr[, 2], n_cells = as.integer(tb), stringsAsFactors = FALSE)
  write.table(gt[order(gt$gene, gt$guide), ], tmp("vip_filtered_guides.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  lt <- data.frame(label = names(table(gg)), n_cells = as.integer(table(gg)),
                   n_guides = as.integer(tapply(gu, gg, function(v) length(unique(v)))[names(table(gg))]))
  write.table(lt, tmp("vip_filtered_perturbation_labels.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
if ("nFeature_GDO" %in% cn) res$guide_info$nFeature_GDO_table <- as.list(table(pmin(md$nFeature_GDO, 5)))
if ("nCount_GDO" %in% cn) res$guide_info$nCount_GDO <- q(md$nCount_GDO)

# every control-like level in the perturbation / guide columns (true NTC is NOT decided by the regex alone)
pat <- "(?i)(non[-_ ]?target|no[-_ ]?target|^ntc|control|^ctrl|safe[-_ ]?target|scrambl|negative|intergenic|^neg[-_]|^nt[-_]|empty)"
res$control_candidates <- lapply(setNames(intersect(c("gene", "guide"), cn), intersect(c("gene", "guide"), cn)),
  function(k) { tb <- table(as.character(md[[k]])); as.list(tb[grepl(pat, names(tb), perl = TRUE)]) })
res$ntc_candidate_detail <- list()
for (lab in names(res$control_candidates$gene)) {
  is_c <- as.character(md$gene) == lab
  ci <- match(rownames(md)[is_c], colnames(cnt))
  d <- list(n_cells = sum(is_c), per_cell_umi = q(lib[ci]), per_cell_genes = q(dp[ci]))
  if ("guide" %in% cn) d$guides <- as.list(sort(table(as.character(md$guide[is_c])), decreasing = TRUE))
  if ("sample" %in% cn) d$samples <- as.list(table(as.character(md$sample[is_c])))
  if (grepl("(?i)^(no[-_ ]?target|non[-_ ]?targeting)$", lab, perl = TRUE)) {
    bc <- sort(rownames(md)[is_c])
    writeLines(bc, tmp("vip_filtered_ntc_barcodes.txt"))
    d$barcodes_written <- TRUE
  }
  res$ntc_candidate_detail[[lab]] <- d
}
if (!length(res$ntc_candidate_detail)) res$ntc_candidate_detail <- NULL
res$sample_overall <- if ("sample" %in% cn) as.list(table(as.character(md$sample))) else NULL

# ---- VCC 300 exact overlap (full exact/Ensembl/alias/ambiguous mapping is done in Python) ----
vcc <- read.csv(vcc_csv, stringsAsFactors = FALSE)$target_gene
gtab <- table(as.character(md$gene))
nc <- as.numeric(gtab[vcc]); nc[is.na(nc)] <- 0
res$vcc300_exact <- list(n_list = length(vcc), n_present = sum(nc > 0), n_ge20_cells = sum(nc >= 20),
                         n_ge40_cells = sum(nc >= 40), n_measured_as_feature = sum(vcc %in% g),
                         cells_per_present_target = q(nc[nc > 0]))

rm(cnt, lib, dp, p)
res$object_size_gib <- round(as.numeric(object.size(obj)) / 2^30, 4)
gcm <- gc()
res$gc_max_used_mb <- as.list(setNames(gcm[, ncol(gcm)], rownames(gcm)))
res$mem_gib$end <- vm()
res$elapsed_seconds <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
res$completion_sentinel <- "VIP_D2_SMOKE_COMPLETE"
writeLines(to_json(res), tmp("vip_filtered_object_audit.json"))
cat("VIP_D2_SMOKE_COMPLETE; VmHWM", res$mem_gib$end$VmHWM, "GiB; elapsed", res$elapsed_seconds, "s\n")
