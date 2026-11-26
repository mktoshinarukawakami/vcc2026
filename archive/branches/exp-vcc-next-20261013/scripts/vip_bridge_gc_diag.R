#!/usr/bin/env Rscript
# Diagnostic (synthetic only; never reads the VIP RDS): does the bridge exporter's chunked writeBin loop leak
# memory as uncollected garbage when the R heap is large? Builds an S4 holder with a big int + double vector
# (heap ~ <gib> GiB), runs the exporter's exact write_chunked() loop to /dev/null, and prints VmRSS growth,
# once as in the exporter (no explicit gc) and once with gc() after every chunk.
# Usage: Rscript scripts/vip_bridge_gc_diag.R <heap_gib> <mode: nogc|gc>
args <- commandArgs(trailingOnly = TRUE)
heap_gib <- as.numeric(args[1]); mode <- args[2]
CH <- 20000000L
rss <- function() { s <- readLines("/proc/self/status"); round(as.numeric(sub("\\D*(\\d+).*", "\\1", grep("^VmRSS:", s, value = TRUE))) / 1024^2, 3) }
setClass("Holder", representation(i = "integer", x = "numeric"))
n <- as.integer(heap_gib * 2^30 / 12)          # 4 B (i) + 8 B (x) per entry, like a dgCMatrix
h <- new("Holder", i = rep_len(1:1000, n), x = rep_len(c(1, 2, 3), n))
gc()
cat(sprintf("mode=%s entries=%d heap~%.2f GiB  VmRSS before loop %.3f GiB\n", mode, n, heap_gib, rss()))
write_chunked <- function(vec_owner, slotname, path, size) {   # copied from scripts/vip_rds_bridge_export.R
  n <- length(slot(vec_owner, slotname))
  con <- file(path, "wb")
  s <- 1L
  while (s <= n) {
    e <- as.integer(min(as.numeric(n), as.numeric(s) + CH - 1))
    writeBin(slot(vec_owner, slotname)[s:e], con, size = size, endian = "little")
    if (mode == "gc") invisible(gc(verbose = FALSE))
    s <- e + 1L
  }
  close(con)
  n
}
r0 <- rss()
write_chunked(h, "i", "/dev/null", 4L); r1 <- rss()
write_chunked(h, "x", "/dev/null", 8L); r2 <- rss()
cat(sprintf("mode=%s  VmRSS after i-loop %.3f GiB (+%.3f), after x-loop %.3f GiB (+%.3f vs start); chunks i/x %d each\n",
            mode, r1, r1 - r0, r2, r2 - r0, ceiling(n / CH)))
