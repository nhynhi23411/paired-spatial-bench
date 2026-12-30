# Buoc 3: xem cau truc tung object Seurat (bo PerturbSeq vi khong phai du lieu khong gian)
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
suppressMessages(library(SeuratObject))
for (f in list.files("data/raw/yeh/seurat/SeuratObj", pattern = "^ST_.*rds$", full.names = TRUE)) {
  so <- readRDS(f)
  cat("\n=====", basename(f), "cells:", nrow(so@meta.data), "\n")
  cat("reductions:", names(so@reductions), " images:", names(so@images), " assays:", names(so@assays), "\n")
  m <- so@meta.data
  for (cl in names(m)) {
    v <- m[[cl]]
    cat(sprintf("  %-32s %-10s n_unique=%-8d NA=%-8d e.g. %s\n", cl, class(v)[1], length(unique(v)), sum(is.na(v)),
                paste(head(unique(as.character(v)), 4), collapse = " | ")))
  }
  rm(so, m); invisible(gc())
}
