# Buoc 3: xuat metadata tung te bao (khong xuat ma tran bieu hien)
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
suppressMessages({library(SeuratObject); library(data.table)})
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)
for (f in list.files("data/raw/yeh/seurat/SeuratObj", pattern = "^ST_.*rds$", full.names = TRUE)) {
  so <- readRDS(f)
  m <- as.data.table(so@meta.data, keep.rownames = "cell_id")
  if (!"sites" %in% names(m)) setnames(m, "sites_binary", "sites")
  m <- m[, .(cell_id, samples, patients, sites, cell.types, cell.subtypes = if ("cell.subtypes" %in% names(m)) cell.subtypes else cell.types.nonmal, x, y, nCount_RNA, nFeature_RNA)]
  m[, dataset := sub("_so.rds$", "", basename(f))]
  m[, n_genes_panel := nrow(so[["RNA"]])]
  fwrite(m, file.path("data/processed", paste0(sub(".rds$", "", basename(f)), ".csv.gz")))
  cat(basename(f), nrow(m), "genes:", nrow(so[["RNA"]]), "\n")
  rm(so, m); invisible(gc())
}
