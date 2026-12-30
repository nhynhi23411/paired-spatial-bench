# Doi chung am: du lieu co so, dao nhan vi tri ngau nhien trong tung benh nhan va hai anh giong het nhau
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
suppressMessages({library(spatstat.geom); library(SpatialExperiment)})
d <- read.csv("data/sim/N_same.csv"); d$patient <- d$ID
make_spe <- function(x) SpatialExperiment::SpatialExperiment(assays = list(counts = matrix(1, 1, nrow(x), dimnames = list("g1", NULL))),
  colData = x[, c("Group","patient","imageID","cellType")], spatialCoords = as.matrix(x[, c("x","y")]))
fit <- function(d, label) {
  lst <- lapply(split(d, d$imageID), make_spe)
  des <- unique(d[, c("imageID","Group","patient")]); des <- data.frame(sample = des$imageID, group = factor(des$Group), patient = des$patient)
  r <- panoramic::panoramic(lst[des$sample], des, cell_type = "cellType", pairs = data.frame(ct1="Tumor", ct2="T"),
                            radii_um = 40, nsim = 100, window = "rect", group_col = "group", patient_col = "patient", tau_structure = "patient_sample")
  cat("\n==", label, "\n"); print(r$tables$contrast[, c("beta_diff","se_diff","p_diff")])
  s <- as.data.frame(r$tables$spatialstats); v <- intersect(c("yi","vi","sample","group"), names(s))
  if (label == "goc") { print(head(s[, v], 6)); cat("sd yi:", sd(s$yi), " trung vi se:", median(sqrt(s$vi)), "\n"); print(head(as.data.frame(r$tables$meta), 3)) }
}
fit(d, "goc")
set.seed(5)
for (i in 1:3) {
  sw <- d; flip <- sample(unique(d$ID), 12); k <- sw$ID %in% flip
  sw$Group[k] <- ifelse(sw$Group[k] == "Adnexa", "Omentum", "Adnexa"); sw$imageID <- paste0(sw$ID, "_", sw$Group)
  fit(sw, paste("dao nhan", i))
}
