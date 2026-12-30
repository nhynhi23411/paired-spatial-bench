# Chay cac cong cu tren mot lo tep CSV; moi tep cho mot tep .out.csv. Cau hinh theo 06_Design.md muc 3.
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
suppressMessages({
  library(spatstat.geom); library(spatstat.explore); library(spatstat.random)
  library(fda.usc); library(dplyr); library(tidyr); library(SpatialExperiment)
})
args <- commandArgs(TRUE)
tools_ <- strsplit(args[1], ",")[[1]]
make_spe <- function(x) SpatialExperiment::SpatialExperiment(
  assays = list(counts = matrix(1, 1, nrow(x), dimnames = list("g1", NULL))),
  colData = x[, c("Group", "patient", "imageID", "cellType")], spatialCoords = as.matrix(x[, c("x", "y")]))

spicy_p <- function(d, adjust, paired) {
  r <- spicyR::spicy(d, condition = "Group", covariates = if (paired) "patient", imageID = "imageID",
                     cellType = "cellType", spatialCoords = c("x", "y"), r = 40, from = "Tumor", to = "T",
                     adjustAbundance = adjust)
  as.data.frame(spicyR::topPairs(r))$p_value[1]
}
pano_p <- function(d, stat, tau = "patient") {
  lst <- lapply(split(d, d$imageID), make_spe)
  design <- unique(d[, c("imageID", "Group", "patient")])
  design <- data.frame(sample = design$imageID, group = design$Group, patient = design$patient)
  r <- panoramic::panoramic(lst[design$sample], design, cell_type = "cellType",
                            pairs = data.frame(ct1 = "Tumor", ct2 = "T"), radii_um = 40, nsim = 100,
                            window = "rect", group_col = "group", patient_col = "patient", stat = stat, tau_structure = tau)
  r$tables$contrast$p_diff[1]
}
fda_p <- function(d, fun, ...) {
  r <- spatialFDA::spatialInference(make_spe(d), c("Tumor", "T"), fun = fun, marks = "cellType",
                                    rSeq = seq(0, 80, length.out = 41), correction = if (fun == "Gcross") "rs" else "iso",
                                    sample_id = "patient", image_id = "imageID", condition = "Group",
                                    ncores = 1, verbose = FALSE, ...)
  s <- summary(r$mdl)$s.table
  s[grep("^condition", rownames(s))[1], "p-value"]
}
anova_p <- function(d, homogeneous) {
  x <- d  # du moi te bao: goi hoan vi nhan tren moi te bao duoc dua vao (06_Design.md muc 8.1)
  x$ID <- x$imageID
  r <- SpaceANOVA::All_in_one(data = x[, c("Group", "ID", "imageID", "cellType", "x", "y")],
                              fixed_r = seq(0, 80, by = 2), perm = TRUE, nPerm = 19,
                              homogeneous = homogeneous, print = FALSE, cores = 1)
  SpaceANOVA::p_extract(r)[[1]]["Tumor", "T"]
}
configs <- list(
  spicyR = list(paired_default = function(d) spicy_p(d, FALSE, TRUE), paired_adjust = function(d) spicy_p(d, TRUE, TRUE),
                unpaired_default = function(d) spicy_p(d, FALSE, FALSE)),
  panoramic = list(csr = function(d) pano_p(d, "local_comp_enrichment"),
                   global = function(d) pano_p(d, "local_comp_global_enrichment"),
                   csr_patient_sample = function(d) pano_p(d, "local_comp_enrichment", "patient_sample")),
  spatialFDA = list(Gcross = function(d) fda_p(d, "Gcross"), Lcross = function(d) fda_p(d, "Lcross"),
                    # them sau khoa, 06_Design.md muc 8.3
                    Gcross_scat = function(d) fda_p(d, "Gcross", family = mgcv::scat(link = "log")),
                    Lcross_scat = function(d) fda_p(d, "Lcross", family = mgcv::scat(link = "log"))),
  SpaceANOVA = list(homogeneous = function(d) anova_p(d, TRUE), inhomogeneous = function(d) anova_p(d, FALSE))
)

for (f in args[-1]) {
  d <- read.csv(f)
  d$Group <- factor(d$Group, levels = c("Adnexa", "Omentum"))
  d$patient <- d$ID
  rows <- list()
  # ten goi tran = cac che do cua lan chinh; che do them sau phai goi ro "goi:che_do"
  for (spec in tools_) for (mode in if (grepl(":", spec)) sub(".*:", "", spec) else grep("_scat$", names(configs[[spec]]), invert = TRUE, value = TRUE)) {
    tool <- sub(":.*", "", spec)
    set.seed(1)
    t0 <- Sys.time(); err <- ""
    p <- tryCatch({ invisible(capture.output(v <- suppressWarnings(suppressMessages(configs[[tool]][[mode]](d))))); v },
                  error = function(e) { err <<- gsub("[\r\n]+", " ", conditionMessage(e)); NA_real_ })
    rows[[length(rows) + 1]] <- data.frame(tool = tool, mode = mode, p = as.numeric(p)[1], error = err,
                                           seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1))
  }
  out <- do.call(rbind, rows)
  out$version <- vapply(out$tool, function(t) as.character(packageVersion(t)), "")
  write.csv(out, sub("\\.csv$", ".out.csv", f), row.names = FALSE)
}
