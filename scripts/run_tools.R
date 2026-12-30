# Chay thu: Rscript scripts/run_tools.R data/sim/X.csv [cong_cu...]
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
a <- commandArgs(TRUE); d <- read.csv(a[1]); tools_ <- a[-1]
d$Group <- factor(d$Group, levels = c("Adnexa", "Omentum"))
W <- 650; H <- 440
run <- function(name, expr) {
  if (length(tools_) && !name %in% tools_) return(invisible())
  cat("\n#####", name, "\n")
  t0 <- Sys.time()
  r <- tryCatch(expr, error = function(e) cat("LOI:", conditionMessage(e), "\nTAI:", deparse(conditionCall(e))[1], "\n"))
  cat("thoi gian (s):", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "\n")
}
make_spe <- function(x) SpatialExperiment::SpatialExperiment(
  assays = list(counts = matrix(1, 1, nrow(x), dimnames = list("g1", NULL))), colData = x[, c("Group", "ID", "imageID", "cellType")],
  spatialCoords = as.matrix(x[, c("x", "y")]))

# spicyR khong cho mot subject thuoc hai nhom: thu (a) ID lam hiep bien, (b) coi moi anh doc lap
run("spicyR", for (mode in c("patient_covariate", "unpaired")) {
  r <- tryCatch(spicyR::spicy(d, condition = "Group", covariates = if (mode == "patient_covariate") "ID",
                              imageID = "imageID", cellType = "cellType", spatialCoords = c("x", "y"),
                              r = 40, from = "Tumor", to = "T"),
                error = function(e) { cat(mode, "LOI:", conditionMessage(e), "\n"); NULL })
  if (!is.null(r)) { cat("mode =", mode, "\n"); print(as.data.frame(spicyR::topPairs(r))) }
})

run("panoramic", {
  lst <- lapply(split(d, d$imageID), make_spe)
  design <- unique(d[, c("imageID", "Group", "ID")])
  design <- data.frame(sample = design$imageID, group = design$Group, patient = design$ID)
  r <- panoramic::panoramic(lst[design$sample], design, cell_type = "cellType",
                            pairs = data.frame(ct1 = "Tumor", ct2 = "T"), radii_um = 40, nsim = 100,
                            window = "rect", group_col = "group", patient_col = "patient")
  print(names(r$tables)); print(as.data.frame(r$tables$contrast))
})

run("spatialFDA", {
  spe <- make_spe(d); spe$patient <- spe$ID
  r <- spatialFDA::spatialInference(spe, c("Tumor", "T"), fun = "Gcross", marks = "cellType",
                                    rSeq = seq(0, 80, length.out = 41), correction = "rs",
                                    sample_id = "patient", image_id = "imageID", condition = "Group",
                                    ncores = 1, verbose = FALSE)
  s <- summary(r$mdl); print(s$p.table); print(s$s.table)
})

run("SpaceANOVA", {
  suppressMessages({library(spatstat.geom); library(spatstat.explore); library(spatstat.random); library(fda.usc); library(dplyr); library(tidyr)})
  r <- SpaceANOVA::All_in_one(data = transform(d[d$cellType %in% c("Tumor", "T"), ], ID = imageID), fixed_r = seq(0, 80, by = 2),
                              perm = TRUE, nPerm = 19, print = FALSE, cores = 1)
  print(SpaceANOVA::p_extract(r))
})

run("smoppix", {
  x <- d; names(x)[names(x) == "cellType"] <- "gene"
  hf <- smoppix::buildHyperFrame(x, coordVars = c("x", "y"), imageVars = c("imageID", "Group", "ID"),
                                 imageIdentifier = "imageID")
  p <- smoppix::estPis(hf, pis = "nnPair", null = "background", nPointsAll = 5000, features = c("Tumor", "T"), verbose = FALSE)
  p <- smoppix::addWeightFunction(p, pis = "nnPair", designVars = c("Group", "ID"))
  m <- smoppix::fitLMMs(p, pis = "nnPair", fixedVars = "Group", randomVars = "ID", verbose = FALSE)
  print(smoppix::getResults(m, "nnPair", "Group"))
})
