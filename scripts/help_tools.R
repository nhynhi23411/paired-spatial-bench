.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
show <- function(pkg, topic) {
  db <- tools::Rd_db(pkg); f <- paste0(topic, ".Rd")
  if (is.null(db[[f]])) { cat("khong co", pkg, topic, "\n"); return() }
  cat("\n=====", pkg, topic, "\n"); tools::Rd2txt(db[[f]], out = stdout(), options = list(underline_titles = FALSE))
}
show("spicyR", "spicy"); show("panoramic", "panoramic"); show("spatialFDA", "spatialInference")
show("SpaceANOVA", "All_in_one"); show("SpaceANOVA", "Spat.summary")
