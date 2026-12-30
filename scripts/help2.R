.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
for (tp in list(c("SpaceANOVA","Spat.summary"), c("smoppix","buildHyperFrame"), c("smoppix","estPis"), c("smoppix","fitLMMs"), c("smoppix","getResults"))) {
  db <- tools::Rd_db(tp[1]); h <- names(db)[sapply(db, function(x) any(grepl(paste0("\\b", gsub(".", "\\.", tp[2], fixed=TRUE), "\\b"), unlist(lapply(x[sapply(x, attr, "Rd_tag") == "\\alias"], as.character)))))]
  if (length(h)) { cat("\n=====", tp, "\n"); tools::Rd2txt(db[[h[1]]], out = stdout(), options = list(underline_titles = FALSE)) }
}
