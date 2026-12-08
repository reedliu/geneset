.onAttach <- function(libname, pkgname) {
  path <- system.file("KEGG-NOTICE", package = pkgname, lib.loc = libname)
  packageStartupMessage(paste(readLines(path, encoding = "UTF-8"), collapse = "\n"))
}
