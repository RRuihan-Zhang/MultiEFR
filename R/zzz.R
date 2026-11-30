.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    "MultiEFR: High-dimensional multi-study elliptical factor regression model."
  )
}

.onUnload <- function(libpath) {
  library.dynam.unload("MultiEFR", libpath)
}