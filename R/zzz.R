# nocov start
.onLoad <- function(libname, pkgname) {
  n <- getOption("understudy.threads")
  if (is.null(n)) {
    env <- Sys.getenv("UNDERSTUDY_NUM_THREADS", unset = "")
    if (nzchar(env)) {
      n <- as.integer(env)
    }
  }
  if (!is.null(n) && !is.na(n) && n >= 1L) {
    sdid_set_threads_rs(as.integer(n))
  }
}
# nocov end
