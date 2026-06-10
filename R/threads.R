#' Threads used by sdidrs
#'
#' Controls the number of threads used for the parallel variance refits in
#' [vcov.sdid()]. Call with no argument to read the current count; call with `n`
#' to set it (returning the previous value invisibly). Results are independent
#' of the thread count.
#'
#' @param n Integer scalar (>= 1) to set the thread count, or missing to query it.
#' @returns The current thread count (query), or the previous count invisibly
#'   (set).
#' @export
#' @examples
#' sdid_threads()
sdid_threads <- function(n) {
  if (missing(n)) {
    return(sdid_get_threads_rs())
  }
  n <- vctrs::vec_cast(n, integer())
  vctrs::vec_check_size(n, size = 1L)
  old <- sdid_get_threads_rs()
  sdid_set_threads_rs(n)
  invisible(old)
}
