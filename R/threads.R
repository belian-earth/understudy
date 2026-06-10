#' Set the number of threads used by sdidrs
#'
#' Controls parallelism for the variance refits ([vcov.synthdid_estimate()]).
#' Set to 1 (the default) for sequential processing with zero overhead, or
#' higher to refit replications in parallel via rayon. Results are independent
#' of the thread count.
#'
#' @param n Integer scalar; number of threads (>= 1).
#' @returns Invisibly, the previous thread count.
#' @rdname sdid_threads
#' @export
sdid_set_threads <- function(n = 1L) {
  n <- vctrs::vec_cast(n, integer())
  vctrs::vec_check_size(n, size = 1L)
  old <- sdid_get_threads_rs()
  sdid_set_threads_rs(n)
  invisible(old)
}

#' @rdname sdid_threads
#' @returns Integer scalar; the current thread count.
#' @export
sdid_get_threads <- function() {
  sdid_get_threads_rs()
}
