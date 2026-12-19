# Start local R workers without tying the listening port to the model seed.
local_workers <- function(workers) {
  for (offset in 0:31) {
    port <- 11000L + (Sys.getpid() + offset) %% 1000L
    pool <- tryCatch(parallel::makePSOCKcluster(workers, port=port), error=identity)
    if (!inherits(pool, "error")) return(pool)

    # Only the initial bind precedes worker creation. Propagate all later errors.
    call <- conditionCall(pool)
    if (!is.call(call) || !identical(call[[1L]], quote(serverSocket))) stop(pool)
    message("PSOCK listener failed on port ", port, " (attempt ", offset + 1L, "/32)")
  }
  stop(pool)
}
