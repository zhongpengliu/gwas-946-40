# Stage 02 writes round-trip decimals. MLM and FarmCPU both consume them directly.
read_rmvp_traits <- function(path, traits, ids, require_order = FALSE) {
  x <- read.delim(path, colClasses = "character", check.names = FALSE,
                  quote = "", comment.char = "", na.strings = "NA", fill = FALSE)
  if (anyDuplicated(names(x)) || !all(c("Taxa", traits) %in% names(x))) {
    stop("Missing or duplicate phenotype columns")
  }
  if (anyNA(x$Taxa) || anyNA(ids) || any(!nzchar(x$Taxa)) || anyDuplicated(x$Taxa) ||
      anyDuplicated(ids) || !setequal(x$Taxa, ids) || (require_order && !identical(x$Taxa, ids))) {
    stop("Sample mismatch between mvp.geno.ind and Stage 02")
  }
  x <- x[match(ids, x$Taxa), c("Taxa", traits), drop = FALSE]
  for (tr in traits) {
    values <- as.numeric(x[[tr]])
    if (!identical(is.na(x[[tr]]), is.na(values)) || any(is.infinite(values)) ||
        length(unique(values[!is.na(values)])) < 2L) {
      stop("Invalid or constant rMVP phenotype: ", tr)
    }
    x[[tr]] <- values
  }
  x
}
