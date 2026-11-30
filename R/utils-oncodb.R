#' Parse OncoDB FDR values, including censored ones
#'
#' OncoDB reports its most significant q-values in censored form (e.g.
#' `"q<=9.5e-20"`), which `as.numeric()` silently turns into `NA`. Since the
#' censored values are the *most* significant, dropping them inverts the
#' evidence. The bound is used as-is (an upper bound on q, so `-log10(q)` is a
#' conservative lower bound on the evidence).
#'
#' @param x Character or numeric vector of q-values.
#' @return Numeric vector.
#' @examples
#' parse_oncodb_fdr(c("q<=9.5e-20", "2.30E-20", "0.05"))
#' @export
parse_oncodb_fdr <- function(x) {
  s <- trimws(as.character(x))
  s <- sub("^[qp]?\\s*<=?\\s*", "", s)
  suppressWarnings(as.numeric(s))
}
