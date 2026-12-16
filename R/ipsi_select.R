#' Selection differentials and predicted genetic advance
#'
#' Selects a proportion of genotypes by a fitted index and returns the selection
#' differential for every trait, together with the predicted response for the
#' target trait when a heritability is supplied.
#'
#' Predicted genetic advance uses the breeder's equation, GA = h2 * S, where S
#' is the phenotypic selection differential and h2 the heritability of the
#' target trait (Lush 1937; Falconer and Mackay 1996). Genetic advance as a
#' percentage of the mean follows Johnson et al. (1955).
#'
#' Percentages need a population mean on the original scale. BLUPs expressed
#' as deviations have a mean of zero, so percentages are returned as \code{NA}
#' for any trait whose mean is zero. Supply \code{target_mean}, the raw mean of
#' the target trait, to obtain genetic advance as a percentage of the mean in
#' that case.
#'
#' \code{data} must hold the same genotypes, in the same order and with the same
#' values, as the data used to fit \code{object}.
#'
#' @param object An object of class \code{ipsi}.
#' @param data The data frame used to fit the index, in its original row order.
#' @param n Number of genotypes to select. Give either \code{n} or
#'   \code{intensity}.
#' @param intensity Proportion of genotypes selected, for example 0.185. This
#'   is the selected proportion, not the standardized selection intensity i.
#' @param h2 Optional heritability of the target trait, used for predicted
#'   genetic advance.
#' @param target_mean Optional population mean of the target trait on its
#'   original scale. Used for genetic advance as a percentage of the mean when
#'   \code{data} holds deviations, such as BLUPs.
#'
#' @return An object of class \code{ipsi_selection} holding the selected
#'   genotype identifiers, a table of selection differentials by trait on the
#'   original and standardized scales, and, when \code{h2} is supplied, the
#'   predicted genetic advance for the target trait.
#'
#' @examples
#' hs <- read.csv(system.file("extdata", "hs_blups.csv", package = "ipsi"))
#' tr <- c("ASI", "PA", "EPP", "EASP", "LD", "LF", "TB")
#' fit <- ipsi(hs, traits = tr, target = "GY",
#'             direction = c("l", "l", "h", "l", "l", "l", "l"), id = "GENOTYPE")
#'
#' ## the bundled values are BLUP deviations, so the raw grain yield mean
#' ## (2,089 kg/ha) is supplied for genetic advance as a percentage of the mean
#' sel <- ipsi_select(fit, hs, intensity = 0.185, h2 = 0.683, target_mean = 2089)
#' sel
#' @export
ipsi_select <- function(object, data, n = NULL, intensity = NULL, h2 = NULL,
                        target_mean = NULL) {

  stopifnot(inherits(object, "ipsi"), is.data.frame(data))
  if (is.null(n) && is.null(intensity))
    stop("supply either `n` or `intensity`")
  if (nrow(data) != object$n)
    stop("`data` must have the same rows, in the same order, as the data used to fit")
  cols <- c(object$traits, object$target)
  if (!all(cols %in% names(data)))
    stop("`data` lacks columns used to fit: ",
         paste(setdiff(cols, names(data)), collapse = ", "))
  if (!is.null(object$fit_data) &&
      !isTRUE(all.equal(unname(as.matrix(data[, cols, drop = FALSE])),
                        unname(as.matrix(object$fit_data[, cols, drop = FALSE])))))
    stop("`data` does not match the data used to fit: same genotypes, ",
         "same order and same values are required")

  N <- nrow(data)
  if (is.null(n)) n <- max(1L, round(intensity * N))
  if (n >= N) stop("`n` must be smaller than the number of genotypes")

  ## scores are sorted by rank and carry the original row index
  sel_rows  <- object$scores$.row[seq_len(n)]
  sel_names <- object$scores$id[seq_len(n)]

  d <- data[, cols, drop = FALSE]

  mu  <- colMeans(d)
  sdv <- apply(d, 2, stats::sd)
  sel <- colMeans(d[sel_rows, , drop = FALSE])

  ## a mean that is zero within rounding, as for BLUP deviations, gives no
  ## meaningful percentage
  zero_mean <- abs(mu) <= sqrt(.Machine$double.eps) * pmax(sdv, 1)

  tab <- data.frame(
    trait           = names(mu),
    population      = as.numeric(mu),
    selected        = as.numeric(sel),
    differential    = as.numeric(sel - mu),
    standardized    = as.numeric((sel - mu) / sdv),
    percent_of_mean = as.numeric(ifelse(zero_mean, NA_real_, 100 * (sel - mu) / abs(mu))),
    row.names = NULL, stringsAsFactors = FALSE)

  ## report differentials in the desirable direction for each trait
  sgn <- ifelse(object$direction[tab$trait] == "h", 1, -1)
  sgn[is.na(sgn)] <- 1                      # the target trait
  tab$gain_oriented <- tab$standardized * sgn

  gain <- NULL
  if (!is.null(h2) && !is.null(object$target)) {
    i <- match(object$target, tab$trait)
    m <- if (!is.null(target_mean)) target_mean else tab$population[i]
    gam <- if (abs(m) <= sqrt(.Machine$double.eps) * max(sdv[i], 1)) {
      warning("the target mean is zero, as for BLUP deviations; ",
              "supply `target_mean` to obtain GAM")
      NA_real_
    } else 100 * h2 * tab$differential[i] / abs(m)
    gain <- list(h2  = h2,
                 S   = tab$differential[i],
                 GA  = h2 * tab$differential[i],
                 GAM = gam)
  }

  structure(list(selected = sel_names, rows = sel_rows, n = n,
                 intensity = n / N, table = tab, gain = gain,
                 target = object$target),
            class = "ipsi_selection")
}


#' @export
print.ipsi_selection <- function(x, ...) {
  cat("IPSI selection: ", x$n, " of ", round(x$n / x$intensity), " genotypes (",
      round(100 * x$intensity, 1), "%)\n", sep = "")
  cat(strrep("-", 78), "\n", sep = "")
  print(format(x$table, digits = 4), row.names = FALSE)
  cat(strrep("-", 78), "\n", sep = "")
  cat("gain_oriented is the standardized differential signed so that positive is desirable.\n")
  if (!is.null(x$gain))
    cat(sprintf("Predicted genetic advance for %s: h2 = %.3f, S = %.1f, GA = %.1f (%s of mean)\n",
                x$target, x$gain$h2, x$gain$S, x$gain$GA,
                if (is.na(x$gain$GAM)) "NA" else sprintf("%.1f%%", x$gain$GAM)))
  invisible(x)
}
