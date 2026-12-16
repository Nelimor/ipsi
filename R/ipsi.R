#' Fit and apply the Integrated Phenotypic Selection Index
#'
#' Derives integrated trait weights from a calibration data set in which the
#' target trait was measured, then scores and ranks genotypes using only the
#' secondary traits.
#'
#' Trait direction must be supplied. Values are standardized and then oriented
#' so that higher is always better before the weights are applied, which means a
#' higher IPSI score always indicates a more desirable genotype. Getting a
#' direction wrong reverses that trait's contribution and is the commonest way
#' to obtain a nonsensical index, so no default is assumed.
#'
#' When weights are derived, a warning names any trait whose direct effect on
#' the target runs against its stated direction. Such a trait is weighted by the
#' size of its effect, not its sign.
#'
#' Traits are standardized within the population being scored, including when
#' \code{weights} from another population are applied. A trait with no
#' variation in that population contributes nothing to the scores. Rows with a
#' missing trait value are rejected.
#'
#' @param data A data frame of genotype values, typically BLUPs, one row per
#'   genotype.
#' @param traits Character vector naming the secondary trait columns.
#' @param target Length-one character naming the target trait, for example
#'   grain yield. Required to derive the weights.
#' @param direction Character vector the same length as \code{traits}, each
#'   element \code{"h"} if higher values are desirable or \code{"l"} if lower
#'   values are desirable. May be named, in which case it is matched to
#'   \code{traits} by name.
#' @param id Optional length-one character naming a genotype identifier column.
#' @param n_pc How many principal components the weights retain. Passed to
#'   \code{\link{ipsi_weights}}; ignored when \code{weights} is supplied.
#'   Defaults to \code{"kaiser"}, every component with an eigenvalue above one.
#' @param weights Optional \code{ipsi_weights} object or named numeric vector.
#'   Supply this to apply weights derived elsewhere, for instance from a
#'   calibration trial, to a population in which the target was not measured.
#'   When given, \code{target} may be \code{NULL}.
#'
#' @return An object of class \code{ipsi} containing the scores, the ranks, the
#'   weights used, and, when the target was available, the agreement between
#'   index and target.
#'
#' @examples
#' hs <- read.csv(system.file("extdata", "hs_blups.csv", package = "ipsi"))
#' tr <- c("ASI", "PA", "EPP", "EASP", "LD", "LF", "TB")
#' dir <- c("l", "l", "h", "l", "l", "l", "l")
#'
#' ## derive weights and score genotypes under heat stress
#' fit <- ipsi(hs, traits = tr, target = "GY", direction = dir, id = "GENOTYPE")
#' fit
#' summary(fit)
#' plot(fit)
#'
#' ## apply the heat-stress weights to another population without its yield
#' ds <- read.csv(system.file("extdata", "dshs_blups.csv", package = "ipsi"))
#' new <- ipsi(ds, traits = tr, direction = dir, id = "GENOTYPE",
#'             weights = fit$weights)
#' head(new$scores)
#' @export
ipsi <- function(data, traits, target = NULL, direction, id = NULL,
                 weights = NULL, n_pc = "kaiser") {

  stopifnot(is.data.frame(data))
  if (is.null(weights) && is.null(target))
    stop("supply either `target` (to derive weights) or `weights` (to apply them)")

  ## ---- direction ----------------------------------------------------------
  if (!is.null(names(direction))) {
    if (!all(traits %in% names(direction)))
      stop("`direction` is named but does not cover every trait")
    direction <- direction[traits]
  }
  if (length(direction) != length(traits))
    stop("`direction` must have one entry per trait")
  direction <- tolower(as.character(direction))
  if (!all(direction %in% c("h", "l")))
    stop("`direction` entries must be \"h\" or \"l\"")
  names(direction) <- traits

  miss <- setdiff(c(traits, target), names(data))
  if (length(miss))
    stop("columns not found in data: ", paste(miss, collapse = ", "))
  bad <- which(!stats::complete.cases(data[, traits, drop = FALSE]))
  if (length(bad))
    stop("missing values in `traits` in row(s) ",
         paste(utils::head(bad, 10), collapse = ", "),
         if (length(bad) > 10) ", ...",
         "; impute or drop them first")

  ## ---- weights ------------------------------------------------------------
  derived <- is.null(weights)
  if (derived) {
    w_obj <- ipsi_weights(data, traits, target, n_pc = n_pc)
    w <- stats::setNames(w_obj$weight, w_obj$trait)[traits]

    ## The path weight uses the size of each direct effect, not its sign. Flag
    ## any trait whose direct effect on the target runs against its stated
    ## direction, taking higher target values as desirable.
    de <- stats::setNames(w_obj$direct, w_obj$trait)[traits]
    against <- traits[!is.na(de) &
                        ((direction == "h" & de < 0) | (direction == "l" & de > 0))]
    if (length(against))
      warning("direct effect on ", target, " runs against the stated direction for ",
              paste(against, collapse = ", "),
              "; these traits are weighted by the size of their effect only")
  } else {
    w_obj <- weights
    w <- if (inherits(weights, "ipsi_weights"))
      stats::setNames(weights$weight, weights$trait)[traits] else weights[traits]
    if (anyNA(w)) stop("`weights` does not cover every trait")
    if (any(w < 0)) stop("`weights` must not be negative; use `direction` to orient traits")
    if (!(sum(w) > 0)) stop("`weights` must have a positive sum")
    w <- w / sum(w)
  }

  ## ---- score --------------------------------------------------------------
  z <- scale(data[, traits, drop = FALSE])
  flat <- traits[!(apply(data[, traits, drop = FALSE], 2, stats::sd) > 0)]
  if (length(flat)) {
    ## a trait with no variation cannot separate genotypes
    if (!derived)
      warning("no variation in ", paste(flat, collapse = ", "),
              " in this population; it does not contribute to the scores")
    z[, flat] <- 0
  }
  sgn <- ifelse(direction == "h", 1, -1)
  zo <- sweep(z, 2, sgn, `*`)              # orient: higher is better
  score <- as.numeric(zo %*% w)

  ids <- if (!is.null(id)) as.character(data[[id]]) else
    if (!is.null(rownames(data))) rownames(data) else seq_len(nrow(data))

  res <- data.frame(id = ids, IPSI = score,
                    rank = rank(-score, ties.method = "min"),
                    .row = seq_len(nrow(data)),
                    stringsAsFactors = FALSE)
  if (!is.null(target)) res[[target]] <- data[[target]]
  res <- res[order(res$rank), ]
  rownames(res) <- NULL

  agree <- NULL
  if (!is.null(target)) {
    y <- data[[target]]
    agree <- list(
      pearson  = stats::cor(score, y),
      spearman = stats::cor(score, y, method = "spearman"),
      lm       = stats::lm(y ~ score))
  }

  structure(list(scores = res, weights = w_obj, w = w,
                 direction = direction, traits = traits, target = target,
                 agreement = agree, n = nrow(data), derived = derived,
                 fit_data = data[, c(traits, target), drop = FALSE]),
            class = "ipsi")
}
