#' Derive integrated trait weights
#'
#' Computes weights for secondary traits by averaging two normalized sources of
#' information: the absolute standardized direct effects of each trait on the
#' target trait, from path coefficient analysis, and each trait's contribution
#' to the retained principal components of the secondary traits.
#'
#' Path analysis weights traits by how directly they act on the target.
#' Principal component analysis weights them by the independent variation they
#' carry. The two disagree, and averaging retains both. The target trait is
#' excluded from the principal component analysis.
#'
#' The principal component half of the weight is taken across every retained
#' component, not the first alone. A trait whose variation loads on a later
#' component carries real independent information, and a first-component-only
#' weight discards it. Contributions are pooled across the retained components
#' in proportion to the variance each one explains, renormalized over the
#' retained set. Because each component's squared loadings already sum to one,
#' so does the pooled result.
#'
#' @param data A data frame of genotype values, typically BLUPs. One row per
#'   genotype.
#' @param traits Character vector naming the secondary trait columns.
#' @param target Length-one character naming the target trait column, for
#'   example grain yield.
#' @param n_pc How many principal components to retain. \code{"kaiser"}, the
#'   default, keeps every component with an eigenvalue above one. \code{"pc1"}
#'   keeps only the first, reproducing the behaviour of ipsi 0.1.0. A positive
#'   whole number keeps that many.
#'
#' @return An object of class \code{ipsi_weights}: a data frame with one row per
#'   trait giving the standardized direct effect, the normalized path weight,
#'   the pooled principal component contribution, and the integrated weight.
#'   Integrated weights sum to one. A trait with no variation among genotypes
#'   gets a weight of zero, with a warning, and a missing direct effect.
#'   Two further columns, \code{pc1_contrib} and
#'   \code{weight_pc1}, give the first-component-only values for comparison.
#'   Attributes carry the regression R squared, the residual effect, the number
#'   of components retained, their eigenvalues, and the variance they explain.
#'
#' @examples
#' hs <- read.csv(system.file("extdata", "hs_blups.csv", package = "ipsi"))
#' tr <- c("ASI", "PA", "EPP", "EASP", "LD", "LF", "TB")
#' w <- ipsi_weights(hs, traits = tr, target = "GY")
#' w
#'
#' ## first component only, as in ipsi 0.1.0
#' ipsi_weights(hs, traits = tr, target = "GY", n_pc = "pc1")
#' @export
ipsi_weights <- function(data, traits, target, n_pc = "kaiser") {

  stopifnot(is.data.frame(data), length(target) == 1L)
  miss <- setdiff(c(traits, target), names(data))
  if (length(miss))
    stop("columns not found in data: ", paste(miss, collapse = ", "))
  if (target %in% traits)
    stop("`target` must not also appear in `traits`")
  if (length(traits) < 2L)
    stop("at least two secondary traits are required")

  d <- data[, c(traits, target), drop = FALSE]
  if (anyNA(d))
    stop("missing values in `traits` or `target`; impute or drop them first")
  if (nrow(d) < 3 * length(traits))
    warning("fewer than three genotypes per trait; path coefficients may be unstable")

  ## A trait with no variation among genotypes carries no information for
  ## ranking. It is set aside with a weight of zero and the weights are derived
  ## from the remaining traits.
  sds  <- vapply(d, stats::sd, numeric(1))
  flat <- traits[!(sds[traits] > 0)]
  if (!(sds[target] > 0))
    stop("the target trait has no variation; weights cannot be derived")
  if (length(flat)) {
    warning("no variation in ", paste(flat, collapse = ", "),
            "; given a weight of zero")
    all_traits <- traits
    traits <- setdiff(traits, flat)
    if (length(traits) < 2L)
      stop("fewer than two secondary traits vary; weights cannot be derived")
    d <- d[, c(traits, target), drop = FALSE]
  } else {
    all_traits <- traits
  }

  z <- as.data.frame(scale(d))

  ## ---- path coefficients: standardized partial regression -----------------
  fml <- stats::as.formula(paste(target, "~", paste(traits, collapse = " + ")))
  fit <- stats::lm(fml, data = z)
  direct <- stats::coef(fit)[traits]
  r2 <- summary(fit)$r.squared

  w_path <- abs(direct) / sum(abs(direct))

  ## ---- principal components: target excluded ------------------------------
  pca  <- stats::prcomp(z[, traits, drop = FALSE], center = FALSE, scale. = FALSE)
  ev   <- pca$sdev^2
  prop <- ev / sum(ev)

  k <- pc_count(n_pc, ev, length(traits))

  ## Squared eigenvector elements are the contribution of each trait to each
  ## component. The sign of an eigenvector is arbitrary, so squaring is what
  ## makes the quantity meaningful. Each column sums to one by construction.
  contrib <- pca$rotation[traits, seq_len(k), drop = FALSE]^2

  ## Pool across the retained components, weighting each by the share of the
  ## retained variance it carries. Sums to one without renormalizing.
  cw   <- prop[seq_len(k)] / sum(prop[seq_len(k)])
  w_pc <- stats::setNames(as.numeric(contrib %*% cw), traits)

  ## kept for the sensitivity comparison against ipsi 0.1.0
  w_pc1 <- stats::setNames(pca$rotation[traits, 1]^2, traits)

  ## ---- integrate ----------------------------------------------------------
  w     <- 0.5 * (w_path + w_pc[traits])
  w_old <- 0.5 * (w_path + w_pc1[traits])

  out <- data.frame(
    trait       = traits,
    direct      = as.numeric(direct),
    path_weight = as.numeric(w_path),
    pc_contrib  = as.numeric(w_pc[traits]),
    weight      = as.numeric(w),
    pc1_contrib = as.numeric(w_pc1[traits]),
    weight_pc1  = as.numeric(w_old),
    row.names   = NULL,
    stringsAsFactors = FALSE)
  if (length(flat))
    out <- rbind(out, data.frame(
      trait = flat, direct = NA_real_, path_weight = 0, pc_contrib = 0,
      weight = 0, pc1_contrib = 0, weight_pc1 = 0,
      row.names = NULL, stringsAsFactors = FALSE))
  out <- out[order(-out$weight), ]
  rownames(out) <- NULL

  structure(out,
            class    = c("ipsi_weights", "data.frame"),
            r2       = r2,
            residual = sqrt(1 - r2),
            n_pc     = k,
            eigen    = ev,
            pc_var   = sum(prop[seq_len(k)]),
            pc1_var  = prop[1],
            model    = fit,
            target   = target,
            flat     = flat)
}


#--------------------------------------------------------------------------
# How many components to keep. Split out so the rule is testable on its own
# and so ipsi() and ipsi_weights() cannot drift apart.
#--------------------------------------------------------------------------
pc_count <- function(n_pc, ev, p) {

  k <- if (identical(n_pc, "kaiser")) {
    ## Kaiser's rule on standardized data: a component worth keeping explains
    ## more than one trait's worth of variance. The floor is guarded at one,
    ## since a data set with no eigenvalue above one still needs a weight.
    max(1L, sum(ev > 1))
  } else if (identical(n_pc, "pc1")) {
    1L
  } else {
    if (!is.numeric(n_pc) || length(n_pc) != 1L || n_pc != round(n_pc))
      stop('`n_pc` must be "kaiser", "pc1", or a single whole number')
    as.integer(n_pc)
  }

  if (k < 1L || k > p)
    stop("`n_pc` must be between 1 and the number of traits (", p, ")")

  k
}


#' @export
print.ipsi_weights <- function(x, ...) {
  need <- c("trait", "direct", "path_weight", "pc_contrib", "weight")
  if (!all(need %in% names(x)) || is.null(attr(x, "n_pc"))) {
    ## a subset of the object: print it as a plain data frame
    print(as.data.frame(unclass(x)), ...)
    return(invisible(x))
  }
  k <- attr(x, "n_pc")
  cat("Integrated trait weights (target: ", attr(x, "target"), ")\n", sep = "")
  cat(strrep("-", 66), "\n", sep = "")
  print(format(as.data.frame(unclass(x))[, c("trait", "direct", "path_weight",
                                             "pc_contrib", "weight")],
               digits = 3), row.names = FALSE)
  cat(strrep("-", 66), "\n", sep = "")
  cat(sprintf("regression R2 = %.3f   residual effect = %.3f\n",
              attr(x, "r2"), attr(x, "residual")))
  cat(sprintf("components retained = %d   variance explained = %.1f%%  (PC1 alone %.1f%%)\n",
              k, 100 * attr(x, "pc_var"), 100 * attr(x, "pc1_var")))
  invisible(x)
}
