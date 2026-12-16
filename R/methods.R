#' @export
print.ipsi <- function(x, ...) {
  cat("Integrated Phenotypic Selection Index\n")
  cat(strrep("-", 60), "\n", sep = "")
  cat("genotypes : ", x$n, "\n", sep = "")
  cat("traits    : ", paste(x$traits, collapse = ", "), "\n", sep = "")
  cat("direction : ", paste(x$direction, collapse = ", "), "\n", sep = "")
  cat("target    : ", if (is.null(x$target)) "none (weights supplied)" else x$target,
      "\n", sep = "")
  if (!is.null(x$agreement))
    cat(sprintf("agreement with target: r = %.3f, rho = %.3f\n",
                x$agreement$pearson, x$agreement$spearman))
  cat(strrep("-", 60), "\n", sep = "")
  cat("Top 10 genotypes:\n")
  print(format(utils::head(x$scores[, setdiff(names(x$scores), ".row")], 10),
               digits = 4), row.names = FALSE)
  invisible(x)
}


#' Summarise a fitted index
#'
#' @param object An object of class \code{ipsi}.
#' @param ... Ignored.
#' @return Invisibly, a list with the weights and the agreement statistics.
#' @export
summary.ipsi <- function(object, ...) {
  cat("Integrated Phenotypic Selection Index\n\n")
  print(object$weights)
  if (!is.null(object$agreement)) {
    s <- summary(object$agreement$lm)
    cat("\nAgreement with ", object$target, "\n", sep = "")
    cat(strrep("-", 58), "\n", sep = "")
    cat(sprintf("Pearson r      = %.3f\n", object$agreement$pearson))
    cat(sprintf("Spearman rho   = %.3f\n", object$agreement$spearman))
    cat(sprintf("R2             = %.3f\n", s$r.squared))
    cat(sprintf("slope          = %.1f per unit index\n",
                stats::coef(object$agreement$lm)[2]))
    cat(sprintf("RMSE           = %.1f\n",
                sqrt(mean(stats::residuals(object$agreement$lm)^2))))
    cat(sprintf("MAE            = %.1f\n",
                mean(abs(stats::residuals(object$agreement$lm)))))
  }
  invisible(list(weights = object$weights, agreement = object$agreement))
}


#' Plot a fitted index
#'
#' @param x An object of class \code{ipsi}.
#' @param which \code{"weights"} for the trait weight profile, \code{"fit"} for
#'   the index against the target trait, or \code{"both"}.
#' @param ... Passed to the underlying plotting calls.
#' @return Invisibly, \code{x}.
#' @export
plot.ipsi <- function(x, which = c("both", "weights", "fit"), ...) {

  which <- match.arg(which)
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op))

  has_fit <- !is.null(x$agreement)
  if (which == "both" && has_fit) graphics::par(mfrow = c(1, 2))

  if (which %in% c("both", "weights")) {
    w <- x$weights
    o <- order(w$weight)
    graphics::barplot(w$weight[o], names.arg = w$trait[o], horiz = TRUE,
                      las = 1, xlab = "Integrated weight",
                      col = "grey80", border = "grey30", ...)
    graphics::title("Trait weights")
  }

  if (which %in% c("both", "fit") && has_fit) {
    y <- x$scores[[x$target]]
    s <- x$scores$IPSI
    graphics::plot(s, y, pch = 16, col = grDevices::rgb(0, 0, 0, 0.5),
                   xlab = "IPSI score", ylab = x$target, ...)
    graphics::abline(stats::lm(y ~ s), lwd = 2)
    graphics::title(sprintf("r = %.3f", x$agreement$pearson))
  }

  invisible(x)
}


#' Regression diagnostics for the path model
#'
#' Tests the assumptions the path coefficients rely on and re-estimates them by
#' two procedures that do not depend on those assumptions.
#'
#' Path coefficients are standardized partial regression coefficients, so
#' inference on them assumes normal, homoscedastic residuals. This function
#' reports Shapiro-Wilk and Breusch-Pagan tests on the residuals, then
#' recomputes probabilities using heteroscedasticity-consistent (HC3) standard
#' errors and a percentile bootstrap. Agreement among the three indicates that
#' the reported coefficients are not artefacts of assumption failure.
#'
#' @param object An object of class \code{ipsi}.
#' @param B Bootstrap resamples. Default 5000.
#' @param seed Random seed for the bootstrap.
#'
#' @return A list with the assumption tests and a comparison table.
#' @export
ipsi_diagnose <- function(object, B = 5000, seed = 2024) {

  stopifnot(inherits(object, "ipsi"))
  fit <- attr(object$weights, "model")
  if (is.null(fit))
    stop("no fitted model stored; refit with `target` supplied")
  if (isFALSE(object$derived))
    message("weights were supplied, not derived from these data; ",
            "the diagnostics refer to the calibration model")

  r <- stats::residuals(fit)
  sw <- stats::shapiro.test(r)

  bp <- if (requireNamespace("lmtest", quietly = TRUE))
    lmtest::bptest(fit) else NULL
  hcp <- if (requireNamespace("sandwich", quietly = TRUE) &&
             requireNamespace("lmtest", quietly = TRUE)) {
    lmtest::coeftest(fit, vcov. = sandwich::vcovHC(fit, type = "HC3"))[, 4]
  } else NULL

  z <- stats::model.frame(fit)
  set.seed(seed)
  n <- nrow(z); tr <- object$traits
  bs <- matrix(NA_real_, B, length(tr), dimnames = list(NULL, tr))
  for (b in seq_len(B)) {
    i <- sample(n, n, replace = TRUE)
    bs[b, ] <- stats::coef(stats::lm(stats::formula(fit), data = z[i, ]))[tr]
  }
  ci <- apply(bs, 2, stats::quantile, probs = c(0.025, 0.975))

  tab <- data.frame(
    trait      = tr,
    beta       = stats::coef(fit)[tr],
    ols_p      = summary(fit)$coefficients[tr, 4],
    hc3_p      = if (is.null(hcp)) NA_real_ else hcp[tr],
    boot_lower = ci[1, tr],
    boot_upper = ci[2, tr],
    boot_excl0 = ci[1, tr] * ci[2, tr] > 0,
    row.names  = NULL)

  cat("Residual diagnostics\n")
  cat(strrep("-", 70), "\n", sep = "")
  cat(sprintf("Shapiro-Wilk  W = %.4f, P = %.4f\n", sw$statistic, sw$p.value))
  if (!is.null(bp))
    cat(sprintf("Breusch-Pagan LM = %.2f, P = %.4f\n", bp$statistic, bp$p.value))
  cat(strrep("-", 70), "\n", sep = "")
  print(format(tab, digits = 3), row.names = FALSE)

  invisible(list(shapiro = sw, bptest = bp, table = tab))
}
