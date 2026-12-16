# $Id: $
# Copyright (c) 2013-2025 Hiroshi Hakoyama
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are
# met:
#
#     Redistributions of source code must retain the above copyright
#     notice, this list of conditions and the following disclaimer.
#
#     Redistributions in binary form must reproduce the above copyright
#     notice, this list of conditions and the following disclaimer in
#     the documentation and/or other materials provided with the
#     distribution.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
# "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
# LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
# A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
# HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
# SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
# LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
# DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
# THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
# (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
# OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
#' @title Confidence Intervals for Extinction Probability (w–z, DI model)
#'
#' @description
#' Computes confidence intervals (CIs) for extinction probability in a
#' density-independent (drifted Wiener) model using the w–z method, and
#' provides a formatter for display-ready CI strings.
#'
#' @param mu Numeric. Estimated growth rate \eqn{\hat{\mu}}.
#' @param xd Numeric. Log-distance to threshold \eqn{x_d=\log(n_q/n_e)}.
#' @param s Numeric. Estimated environmental variance \eqn{\hat{\sigma}^2}.
#' @param th Numeric. Time horizon \eqn{t^{\ast}} for evaluation.
#' @param tq Numeric. Observation span \eqn{t_q} (first to last time).
#' @param qq Integer. Number of intervals \eqn{q} (sample size minus 1).
#' @param alpha Numeric. Significance level \eqn{\alpha}\,=\,1\,-\,CL.
#' @param prob_fun Function. One of \code{ext_prob_di},
#'   \code{log_ext_prob_di}, \code{log_ext_comp_di}.
#' @param x An \code{ext_di} object with stored confidence limits and
#'   display modes, used only by \code{ci_wz_format_di}.
#' @param digits Integer. Significant digits for formatting (used only by
#'   \code{ci_wz_format_di}).
#'
#' @details
#' The w–z method derives CIs by inverting noncentral-\eqn{t}
#' distributions for the transformed statistics \eqn{w} and \eqn{z},
#' then combining them to form bounds on \eqn{G(w,z)}.
#'
#' The marginal limits are obtained by numerical inversion using
#' 48-point Gauss-Legendre quadrature for the noncentral-\eqn{t} tails.
#'
#' The CI for \eqn{G(w,z)} is then approximated by
#' \deqn{
#'   \bigl( G(\overline{w},\,\underline{z}),\;
#'          G(\underline{w},\,\overline{z}) \bigr),
#' }
#' where \eqn{\overline{w}}, \eqn{\underline{w}},
#' \eqn{\overline{z}}, and \eqn{\underline{z}} are the upper and lower
#' confidence limits for \eqn{w} and \eqn{z}, respectively.
#' If \eqn{G} fails to decrease along the diagonal from the upper left
#' to the lower right, use the range over the rectangle restricted to
#' \eqn{w+z>0}. Its minimum is at the upper right and its maximum is at
#' the lower left. If the lower left lies on or outside the boundary,
#' the upper limit is the limiting value 1. Coverage is approximate.
#'
#' The argument \code{prob_fun} selects which probability is evaluated:
#' \itemize{
#'   \item \code{ext_prob_di}, \code{log_ext_prob_di}:
#'     CIs for \eqn{G(w,z)} and \eqn{\log G(w,z)};
#'     returned as (lower, upper).
#'   \item \code{log_ext_comp_di}:
#'     CIs for \eqn{\log Q(w,z)= \log (1-G(w,z))};
#'     returned as (lower, upper).
#' }
#'
#' @return
#' For \code{confidence_interval_wz_di}: numeric vector \code{c(lower, upper)}
#' on the chosen scale (natural log if \code{log_*}).\cr
#' For \code{ci_wz_format_di}: named character vector \code{c(lower, upper)}
#' with values preformatted for display.
#'
#' @author Hiroshi Hakoyama, \email{hiroshi.hakoyama@gmail.com}
#'
#' @importFrom stats uniroot
#'
#' @keywords internal
#'
#' @name wz_ci_di
#' @aliases confidence_interval_wz_di ci_wz_format_di
NULL

#' @rdname wz_ci_di
confidence_interval_wz_di <- function(mu, xd, s, th, tq, qq, alpha,
                                      prob_fun = ext_prob_di) {
  limits <- wz_limits_di(mu, xd, s, th, tq, qq, alpha)
  ci_from_limits_di(limits, prob_fun)
}

wz_limits_di <- function(mu, xd, s, th, tq, qq, alpha) {
  den1 <- sqrt(s * th)
  w_est <- (mu * th + xd) / den1
  z_est <- (- mu * th + xd) / den1
  df <- qq - 1
  const1 <- sqrt((qq - 1) * tq / (qq * th))
  const2 <- sqrt(tq / th)
  w <- nct_limits(const1 * w_est, df, alpha) / const2
  z <- nct_limits(const1 * z_est, df, alpha) / const2

  # Test the derivative at the lower right of the w-z diagonal.
  m <- (z[2L] - z[1L]) / (w[2L] - w[1L])
  four <- m > 1 && (m - 1) * normal_excess_di(z[1L]) > w[2L] + z[1L]
  list(w = w, z = z, four = four,
       boundary = four && w[1L] + z[1L] <= 0)
}

# phi(z) / Phi(-z) - z. Avoid subtracting two large, nearly equal terms.
normal_excess_di <- function(z) {
  if (z <= 10) {
    return(exp(dnorm(z, log = TRUE) - pnorm(-z, log.p = TRUE)) - z)
  }
  e <- 0
  for (k in 18:1) e <- k / (z + e)
  e
}

ci_from_limits_di <- function(limits, prob_fun) {
  w <- limits$w
  z <- if (limits$four) rev(limits$z) else limits$z
  log_q <- identical(prob_fun, log_ext_comp_di)

  # Pair (w_U, w_L) with (z_L, z_U) or, for the rectangle, (z_U, z_L).
  lo <- prob_fun(w[2L], z[1L])
  if (limits$boundary) {
    # At w + z = 0 the limiting values are G = 1, log G = 0, log Q = -Inf.
    if (log_q) return(c(-Inf, lo))
    hi <- if (identical(prob_fun, log_ext_prob_di)) 0 else 1
  } else {
    hi <- prob_fun(w[1L], z[2L])
  }
  if (log_q) c(hi, lo) else c(lo, hi)
}

#' @rdname wz_ci_di
ci_wz_format_di <- function(x, digits = 5L) {
  ci_linear_g <- x$ci_linear_g
  ci_log_g <- x$ci_log_g
  ci_log_q <- x$ci_log_q
  repr_lower <- x$repr_lower
  repr_upper <- x$repr_upper

  digits <- as.integer(digits)

  lower_str <- format_by_mode(
    mode = repr_lower, kind = "lower",
    linear_g = NA_real_, log_g = NA_real_, log_q = NA_real_,
    ci_linear_g = ci_linear_g, ci_log_g = ci_log_g,
    ci_log_q = ci_log_q, digits = digits
  )
  if (repr_upper == "linear_G" && ci_linear_g[[2L]] == 1) {
    return(c(lower = lower_str, upper = "1"))
  }
  upper_str <- format_by_mode(
    mode = repr_upper, kind = "upper",
    linear_g = NA_real_, log_g = NA_real_, log_q = NA_real_,
    ci_linear_g = ci_linear_g, ci_log_g = ci_log_g,
    ci_log_q = ci_log_q, digits = digits
  )

  c(lower = lower_str, upper = upper_str)
}
