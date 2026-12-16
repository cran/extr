# $Id: $
# Copyright (c) 2026 Hiroshi Hakoyama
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
# Gauss-Legendre nodes and weights on [0,1]. Computed once at load time.
.gl48 <- local({
  i <- 1:47
  jacobi <- matrix(0, 48, 48)
  jacobi[cbind(i, i + 1L)] <- i / sqrt(4 * i^2 - 1)
  e <- eigen(jacobi + t(jacobi), symmetric = TRUE)
  list(u = (e$values + 1) / 2, w = e$vectors[1, ]^2)
})

# x = observed t, df = q - 1. Return the two noncentrality limits.
nct_limits <- function(x, df, alpha = 0.05) {
  p <- alpha / 2
  if (x == 0) return(c(1, -1) * stats::qnorm(p))
  b <- abs(x) / sqrt(df)
  # Both quantiles of b * chi(df) + N(0,1) lie in this bracket.
  z <- -stats::qnorm(p / 2)
  lo <- b * sqrt(stats::qchisq(p / 2, df)) - z
  hi <- b * sqrt(stats::qchisq(p / 2, df, lower.tail = FALSE)) + z

  eps <- p * 1e-14
  left <- sqrt(stats::qchisq(eps, df))
  right <- sqrt(stats::qchisq(eps, df, lower.tail = FALSE))
  weight <- function(r) .gl48$w * 2 * r * stats::dchisq(r^2, df)
  if (b <= 1) {
    # Both roots can use the same chi-density weights.
    r <- left + (right - left) * .gl48$u
    w <- (right - left) * weight(r)
    tail_prob <- function(d, lower) {
      sum(w * stats::pnorm(b * r - d, lower.tail = lower))
    }
  } else {
    # Resolve the narrow normal transition. Beyond it the normal
    # factor is within eps of zero or one. Add the relevant chi tail.
    h <- -stats::qnorm(eps)
    tail_prob <- function(d, lower) {
      a <- max(left, (d - h) / b)
      u <- min(right, (d + h) / b)
      outside <- if (lower) {
        stats::pchisq(u^2, df, lower.tail = FALSE)
      } else {
        stats::pchisq(a^2, df)
      }
      r <- a + (u - a) * .gl48$u
      outside + (u - a) *
        sum(weight(r) * stats::pnorm(b * r - d, lower.tail = lower))
    }
  }
  solve_tail <- function(lower) {
    stats::uniroot(function(d) tail_prob(d, lower) - p, c(lo, hi),
                   tol = 1e-12, check.conv = TRUE)$root
  }
  limits <- c(solve_tail(FALSE), solve_tail(TRUE))
  if (x < 0) -rev(limits) else limits
}
