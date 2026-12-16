library(extr)

# Fixed noncentrality limits from high-precision calculations.
nct <- extr:::nct_limits
close_to <- function(x, y) isTRUE(all.equal(x, y, tolerance = 1e-11))
stopifnot(close_to(nct(0, 2), qnorm(c(0.025, 0.975))),
          close_to(nct(3, 62), c(0.959140376449654, 5.01827322225539)),
          close_to(nct(1e4, 62), c(8242.88356376653, 11753.7740044061)),
          identical(nct(-38, 62), -rev(nct(38, 62))))

d <- data.frame(t = c(0, 20, 40, 60), n = c(200, 190, 120, 100))

# Reversed diagonal. The upper limit is exactly 1, even on printing.
x <- ext_di(d, ne = 99, th = 1)
printed <- capture.output(print(x, digits = 5))
stopifnot(close_to(x$linear_g, 0.8504608175408),
          close_to(x$ci_linear_g, c(0.672754857702071, 1)),
          identical(x$ci_log_g[2L], 0), identical(x$ci_log_q[1L], -Inf),
          close_to(exp(x$ci_log_g), x$ci_linear_g),
          close_to(exp(x$ci_log_q), 1 - rev(x$ci_linear_g)),
          identical(unclass(x), ext_di(d, ne = 99, th = 1, formatted = FALSE)),
          any(grepl("(0.67275, 1)", printed, fixed = TRUE)))

# A turning point can occur even with ordered diagonal endpoints.
g_fun <- extr:::ext_prob_di
limits <- extr:::wz_limits_di
ci <- extr:::ci_from_limits_di
y <- ext_di(d, ne = 99, th = 2.5)
r <- with(y, limits(Growth.rate, xd, Variance, th, tq, qq, alpha))
stopifnot(g_fun(r$w[2], r$z[1]) < g_fun(r$w[1], r$z[2]), r$four, r$boundary,
          identical(y$ci_linear_g, c(g_fun(r$w[2], r$z[2]), 1)))

# All four vertices are admissible. Compute the extrema independently.
r <- limits(-0.03, 0.04, 0.04^2, 1, 60, 3, 0.05)
vertices <- outer(r$w, r$z, Vectorize(g_fun))
stopifnot(r$four, !r$boundary, identical(ci(r, g_fun), range(vertices)),
          close_to(ci(r, extr:::log_ext_prob_di), log(range(vertices))),
          close_to(ci(r, extr:::log_ext_comp_di), log1p(-rev(range(vertices)))))

# Decreasing diagonal. Keep the original pair on all scales.
r <- limits(0, 3, 0.1, 20, 20, 20, 0.05)
g <- c(g_fun(r$w[2], r$z[1]), g_fun(r$w[1], r$z[2]))
stopifnot(!r$four, !r$boundary, identical(ci(r, g_fun), g),
          close_to(ci(r, extr:::log_ext_prob_di), log(g)),
          close_to(ci(r, extr:::log_ext_comp_di), log1p(-rev(g))))

# Changing stored values changes only the display. Input parameters stay fixed.
x$linear_g <- 0.12345
x$ci_linear_g <- c(0.11111, 0.22222)
x$repr_point <- x$repr_lower <- x$repr_upper <- "linear_G"
txt <- capture.output(ret <- withVisible(print(x, digits = 5)))
stopifnot(!ret$visible, identical(ret$value, x),
          any(grepl("0.12345", txt, fixed = TRUE)),
          any(grepl("(0.11111, 0.22222)", txt, fixed = TRUE)))
