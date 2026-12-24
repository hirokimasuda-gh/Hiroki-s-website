# Simulations behind the figures on lab-ja.html (R + yuima).
# Seeds are chosen so that the example paths are easy to read.
# Usage: Rscript lab-figures.R OUTPUT_DIR   (then: python3 lab-figures.py OUTPUT_DIR ../images)
suppressMessages(library(yuima))
out <- commandArgs(TRUE)[1]
save <- function(d, f) write.csv(d, file.path(out, paste0(f, ".csv")), row.names = FALSE)
path <- function(model, T, n, ...) {
  y <- simulate(model, sampling = setSampling(Terminal = T, n = n), ...)
  as.matrix(get.zoo.data(y)[[1]])[, 1]
}
grid <- function(T, n) seq(0, T, length.out = n + 1)

## 1. Plane: Brownian motion and isotropic stable process (Brownian motion with a stable clock)
set.seed(2)
n <- 6000
bm2 <- setModel(drift = c("0", "0"), diffusion = matrix(c("1", "0", "0", "1"), 2, 2),
                solve.variable = c("x1", "x2"))
y <- simulate(bm2, sampling = setSampling(Terminal = 1, n = n))
save(sapply(get.zoo.data(y), as.numeric), "plane-bm")
set.seed(80)
a <- 1.5
clock <- rstable(n, a / 2, 1, cos(pi * a / 4)^(2 / a) * (1 / n)^(2 / a), 0)
stopifnot(all(clock > 0))
save(apply(matrix(rnorm(2 * n), n) * sqrt(clock), 2, function(z) c(0, cumsum(z))), "plane-stable")

## 2. Random walks approaching Brownian motion
set.seed(7)
for (m in c(20, 200))
  save(data.frame(t = grid(1, m), x = c(0, cumsum(sample(c(-1, 1), m, TRUE))) / sqrt(m)), paste0("walk-", m))
wiener <- setModel(drift = "0", diffusion = "1", solve.variable = "x")
save(data.frame(t = grid(1, 3000), x = path(wiener, 1, 3000)), "walk-bm")

## 3. Three Levy processes
set.seed(11)
poisson <- setModel(drift = "0", jump.coeff = "1", measure.type = "CP", solve.variable = "x",
                    measure = list(intensity = "8", df = "dnorm(z, 0, 1)"))
stable <- setModel(drift = "0", jump.coeff = "1", measure.type = "code", solve.variable = "x",
                   measure = list(df = "rstable(z, 1.5, 0, 1, 0)"))
save(data.frame(t = grid(1, 3000), x = path(wiener, 1, 3000)), "levy-bm")
save(data.frame(t = grid(1, 3000), x = path(poisson, 1, 3000)), "levy-cp")
save(data.frame(t = grid(1, 3000), x = path(stable, 1, 3000)), "levy-stable")

## 4. Ornstein-Uhlenbeck processes from different starting points
start <- seq(-12, 12, by = 3)
ou <- setModel(drift = "-x", diffusion = "1.2", solve.variable = "x")
ouj <- setModel(drift = "-x", jump.coeff = "0.8", measure.type = "code", solve.variable = "x",
                measure = list(df = "rstable(z, 1.5, 0, 1, 0)"))
for (k in c("ou", "ouj")) {
  set.seed(c(ou = 5, ouj = 16)[[k]])
  save(data.frame(t = grid(8, 1200), sapply(start, function(x0) path(get(k), 8, 1200, xinit = x0))), k)
}

## 5. Quasi-maximum likelihood estimates of theta = 1 in dX = -theta X dt + dW
fit <- setModel(drift = "-theta*x", diffusion = "sigma", solve.variable = "x")
one <- function(T) {
  y <- simulate(fit, true.parameter = list(theta = 1, sigma = 1), xinit = rnorm(1, 0, sqrt(1 / 2)),
                sampling = setSampling(Terminal = T, n = T * 50))
  coef(qmle(y, start = list(theta = 1, sigma = 1), lower = list(theta = 0.001, sigma = 0.1),
            upper = list(theta = 10, sigma = 10), method = "L-BFGS-B"))[["theta"]]
}
RNGkind("L'Ecuyer-CMRG"); set.seed(1)
est <- lapply(c(25, 100, 400), function(T)
  data.frame(T = T, theta = unlist(parallel::mclapply(1:500, function(i) one(T), mc.cores = 4))))
save(do.call(rbind, est), "qmle")
