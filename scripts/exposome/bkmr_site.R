# Bayesian kernel machine regression (BKMR; Bobb et al. 2015, Biostatistics 16:493) of one cancer site on the
# municipal deprivation mixture (Snakemake script, R package bkmr 0.2.2).
#
# Outcome (Gaussian, as BKMR needs): y = log((O + 0.5) / (E + 0.5)), the log standardised mortality ratio of
# 2015-2024 (O observed, E expected deaths, indirect age-sex standardisation). Municipalities with E below
# config `bkmr.min_expected` are left out: their log SMR is mostly Poisson noise and BKMR has no weights.
# Mixture h(): the exposures of the quantile g-computation (config `mixture.domains`), oriented like it (those
# in `mixture.reverse` negated, so higher = more deprived), log(1 + x) for `exwas.log_variables`, z-scores.
# Linear covariates: `exwas.adjust` + `mixture.covariates` (z-scores) + state dummies.
# Hierarchical variable selection with the domains as groups (correlated exposures compete within a domain).
# Gaussian predictive process with `bkmr.knots` knots (fields::cover.design on a random subset of
# `bkmr.knot_candidates` municipalities), `bkmr.iterations` MCMC iterations, first half dropped as burn-in,
# thinned by `bkmr.thin`.
#
# Outputs (tables per site, collected by bkmr_collect.py): pips, overall (h at each quantile of all exposures vs
# all at the median), singvar (change of one exposure from P25 to P75, others at P25/P50/P75), univar
# (exposure-response curve of each exposure, others at the median), trace (sigma^2 and the group PIP running
# mean, for convergence), info (n, knots, runtime).
log <- file(snakemake@log[[1]], open = "wt")
sink(log); sink(log, type = "message")
suppressPackageStartupMessages({ library(bkmr); library(fields) })

cfg <- snakemake@config
bcfg <- cfg$bkmr
site <- snakemake@params$site
set.seed(as.integer(bcfg$seed))

oe <- read.delim(snakemake@input$observed, colClasses = c(mun = "character"))
mat <- read.delim(snakemake@input$matrix, colClasses = c(mun = "character", uf = "character"))
vars <- read.delim(snakemake@input$variables)
mix <- vars$variable[vars$domain %in% unlist(cfg$mixture$domains)]
covs <- c(unlist(cfg$exwas$adjust), unlist(cfg$mixture$covariates))

d <- merge(oe[oe$site == site, ], mat, by = "mun")
d <- d[complete.cases(d[, c(mix, covs)]), ]
n_all <- nrow(d)
d <- d[d$expected >= as.numeric(bcfg$min_expected), ]
y <- log((d$observed + 0.5) / (d$expected + 0.5))

zs <- function(x) (x - mean(x)) / sd(x)
Z <- sapply(mix, function(v) {
  x <- d[[v]]
  if (v %in% unlist(cfg$exwas$log_variables)) x <- log1p(x)
  if (v %in% unlist(cfg$mixture$reverse)) x <- -x
  zs(x)
})
X <- sapply(covs, function(v) zs(d[[v]]))
uf <- factor(d$uf)
X <- cbind(X, model.matrix(~ uf)[, -1, drop = FALSE])
groups <- as.integer(factor(vars$domain[match(mix, vars$variable)], levels = unlist(cfg$mixture$domains)))

cand <- Z[sample(nrow(Z), min(nrow(Z), as.integer(bcfg$knot_candidates))), ]
knots <- fields::cover.design(cand, nd = as.integer(bcfg$knots))$design
cat(sprintf("%s: %d of %d municipalities with E >= %s; %d exposures in %d groups; %d covariates; %d knots\n",
            site, nrow(d), n_all, bcfg$min_expected, ncol(Z), max(groups), ncol(X), nrow(knots)))

t0 <- Sys.time()
fit <- kmbayes(y = y, Z = Z, X = X, iter = as.integer(bcfg$iterations), varsel = TRUE, groups = groups,
               knots = knots, verbose = FALSE)
runtime <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
cat(sprintf("MCMC %.1f min\n", runtime))

iter <- as.integer(bcfg$iterations)
sel <- seq(iter / 2 + 1, iter, by = as.integer(bcfg$thin))
pips <- ExtractPIPs(fit, sel = sel)
pips$domain <- unlist(cfg$mixture$domains)[pips$group]
qs <- seq(0.1, 0.9, by = 0.05)
overall <- OverallRiskSummaries(fit, y = y, Z = Z, X = X, qs = qs, q.fixed = 0.5, method = "approx", sel = sel)
singvar <- SingVarRiskSummaries(fit, y = y, Z = Z, X = X, qs.diff = c(0.25, 0.75), q.fixed = c(0.25, 0.5, 0.75),
                                method = "approx", sel = sel)
univar <- PredictorResponseUnivar(fit, y = y, Z = Z, X = X, ngrid = as.integer(bcfg$grid), q.fixed = 0.5,
                                  method = "approx", sel = sel)
trace <- data.frame(iteration = seq_len(iter), sigsq_eps = fit$sigsq.eps,
                    sapply(seq_len(max(groups)), function(g) cumsum(rowSums(fit$delta[, groups == g, drop = FALSE]) > 0) /
                             seq_len(iter)))
names(trace)[-(1:2)] <- paste0("pip_running_", unlist(cfg$mixture$domains)[seq_len(max(groups))])

add <- function(df) cbind(site = site, as.data.frame(df))
write.table(add(pips), snakemake@output$pips, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(add(overall), snakemake@output$overall, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(add(singvar), snakemake@output$singvar, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(add(univar), snakemake@output$univar, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(add(trace[seq(1, iter, by = 10), ]), snakemake@output$trace, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(add(data.frame(n = nrow(d), n_all = n_all, min_expected = bcfg$min_expected, knots = nrow(knots),
                           iterations = iter, kept = length(sel), runtime_min = runtime,
                           sd_y = sd(y), sigsq_eps = mean(fit$sigsq.eps[sel]))),
            snakemake@output$info, sep = "\t", quote = FALSE, row.names = FALSE)
