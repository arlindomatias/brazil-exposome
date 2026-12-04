# Spatial ExWAS of one cancer site with BYM2 models (R-INLA; Riebler et al. 2016) (Snakemake script).
#
# Same data and exposures as exwas.py (complete cases of results/exposome_matrix.tsv; `exwas.log_variables` log(1 + x);
# z-scores; adjustment `exwas.adjust`), but instead of state fixed effects + clustered SEs the residual spatial structure
# is modelled: O_i ~ Poisson(E_i exp(eta_i)), eta_i = a + b * exposure + adjustment + BYM2_i (structured ICAR on the
# municipality graph data/municipality_neighbours.tsv + unstructured noise, scaled; phi = share of the BYM2 variance
# that is spatially structured). PC priors (config `bym2`): P(sigma > u) = alpha, P(phi < u) = alpha.
# One null model (adjustment only) and one model per exposure. Output per site: data/bym2/{slug}.tsv with site,
# exposure (".null" for the null model), rr per SD (posterior median of exp(b)) and 95% credible interval,
# prob_positive = P(b > 0), sigma (BYM2 SD, posterior median), phi (posterior median), dic, waic, cpu seconds.
log <- file(snakemake@log[[1]], open = "wt")
sink(log); sink(log, type = "message")
suppressPackageStartupMessages(library(INLA))
cfg <- snakemake@config
bcfg <- cfg$bym2
site <- snakemake@params$site
inla.setOption(num.threads = as.character(bcfg$threads))

oe <- read.delim(snakemake@input$observed, colClasses = c(mun = "character"))
mat <- read.delim(snakemake@input$matrix, colClasses = c(mun = "character", uf = "character"))
vars <- read.delim(snakemake@input$variables)
edges <- read.delim(snakemake@input$graph, colClasses = c(mun = "character", neighbour = "character"))
adjust <- unlist(cfg$exwas$adjust)
exposures <- setdiff(vars$variable, adjust)
mat <- mat[complete.cases(mat[, c(exposures, adjust)]), ]
d <- merge(mat, oe[oe$site == site, c("mun", "observed", "expected")], by = "mun")
for (v in intersect(unlist(cfg$exwas$log_variables), c(exposures, adjust))) d[[v]] <- log1p(d[[v]])
for (v in c(exposures, adjust)) d[[v]] <- (d[[v]] - mean(d[[v]])) / sd(d[[v]])
d$idx <- seq_len(nrow(d))

# graph restricted to the municipalities in the data (must stay connected without isolated nodes)
e <- edges[edges$mun %in% d$mun & edges$neighbour %in% d$mun, ]
i <- match(e$mun, d$mun); j <- match(e$neighbour, d$mun)
A <- Matrix::sparseMatrix(i = i, j = j, x = 1, dims = c(nrow(d), nrow(d)))
if (any(Matrix::rowSums(A) == 0)) stop("isolated municipalities in the graph: ", paste(d$mun[Matrix::rowSums(A) == 0], collapse = ", "))
g <- inla.read.graph(A)

hyper <- list(prec = list(prior = "pc.prec", param = c(bcfg$sigma_u, bcfg$sigma_alpha)),
              phi = list(prior = "pc", param = c(bcfg$phi_u, bcfg$phi_alpha)))
fit <- function(terms) {
  f <- as.formula(paste("observed ~", paste(c(terms, adjust), collapse = " + "),
                        "+ f(idx, model = 'bym2', graph = g, scale.model = TRUE, constr = TRUE, hyper = hyper)"))
  inla(f, family = "poisson", data = d, E = expected,
       control.compute = list(dic = TRUE, waic = TRUE, config = FALSE),
       control.inla = list(strategy = bcfg$strategy, int.strategy = bcfg$int_strategy))
}
row <- function(name, r) {
  hp <- r$summary.hyperpar
  b <- if (name == ".null") NULL else r$marginals.fixed[[name]]
  q <- if (is.null(b)) rep(NA, 3) else inla.qmarginal(c(0.5, 0.025, 0.975), b)
  data.frame(site = site, exposure = name, n = nrow(d), deaths = sum(d$observed),
             rr = exp(q[1]), rr_lo = exp(q[2]), rr_hi = exp(q[3]),
             prob_positive = if (is.null(b)) NA else 1 - inla.pmarginal(0, b),
             sigma = 1 / sqrt(hp["Precision for idx", "0.5quant"]), phi = hp["Phi for idx", "0.5quant"],
             dic = r$dic$dic, waic = r$waic$waic, cpu_s = as.numeric(r$cpu.used["Total"]))
}
out <- list(row(".null", fit(character(0))))
cat(sprintf("%s: %d municipalities, %d deaths; null model %.0f s, sigma %.3f, phi %.2f\n", site, nrow(d),
            sum(d$observed), out[[1]]$cpu_s, out[[1]]$sigma, out[[1]]$phi))
for (v in exposures) {
  out[[length(out) + 1]] <- row(v, fit(v))
  o <- out[[length(out)]]
  cat(sprintf("  %s: RR %.3f (%.3f-%.3f), %.0f s\n", v, o$rr, o$rr_lo, o$rr_hi, o$cpu_s))
}
write.table(do.call(rbind, out), snakemake@output[[1]], sep = "\t", quote = FALSE, row.names = FALSE)
