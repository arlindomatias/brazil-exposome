# Replication of the spatial ExWAS within one region (Snakemake script, R-INLA; analysis 2 adapted from Patel et al.,
# Nat Med 2026: each region's municipalities are an independent sample).
#
# Same model as exwas_bym2.R (Poisson, offset expected deaths, `exwas.adjust`, BYM2 on the neighbour graph, PC priors of
# config `bym2`), fitted only to the municipalities of one IBGE region (data/uf_regions.tsv). Exposures are transformed
# and z-scored on the NATIONAL complete-case set (same scale in every region, so RRs per national SD are comparable
# with each other and with the national model). The neighbour graph is restricted to the region; a municipality left
# without neighbours (all of them in another region) is linked to the nearest municipality of the region (centroid,
# data/municipality_coordinates.tsv). An exposure with no variation inside the region gets no estimate.
# Output data/bym2_region/{region}_{slug}.tsv: region, site, exposure (".null" = null model), n, deaths, rr, rr_lo, rr_hi
# (posterior median and 95% credible interval of exp(b)), log_rr_sd (posterior SD of b), prob_positive, sigma, phi,
# within-region SD of the exposure (national SD units), cpu seconds.
log <- file(snakemake@log[[1]], open = "wt")
sink(log); sink(log, type = "message")
suppressPackageStartupMessages(library(INLA))
cfg <- snakemake@config
bcfg <- cfg$bym2
site <- snakemake@params$site
region <- snakemake@params$region
inla.setOption(num.threads = as.character(snakemake@threads))

oe <- read.delim(snakemake@input$observed, colClasses = c(mun = "character"))
mat <- read.delim(snakemake@input$matrix, colClasses = c(mun = "character", uf = "character"))
vars <- read.delim(snakemake@input$variables)
edges <- read.delim(snakemake@input$graph, colClasses = c(mun = "character", neighbour = "character"))
regions <- read.delim(snakemake@input$regions, colClasses = c(uf = "character"))
coords <- read.delim(snakemake@input$coordinates, colClasses = c(mun = "character"))
adjust <- unlist(cfg$exwas$adjust)
exposures <- setdiff(vars$variable, adjust)
mat <- mat[complete.cases(mat[, c(exposures, adjust)]), ]
for (v in intersect(unlist(cfg$exwas$log_variables), c(exposures, adjust))) mat[[v]] <- log1p(mat[[v]])
for (v in c(exposures, adjust)) mat[[v]] <- (mat[[v]] - mean(mat[[v]])) / sd(mat[[v]])   # national z-scores
mat$region <- regions$region[match(mat$uf, regions$uf)]
d <- merge(mat[mat$region == region, ], oe[oe$site == site, c("mun", "observed", "expected")], by = "mun")
d$idx <- seq_len(nrow(d))

e <- edges[edges$mun %in% d$mun & edges$neighbour %in% d$mun, c("mun", "neighbour")]
deg <- table(factor(e$mun, levels = d$mun))
xy <- coords[match(d$mun, coords$mun), c("lon", "lat")]
xy$lon <- xy$lon * cos(xy$lat * pi / 180)
for (m in names(deg)[deg == 0]) {
  k <- match(m, d$mun)
  dist <- (xy$lon - xy$lon[k])^2 + (xy$lat - xy$lat[k])^2
  dist[k] <- Inf
  j <- which.min(dist)
  e <- rbind(e, data.frame(mun = c(m, d$mun[j]), neighbour = c(d$mun[j], m)))
  cat(sprintf("isolated %s linked to %s\n", m, d$mun[j]))
}
A <- Matrix::sparseMatrix(i = match(e$mun, d$mun), j = match(e$neighbour, d$mun), x = 1, dims = c(nrow(d), nrow(d)))
A <- (A > 0) * 1
g <- inla.read.graph(A)

hyper <- list(prec = list(prior = "pc.prec", param = c(bcfg$sigma_u, bcfg$sigma_alpha)),
              phi = list(prior = "pc", param = c(bcfg$phi_u, bcfg$phi_alpha)))
fit <- function(terms) {
  f <- as.formula(paste("observed ~", paste(c(terms, adjust), collapse = " + "),
                        "+ f(idx, model = 'bym2', graph = g, scale.model = TRUE, constr = TRUE, hyper = hyper)"))
  inla(f, family = "poisson", data = d, E = expected,
       control.inla = list(strategy = bcfg$strategy, int.strategy = bcfg$int_strategy))
}
row <- function(name, r, sd_within = NA) {
  hp <- r$summary.hyperpar
  b <- if (name == ".null") NULL else r$marginals.fixed[[name]]
  q <- if (is.null(b)) rep(NA, 3) else inla.qmarginal(c(0.5, 0.025, 0.975), b)
  data.frame(region = region, site = site, exposure = name, n = nrow(d), deaths = sum(d$observed),
             rr = exp(q[1]), rr_lo = exp(q[2]), rr_hi = exp(q[3]),
             log_rr_sd = if (is.null(b)) NA else r$summary.fixed[name, "sd"],
             prob_positive = if (is.null(b)) NA else 1 - inla.pmarginal(0, b),
             sigma = 1 / sqrt(hp["Precision for idx", "0.5quant"]), phi = hp["Phi for idx", "0.5quant"],
             sd_within = sd_within, cpu_s = as.numeric(r$cpu.used["Total"]))
}
out <- list(row(".null", fit(character(0))))
cat(sprintf("%s, %s: %d municipalities, %d deaths, %d components; null %.0f s, phi %.2f\n", region, site, nrow(d),
            sum(d$observed), g$cc$n, out[[1]]$cpu_s, out[[1]]$phi))
for (v in exposures) {
  s <- sd(d[[v]])
  if (!is.finite(s) || s < 1e-8) {
    out[[length(out) + 1]] <- data.frame(region = region, site = site, exposure = v, n = nrow(d),
      deaths = sum(d$observed), rr = NA, rr_lo = NA, rr_hi = NA, log_rr_sd = NA, prob_positive = NA, sigma = NA,
      phi = NA, sd_within = s, cpu_s = 0)
    cat(sprintf("  %s: no variation in the region\n", v))
    next
  }
  out[[length(out) + 1]] <- row(v, fit(v), s)
}
write.table(do.call(rbind, out), snakemake@output[[1]], sep = "\t", quote = FALSE, row.names = FALSE)
