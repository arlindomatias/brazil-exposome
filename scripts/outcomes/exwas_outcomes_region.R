# Outcome ExWAS within one IBGE region, BYM2 (Snakemake script, R-INLA).
#
# Model: observed ~ Poisson(E * exp(eta)), eta = intercept + exposure + adjusters + BYM2 (scaled, PC priors of config
# `outcomes.region`) on the neighbour graph restricted to the region (data/municipality_neighbours.tsv; a municipality
# left without neighbours inside the region is linked to the nearest one of the region by centroid). No state fixed
# effects: the spatial effect absorbs the smooth regional pattern. One exposure at a time, exposome years of config
# `outcomes.exwas.exposome_years`, two versions:
#   base   = the outcome's `adjust` columns (adj_*: % ill-defined causes for deaths, age structure for the census);
#   access = base + the health-care access adjusters (acc_*: config `outcomes.region.access`); the exposures of
#            `skip_in_access` (the access group itself) are not fitted in this version.
# Variables come from data/outcome_region/design.tsv (national z-scores, scripts/outcomes/outcome_region_design.py).
# A municipality without the exposure gets a missing response (left out of the likelihood, graph unchanged).
# Output data/outcome_region/{region}_{outcome}.tsv: region, outcome, year, version, exposure (".null" = null model),
# n, cases, rr, rr_lo, rr_hi (posterior median and 95% credible interval of exp(b)), log_rr_sd, sigma, phi,
# sd_within (SD of the exposure inside the region, national SD units), cpu_s.
log <- file(snakemake@log[[1]], open = "wt")
sink(log); sink(log, type = "message")
suppressPackageStartupMessages(library(INLA))
cfg <- snakemake@config$outcomes
rcfg <- cfg$region
region <- gsub("_", " ", snakemake@wildcards$region)
outcome <- snakemake@wildcards$outcome
inla.setOption(num.threads = as.character(snakemake@threads))

design <- read.delim(snakemake@input$design, colClasses = c(mun = "character"), check.names = FALSE)
oe <- read.delim(snakemake@input$observed_expected, colClasses = c(mun = "character"))
edges <- read.delim(snakemake@input$graph, colClasses = c(mun = "character", neighbour = "character"))
coords <- read.delim(snakemake@input$coordinates, colClasses = c(mun = "character"))
oe <- oe[oe$outcome == outcome, c("mun", "observed", "expected")]
adj_cols <- paste0("adj_", unlist(cfg$definitions[[outcome]]$adjust))
acc_cols <- paste0("acc_", unlist(rcfg$access))
skip <- unlist(rcfg$skip_in_access)
muns <- design$mun[design$year == design$year[1] & design$region == region]
muns <- muns[muns %in% oe$mun[oe$expected > 0 & !is.na(oe$observed)]]
base <- design[design$year == design$year[1], ]
base <- base[match(muns, base$mun), ]
keep <- stats::complete.cases(base[, c(adj_cols, acc_cols)])
if (any(!keep)) cat(sprintf("%d municipalities without adjusters dropped\n", sum(!keep)))
muns <- muns[keep]
o <- oe[match(muns, oe$mun), ]

# neighbour graph of the region
e <- edges[edges$mun %in% muns & edges$neighbour %in% muns, c("mun", "neighbour")]
deg <- table(factor(e$mun, levels = muns))
xy <- coords[match(muns, coords$mun), c("lon", "lat")]
xy$lon <- xy$lon * cos(xy$lat * pi / 180)
for (m in names(deg)[deg == 0]) {
  k <- match(m, muns)
  dist <- (xy$lon - xy$lon[k])^2 + (xy$lat - xy$lat[k])^2
  dist[k] <- Inf
  j <- which.min(dist)
  e <- rbind(e, data.frame(mun = c(m, muns[j]), neighbour = c(muns[j], m)))
  cat(sprintf("isolated %s linked to %s\n", m, muns[j]))
}
A <- Matrix::sparseMatrix(i = match(e$mun, muns), j = match(e$neighbour, muns), x = 1,
                          dims = c(length(muns), length(muns)))
g <- inla.read.graph((A > 0) * 1)
hyper <- list(prec = list(prior = "pc.prec", param = c(rcfg$sigma_u, rcfg$sigma_alpha)),
              phi = list(prior = "pc", param = c(rcfg$phi_u, rcfg$phi_alpha)))

fit <- function(d, terms) {
  f <- as.formula(paste("observed ~", paste(c("1", terms), collapse = " + "),
                        "+ f(idx, model = 'bym2', graph = g, scale.model = TRUE, constr = TRUE, hyper = hyper)"))
  inla(f, family = "poisson", data = d, E = d$expected)
}
row <- function(d, year, version, name, r, sd_within = NA) {
  hp <- r$summary.hyperpar
  b <- if (name == ".null") NULL else r$marginals.fixed[["x"]]
  q <- if (is.null(b)) rep(NA, 3) else inla.qmarginal(c(0.5, 0.025, 0.975), b)
  data.frame(region = region, outcome = outcome, year = year, version = version, exposure = name,
             n = sum(!is.na(d$observed)), cases = sum(d$observed, na.rm = TRUE),
             rr = exp(q[1]), rr_lo = exp(q[2]), rr_hi = exp(q[3]),
             log_rr_sd = if (is.null(b)) NA else r$summary.fixed["x", "sd"],
             sigma = 1 / sqrt(hp["Precision for idx", "0.5quant"]), phi = hp["Phi for idx", "0.5quant"],
             sd_within = sd_within, cpu_s = as.numeric(r$cpu.used["Total"]))
}

versions <- list(base = adj_cols, access = c(adj_cols, acc_cols))
out <- list()
d0 <- data.frame(idx = seq_along(muns), observed = o$observed, expected = o$expected, base[keep, c(adj_cols, acc_cols)])
for (v in names(versions)) {
  r <- fit(d0, versions[[v]])
  out[[length(out) + 1]] <- row(d0, NA, v, ".null", r)
  cat(sprintf("%s, %s, %s: %d municipalities, %.0f cases, %d components; null phi %.2f sigma %.2f (%.0f s)\n",
              region, outcome, v, length(muns), sum(d0$observed), g$cc$n, out[[length(out)]]$phi,
              out[[length(out)]]$sigma, out[[length(out)]]$cpu_s))
}
for (year in sort(unique(design$year))) {
  dy <- design[design$year == year, ]
  dy <- dy[match(muns, dy$mun), ]
  xs <- sub("^x_", "", grep("^x_", names(dy), value = TRUE))
  for (x in xs) {
    d <- d0
    d$x <- dy[[paste0("x_", x)]]
    d$observed[is.na(d$x)] <- NA
    d$x[is.na(d$x)] <- 0
    s <- sd(dy[[paste0("x_", x)]], na.rm = TRUE)
    for (v in names(versions)) {
      if (v == "access" && x %in% skip) next
      if (!is.finite(s) || s < 1e-8) {
        cat(sprintf("  %s %s: no variation in the region\n", year, x))
        next
      }
      r <- tryCatch(fit(d, c("x", versions[[v]])), error = function(err) NULL)
      if (is.null(r)) { cat(sprintf("  %s %s %s: failed\n", year, x, v)); next }
      out[[length(out) + 1]] <- row(d, year, v, x, r, s)
    }
  }
  cat(sprintf("year %s done\n", year))
}
res <- do.call(rbind, out)
cat(sprintf("%d models, %.0f s\n", nrow(res), sum(res$cpu_s)))
write.table(res, snakemake@output[[1]], sep = "\t", quote = FALSE, row.names = FALSE, na = "")
