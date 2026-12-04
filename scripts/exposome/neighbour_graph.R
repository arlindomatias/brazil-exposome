# Municipality neighbour graph for the BYM2 models (Snakemake script, R: sf + spdep).
#
# Queen contiguity of the IBGE municipality polygons (cache/ibge_municipalities.geojson; spdep::poly2nb with a snap
# tolerance of config `bym2.snap` degrees, because the coarse mesh has small gaps between neighbours). Municipalities
# without a neighbour (islands, e.g. Fernando de Noronha, Ilhabela) and every connected component other than the
# largest are linked to the nearest municipality of the main component (centroid distance, cos-lat scaled), so the
# graph is connected and the BYM2 spatial effect is defined everywhere.
# Output data/municipality_neighbours.tsv: mun, neighbour (each edge in both directions), added (TRUE = link added).
log <- file(snakemake@log[[1]], open = "wt")
sink(log); sink(log, type = "message")
suppressPackageStartupMessages({ library(sf); library(spdep) })
sf_use_s2(FALSE)

m <- st_read(snakemake@input$municipalities, quiet = TRUE)
m$mun <- substr(as.character(m$codarea), 1, 6)
nb <- poly2nb(m, queen = TRUE, snap = as.numeric(snakemake@config$bym2$snap))
xy <- suppressWarnings(st_coordinates(st_centroid(st_geometry(m))))
xy[, 1] <- xy[, 1] * cos(xy[, 2] * pi / 180)
added <- list()
repeat {
  comp <- n.comp.nb(nb)$comp.id
  sizes <- table(comp)
  if (length(sizes) == 1) break
  main <- as.integer(names(which.max(sizes)))
  # link the smallest other component, from its member closest to the main component
  other <- as.integer(names(sizes)[names(sizes) != main][1])
  a <- which(comp == other); b <- which(comp == main)
  d <- outer(seq_along(a), seq_along(b), function(i, j) (xy[a[i], 1] - xy[b[j], 1])^2 + (xy[a[i], 2] - xy[b[j], 2])^2)
  k <- which(d == min(d), arr.ind = TRUE)[1, ]
  i <- a[k[1]]; j <- b[k[2]]
  nb[[i]] <- sort(unique(c(nb[[i]][nb[[i]] != 0L], j)))
  nb[[j]] <- sort(unique(c(nb[[j]][nb[[j]] != 0L], i)))
  added[[length(added) + 1]] <- c(m$mun[i], m$mun[j])
  cat(sprintf("linked component of %d municipalities (%s) to %s\n", length(a), m$mun[i], m$mun[j]))
}
edges <- do.call(rbind, lapply(seq_along(nb), function(i) if (length(nb[[i]]) && nb[[i]][1] != 0L)
  data.frame(mun = m$mun[i], neighbour = m$mun[nb[[i]]])))
key <- function(a, b) paste(pmin(a, b), pmax(a, b))
akeys <- if (length(added)) sapply(added, function(p) key(p[1], p[2])) else character(0)
edges$added <- key(edges$mun, edges$neighbour) %in% akeys
write.table(edges, snakemake@output[[1]], sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("%d municipalities, %d edges (undirected), %d links added, mean %.2f neighbours, min %d, max %d\n",
            length(nb), nrow(edges) / 2, length(added), mean(card(nb)), min(card(nb)), max(card(nb))))
