# visualization/plot1_trawl_pool.R
# Plot 1: Candidate trawl station pool and drawn stations
#
# Shows all 192 candidate positions from eggadata.RData and highlights
# the stations drawn for this run (lbdsind.RData). Colour encodes the
# four depth zones (shallow to deep: gold → green → blue → purple).
# Latitude bands are indicated by dashed boundary lines and right-margin
# labels. Open symbols = pool positions not selected this run;
# filled symbols = drawn stations.
#
# Requires: data/eggadata.RData, output/lbdsind.RData
# Output:   visualization/plot1_trawl_pool.png

library(here)

load(here("data",   "eggadata.RData"))
load(here("output", "lbdsind.RData"))

# --- Helper functions ---
# Strata 1-4 = Band 4 (76-80°N), 5-8 = Band 3, 9-12 = Band 2, 13-16 = Band 1
band_from_strat  <- function(s) ifelse(s <= 4, 4L, ifelse(s <= 8, 3L, ifelse(s <= 12, 2L, 1L)))
# Depth zone within each band: (1=shallowest … 4=deepest)
dzone_from_strat <- function(s) ((s - 1L) %% 4L) + 1L

# --- Augment pool data ---
eggadata$band  <- band_from_strat(eggadata$eggastrat)
eggadata$dzone <- dzone_from_strat(eggadata$eggastrat)

# Mark which pool rows are drawn this run (lbdsind column 5 = row index in eggadata)
drawn_idx  <- lbdsind[, 5]
pool_drawn <- seq_len(nrow(eggadata)) %in% drawn_idx

# Drawn-station attributes
drawn_lon   <- lbdsind[, 1]
drawn_lat   <- lbdsind[, 2]
drawn_dzone <- dzone_from_strat(lbdsind[, 4])

# --- Pool and drawn counts per latitude band (for caption) ---
pool_per_band  <- sapply(1:4, function(b) sum(eggadata$band == b))
drawn_per_band <- sapply(1:4, function(b) sum(band_from_strat(lbdsind[, 4]) == b))

caption_line1 <- "Pool size / stations drawn per latitude band:"
caption_line2 <- paste(
  sprintf("68–70.5°N: %d/%d", pool_per_band[1], drawn_per_band[1]),
  sprintf("70.5–73.5°N: %d/%d", pool_per_band[2], drawn_per_band[2]),
  sprintf("73.5–76°N: %d/%d",   pool_per_band[3], drawn_per_band[3]),
  sprintf("76–80°N: %d/%d",     pool_per_band[4], drawn_per_band[4]),
  sep = "   "
)

# --- Visual encoding ---
# Depth zones: shallow (gold) → green → blue → deep (purple)
dzone_cols <- c("#E6AB02", "#1A9850", "#2166AC", "#762A83")
dzone_labs <- c("400–500 m", "500–700 m", "700–1000 m", "1000–1500 m")

band_labels <- c("68–70.5°N", "70.5–73.5°N", "73.5–76°N", "76–80°N")
band_bounds <- c(70.5, 73.5, 76)
band_mids   <- c(69.25, 72.0, 74.75, 78.25)

pt_cex <- 1.1   # uniform point size

# --- Draw figure ---
png(here("visualization", "plot1_trawl_pool.png"),
    width = 7.5, height = 10.5, units = "in", res = 150)

par(mar = c(7.0, 4.5, 3.5, 6.5))

plot(NA,
     xlim = c(5.5, 18.5), ylim = c(67.5, 80.5),
     xlab = "Longitude (°E)", ylab = "Latitude (°N)",
     main = "Candidate trawl station pool and drawn stations",
     cex.main = 1.0, cex.axis = 0.9, cex.lab = 1.0, las = 1)

# Latitude band boundary lines and right-margin labels
abline(h = band_bounds, lty = 2, col = "grey60", lwd = 0.9)
for (b in 1:4) {
  mtext(band_labels[b], side = 4, at = band_mids[b],
        col = "grey30", cex = 0.72, las = 1, line = 0.4)
}

# Pool positions not selected: open circles (white fill, coloured border)
for (z in 1:4) {
  sel <- eggadata$dzone == z & !pool_drawn
  if (any(sel)) {
    points(eggadata$eggalon[sel], eggadata$eggalat[sel],
           pch = 21, bg = "white", col = dzone_cols[z],
           cex = pt_cex, lwd = 1.1)
  }
}

# Drawn stations: filled circles (coloured fill, black border)
for (z in 1:4) {
  sel <- drawn_dzone == z
  if (any(sel)) {
    points(drawn_lon[sel], drawn_lat[sel],
           pch = 21, bg = dzone_cols[z], col = "black",
           cex = pt_cex, lwd = 0.8)
  }
}

# Legend: depth zones (colour key)
legend("bottomleft",
       legend    = dzone_labs,
       pch       = 21,
       pt.bg     = dzone_cols,
       col       = "black",
       pt.cex    = 1.3,
       bty       = "n",
       cex       = 0.82,
       title     = expression(bold("Depth zone")),
       title.adj = 0)

# Legend: pool vs drawn (using neutral grey to show fill convention)
legend("topleft",
       legend    = c("Pool (not drawn)", "Drawn station"),
       pch       = 21,
       pt.bg     = c("white", "grey40"),
       col       = "black",
       pt.cex    = 1.3,
       bty       = "n",
       cex       = 0.82,
       title     = expression(bold("Selection")),
       title.adj = 0)

# Caption below x-axis label
mtext(caption_line1, side = 1, line = 5.0, cex = 0.78, adj = 0.5, font = 3)
mtext(caption_line2, side = 1, line = 6.1, cex = 0.78, adj = 0.5)

dev.off()
cat("Saved: visualization/plot1_trawl_pool.png\n")
