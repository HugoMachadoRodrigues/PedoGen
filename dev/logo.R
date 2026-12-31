# The hexagon logo and the social preview of the repository.
# Usage (from the package root): Rscript dev/logo.R
# Horizons that deepen from left (young) to right (old).
library(grid)
systemfonts::register_font("Pedo Sans", plain = list("/System/Library/Fonts/Avenir Next.ttc", 5L), bold = list("/System/Library/Fonts/Avenir Next.ttc", 0L))
x <- seq(0, 1, length.out = 400)
grow <- function(a, b, k = 5, m = 0.45) a + (b - a) / (1 + exp(-k * (x - m) * 2)) # a boundary, from its young to its old depth
wave <- 0.012 * sin(7 * x) + 0.006 * sin(17 * x + 1)
# tops of the horizons, from the surface down (share of the height)
tops <- list(surface = 0.70 + 0.02 * sin(3.2 * x + 0.4), A = grow(0.665, 0.60) + wave, E = grow(0.655, 0.50) + wave * 0.8,
             Bt = grow(0.645, 0.32) + wave * 0.9, BC = grow(0.635, 0.20) + wave, C = grow(0.60, 0.08) + wave)
fills <- c(surface = "#3A2417", A = "#7A5230", E = "#E3C58F", Bt = "#A8481A", BC = "#C9803A", C = "#D9B77C")
strata <- function() for (n in names(tops)) grid.polygon(c(x, 1, 0), c(tops[[n]], 0, 0), gp = gpar(fill = fills[[n]], col = NA))
hex <- function(r = 0.5) {
  t <- pi / 2 + (0:5) * pi / 3
  polygonGrob(0.5 + r * cos(t) * 2 / sqrt(3), 0.5 + r * sin(t), gp = gpar(fill = "black"))
}

draw_hex <- function(text = 1) {
  # the viewport keeps the ratio of a hexagon, sqrt(3) : 2
  pushViewport(viewport(clip = hex(0.5)))
  grid.rect(gp = gpar(fill = "#F6EBD6", col = NA))
  pushViewport(viewport(y = 0, height = 0.87, just = "bottom"))
  strata()
  popViewport(2)
  grid.draw(editGrob(hex(0.485), gp = gpar(fill = NA, col = "#3A2417", lwd = 7 * text, linejoin = "mitre")))
  grid.text("PedoGen", 0.5, 0.715, gp = gpar(fontfamily = "Pedo Sans", fontface = "bold", fontsize = 27 * text, col = "#3A2417"))
}
ragg::agg_png("man/figures/logo.png", width = 480, height = 554, res = 220, background = "transparent")
draw_hex()
invisible(dev.off())

# 1280 x 640, the size GitHub asks for
ragg::agg_png("man/figures/social-preview.png", width = 1280, height = 640, res = 144)
grid.rect(gp = gpar(fill = "#F6EBD6", col = NA))
pushViewport(viewport(y = 0, height = 0.62, just = "bottom"))
strata()
popViewport()
grid.text("PedoGen", 0.06, 0.80, just = "left", gp = gpar(fontfamily = "Pedo Sans", fontface = "bold", fontsize = 50, col = "#3A2417"))
grid.text("Differentiable models of soil formation in R", 0.06, 0.63, just = "left", gp = gpar(fontfamily = "Pedo Sans", fontsize = 20, col = "#3A2417"))
grid.text("time", 0.90, 0.60, gp = gpar(fontfamily = "Pedo Sans", fontsize = 15, col = "#3A2417"))
grid.segments(0.93, 0.60, 0.97, 0.60, arrow = arrow(length = unit(7, "pt"), type = "closed"), gp = gpar(col = "#3A2417", fill = "#3A2417", lwd = 2))
invisible(dev.off())

# The icons of the site: the hexagon without its name
icon <- function(file, px, pad = 0, bg = "transparent") {
  ragg::agg_png(file, width = px, height = px, background = bg, res = 72)
  h <- 1 - 2 * pad
  pushViewport(viewport(width = h * sqrt(3) / 2, height = h))
  pushViewport(viewport(clip = hex(0.5)))
  grid.rect(gp = gpar(fill = "#F6EBD6", col = NA))
  strata()
  popViewport()
  grid.draw(editGrob(hex(0.48), gp = gpar(fill = NA, col = "#3A2417", lwd = px / 18, linejoin = "mitre")))
  popViewport(1)
  invisible(dev.off())
}
d <- "pkgdown/favicon/"
icon(paste0(d, "favicon-96x96.png"), 96)
icon(paste0(d, "apple-touch-icon.png"), 180, 0.08, "white")
icon(paste0(d, "web-app-manifest-192x192.png"), 192, 0.12, "white")
icon(paste0(d, "web-app-manifest-512x512.png"), 512, 0.12, "white")
icon(tmp <- tempfile(fileext = ".png"), 48)
magick::image_write(magick::image_read(tmp), paste0(d, "favicon.ico"), format = "ico")
# the vector icon, from the same boundaries
path <- function(y) paste0("M", paste(sprintf("%.1f,%.1f", c(x, 1, 0) * 346, 400 - c(y, 0, 0) * 400), collapse = "L"), "Z")
hexagon <- "173,8 339,104 339,296 173,392 7,296 7,104"
writeLines(c('<svg xmlns="http://www.w3.org/2000/svg" viewBox="-27 0 400 400"><clipPath id="h"><polygon points="', hexagon, '"/></clipPath>',
             '<g clip-path="url(#h)"><rect width="346" height="400" fill="#F6EBD6"/>', sprintf('<path fill="%s" d="%s"/>', fills, vapply(tops, path, "")),
             '</g><polygon points="', hexagon, '" fill="none" stroke="#3A2417" stroke-width="15"/></svg>'), paste0(d, "favicon.svg"))
