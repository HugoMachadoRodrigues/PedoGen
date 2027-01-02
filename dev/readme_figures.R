# The figures of the README and the social preview of the repository.
# Usage (from the package root, with the regional fits in dev/output):
#   Rscript dev/readme_figures.R
devtools::load_all(quiet = TRUE)
source("vignettes/_style.R")
torch::torch_set_num_threads(1)

# 1. One soil through time: every column of the picture is a simulated profile
n <- 110
ages <- exp(seq(log(500), log(1e6), length.out = n))
g <- pg_grid(2, 0.025)
P <- c("carbon", "weathering", "illuviation", "biocycling", "leaching", "bioturbation", "iron_oxides", "colour")
sim <- pg_simulate(pg_params(B = n, kb = 3e-5, cb = 0.0562), g, years = ages, steps = 200, forcing = pg_forcing(B = n, temp = 20), processes = P)
h <- pg_as_horizons(sim, spc = FALSE)
h$age <- ages[match(h$id, unique(h$id))]

# the Munsell colour of each layer on the screen
h$rgb <- grDevices::rgb(munsellinterpol::MunsellToRGB(sprintf("%s %.2f/%.2f", h$munsell_hue_moist, h$value_moist, h$chroma_moist))$RGB, maxColorValue = 255)
w <- diff(log10(ages))[1]
h$x <- log10(h$age)
age_axis <- function(...) scale_x_continuous(breaks = 3:6, labels = c("1 kyr", "10 kyr", "100 kyr", "1 Myr"), expand = c(0, 0), ...)
wall <- function(p) p + scale_y_reverse(expand = c(0, 0), breaks = seq(0, 200, 50)) + age_axis() +
  theme(panel.grid = element_blank(), panel.ontop = FALSE)

soil <- wall(ggplot(h, aes(xmin = x - w / 2, xmax = x + w / 2, ymin = top, ymax = bottom, fill = rgb)) + geom_rect(colour = NA) + scale_fill_identity()) +
  labs(x = NULL, y = "Depth (cm)", title = "One soil, from 500 years to one million",
       subtitle = "Every column is a simulated profile, in the Munsell colour the model gives to its carbon and iron oxides")

field <- function(v, title, unit, breaks, marks, limits = NULL, lab = "white") {
  h$v <- pmin(h[[v]], if (is.null(limits)) Inf else limits[2])
  z <- data.frame(x = h$x, y = (h$top + h$bottom) / 2, z = h$v)
  wall(ggplot(h) + geom_rect(aes(xmin = x - w / 2, xmax = x + w / 2, ymin = top, ymax = bottom, fill = v), colour = NA)) +
    geom_contour(data = z, aes(x, y, z = z), breaks = breaks, colour = "white", linewidth = 0.45) +
    geom_text(data = marks, aes(x, y, label = label), colour = lab, size = 3.1, fontface = "bold") +
    scale_fill_gradientn(colours = c("#FBF6EC", EARTH), limits = limits, name = unit,
                         guide = guide_colourbar(barwidth = grid::unit(90, "pt"), barheight = grid::unit(5, "pt"), title.position = "right", title.vjust = 1)) +
    labs(x = NULL, y = NULL, title = title) + theme(plot.title = element_text(size = ggplot2::rel(1)), legend.margin = margin(0, 0, 0, 0))
}
low <- field("clay_pct", "Clay moves into a B horizon", "% clay", c(10, 20, 30), data.frame(x = 5.62, y = 150, label = "Bt")) + labs(y = "Depth (cm)") |
  field("bs_pct", "Bases are leached", "% of CEC", c(25, 50, 75), data.frame(x = 3.1, y = 150, label = "base-rich"), c(0, 100)) |
  field("ph_h2o", "The soil acidifies", "pH", c(4, 5, 6), data.frame(x = 3.25, y = 150, label = "pH above 6"))
fig <- soil / low + plot_layout(heights = c(1.25, 1))
ggsave("man/figures/README-time.png", fig, width = 10, height = 6.8, dpi = 160, device = ragg::agg_png)

# 2. How it works: the Ventura terraces, from default rates to fitted ones
ven <- usgs1590_profiles[usgs1590_profiles$chronosequence == "Ventura", ]
ven <- ven[order(ven$age), ]
o <- usgs1590_horizons[usgs1590_horizons$profile_id %in% ven$profile_id, ]
o <- pg_harmonize(o, profile = "profile_id", oc = "oc_pct", clay = "clay_pct", bd = "bd", coarse = "coarse_pct")
o <- o[o$top < 250, ]
o$bottom <- pmin(o$bottom, 250)
o$profile <- match(o$profile_id, ven$profile_id)
g2 <- pg_grid(2.5, 0.1)
f2 <- pg_forcing(temp = 15, perc = 0.3, B = nrow(ven))
rates <- c("lambda", "D0", "ks", "kw", "kd", "phi")
fit <- pg_fit(o, g2, fit = rates, age = ven$age, initial = list(clay = 192, primary = 300), fit_initial = c("clay", "primary"),
              forcing = f2, steps = 20, sigma = 0.3, lr = 0.08, iter = 150)
k <- which.max(ven$age)
one <- data.frame(profile = seq_len(nrow(ven)), stringsAsFactors = FALSE)
lay <- expand.grid(top = seq(0, 240, 10), profile = seq_len(nrow(ven)))
lay$bottom <- lay$top + 10
lay$soc <- lay$clay <- NA_real_
before <- pg_observe(pg_simulate(pg_params(B = nrow(ven)), g2, years = ven$age, steps = 20, forcing = f2,
                                 state = pg_initial_state(g2, clay = 192, primary = 300, B = nrow(ven))), pg_obs_design(transform(lay, soc = 1, clay = 1), g2))
after <- pg_predict_fit(fit, lay, g2, age = ven$age)
lay$before <- num(before$clay)
lay$after <- after$pred_clay
print(fit$estimates[1, rates])
prof <- function(col, colour, title, sub) {
  d <- lay[lay$profile == k, ]
  m <- o[o$profile == k & !is.na(o$clay), ]
  ggplot() + geom_rect(data = m, aes(xmin = 0, xmax = clay, ymin = top, ymax = bottom), fill = "#EFE4D0", colour = "white", linewidth = 0.7) +
    geom_path(aes(d[[col]], d$top + 5), colour = colour, linewidth = 1.2) + scale_y_reverse() + scale_x_continuous(expand = c(0, 0)) +
    coord_cartesian(xlim = c(0, max(m$clay, lay$after, lay$before) * 1.05)) + labs(x = expression("Clay (kg " * m^-3 * ")"), y = "Depth (cm)", title = title, subtitle = sub)
}
p1 <- prof("before", CAT[2], "1  Simulate", "Clay of the oldest terrace: measured\n(bars) and with the default rates (line)")
loss <- data.frame(i = seq_along(fit$loss), l = fit$loss)
p2 <- ggplot(loss, aes(i, l)) + geom_line(colour = EARTH[3], linewidth = 1.2) + scale_y_log10() +
  labs(x = "Step of gradient descent", y = "Loss (log scale)", title = "2  Follow the gradient", subtitle = "Backpropagation through every\ntime step gives the slope of the loss")
p3 <- prof("after", CAT[1], "3  Fit", "The same terrace with the rates\nlearned from all the terraces") + labs(y = NULL)
ggsave("man/figures/README-fit.png", p1 | p2 | p3, width = 10, height = 4.1, dpi = 160, device = ragg::agg_png)

# 3. Tested on soils left out of the training (design/m5-regional-results.md; the
# pedons of the five folds pooled, the dated soils the mean of the four sites)
P5 <- do.call(rbind, lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))$pred))
rmsle <- function(a, b) sqrt(mean((log(a) - log(b))^2, na.rm = TRUE))
one_to_one <- function(y, x, name) {
  d <- data.frame(y = P5[[y]], x = P5[[x]])
  d <- d[is.finite(d$y) & is.finite(d$x) & d$y > 0 & d$x > 0, ]
  r <- quantile(c(d$x, d$y), c(0.005, 0.995))
  lab <- sprintf("RMSLE = %.2f\nr = %.2f\nn = %s", rmsle(d$y, d$x), cor(log(d$y), log(d$x)), format(nrow(d), big.mark = ","))
  ggplot(d, aes(x, y)) + geom_hex(bins = 38) + geom_abline(slope = 1, colour = INK, linewidth = 0.5, linetype = "42") +
    annotate("text", x = r[1], y = r[2], label = lab, hjust = 0, vjust = 1, size = 3.3, lineheight = 1.05) +
    scale_x_log10() + scale_y_log10() + coord_equal(xlim = r, ylim = r) +
    scale_fill_gradientn(colours = c("#F1E3C6", EARTH), name = "horizons", guide = "none") +
    labs(x = "Predicted (kg m\u207b\u00b3)", y = "Measured (kg m\u207b\u00b3)", title = name)
}
E <- data.frame(what = c("Clay, dated soils", "Carbon, dated soils", "Clay, pedons", "Carbon, pedons"), PedoGen = c(0.77, 0.65, 0.60, 0.80), forest = c(1.15, 0.63, 0.57, 0.74))
E$what <- factor(E$what, rev(E$what))
L <- rbind(data.frame(what = E$what, e = E$PedoGen, m = "PedoGen"), data.frame(what = E$what, e = E$forest, m = "Random forest"))
p6 <- ggplot(L, aes(e, what)) + geom_segment(data = E, aes(x = PedoGen, xend = forest, y = what, yend = what), colour = "#D9CFC0", linewidth = 1.6) +
  geom_point(aes(fill = m), shape = 21, size = 4.2, colour = "white", stroke = 1) + scale_fill_manual(values = c(PedoGen = CAT[1], "Random forest" = CAT[2]), name = NULL) +
  geom_text(aes(label = sprintf("%.2f", e), vjust = ifelse(m == "PedoGen", -1.2, 2.2)), size = 3) + scale_x_continuous(limits = c(0.5, 1.25)) +
  labs(x = "Error (RMSLE, lower is better)", y = NULL, title = "Against a random forest") + theme(panel.grid.major.y = element_blank())
ggsave("man/figures/README-test.png", (one_to_one("clay", "pred_clay", "Clay of pedons left out") | one_to_one("soc", "pred_soc", "Carbon of pedons left out") | p6),
       width = 10, height = 3.7, dpi = 160, device = ragg::agg_png)
