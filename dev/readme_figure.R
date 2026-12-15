# Builds man/figures/README-chronosequence.png, the figure of README.md.
library(PedoGen)
g <- pg_grid(2, 0.05)
ages <- c(1e3, 1e4, 1e5, 3e5)
proc <- c("carbon", "weathering", "illuviation", "biocycling", "leaching", "bioturbation")
sim <- pg_simulate(pg_params(B = 4, kb = 1e-4, cb = 0.0562), g, years = ages, steps = 200,
                   forcing = pg_forcing(B = 4), processes = proc)
png("man/figures/README-chronosequence.png", width = 1400, height = 640, res = 150)
plot(sim, vars = c("soc_pct", "clay_pct", "bs_pct", "ph_h2o"))
dev.off()
