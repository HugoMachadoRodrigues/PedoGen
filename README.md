# PedoGen <img src="man/figures/logo.png" alt="PedoGen logo" align="right" height="139"/>

<!-- badges: start -->
[![R-CMD-check](https://github.com/HugoMachadoRodrigues/PedoGen/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/HugoMachadoRodrigues/PedoGen/actions/workflows/R-CMD-check.yaml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25297646.svg)](https://doi.org/10.5281/zenodo.25297646)
[![r-universe](https://hugomachadorodrigues.r-universe.dev/badges/PedoGen)](https://hugomachadorodrigues.r-universe.dev/PedoGen)
[![coverage](https://img.shields.io/badge/coverage-95.7%25-brightgreen)](https://github.com/HugoMachadoRodrigues/PedoGen/blob/main/dev/coverage.R)
<!-- badges: end -->

**Differentiable models of soil formation in R.** Simulate how a soil forms over thousands to millions of years, and learn the rates from measured profiles by gradient descent.

[Get started](https://hugomachadorodrigues.github.io/PedoGen/articles/PedoGen.html) ·
[Your own profiles](https://hugomachadorodrigues.github.io/PedoGen/articles/own-profiles.html) ·
[All functions](https://hugomachadorodrigues.github.io/PedoGen/reference/index.html) ·
[Design and evidence](https://github.com/HugoMachadoRodrigues/PedoGen/blob/main/design/design.md)

![Simulated soil from 500 years to one million: its colour, clay, base saturation and pH by depth and age.](man/figures/README-time.png)

## The model

Each property $x$ of the soil (carbon, clay, bases, iron and more) follows a balance in depth $z$ and time $t$:

$$
\frac{\partial x}{\partial t} = \underbrace{\frac{\partial}{\partial z}\left(D(z)\,\frac{\partial x}{\partial z}\right)}_{\text{mixing}} - \underbrace{\frac{\partial F_x}{\partial z}}_{\text{transport}} + \underbrace{S_x(x, \theta, T, q)}_{\text{gains and losses}}
$$

with rates $\theta$, temperature $T$ and percolation $q$. It is written in [torch](https://torch.mlverse.org/), so the derivative of any simulated property with respect to any rate, the climate or the age comes from backpropagation.

## Learning from measured soils

The rates that best explain the measured horizons $y$ minimise

$$
\mathcal{L}(u) = \sum_{h} \frac{\left(\ln y_{h} - \ln \hat y_{h}(u)\right)^2}{2\sigma^2} + \sum_k \frac{(u_k - u_{k,0})^2}{2\,\sigma_{\mathrm{prior}}^2}, \qquad u = \ln \theta .
$$

![Clay of a Ventura terrace before and after the fit, and the loss at each step.](man/figures/README-fit.png)

Across many sites, the rates become a function of the soil-forming factors, $u = g(\text{climate, relief}; w)$, learned through the simulator (differentiable parameter learning, [Tsai et al. 2021](https://doi.org/10.1038/s41467-021-26107-z)).

## Tested on soils left out

![Predicted against measured clay and carbon, and the errors beside those of a random forest.](man/figures/README-test.png)

Trained on 1678 pedons of California, Oregon and Washington and on dated chronosequences. The forest interpolates a little better between pedons; the process model carries clay to ages it has not seen.

| It can | It cannot yet |
|---|---|
| Fit rates, ages and parent material to profiles | Tell which soils of a region are sodic |
| Predict clay at ages outside the training | Tell rate from time without a dated soil |
| Improve subsoil carbon with a topsoil sample | Place calcite well in dry climates |
| Classify profiles in WRB, SiBCS and Soil Taxonomy | Match the clay of the oldest soils |

## Installation

Binary packages for Windows, macOS and Linux, with soilKey, from
[r-universe](https://hugomachadorodrigues.r-universe.dev):

```r
install.packages("PedoGen", repos = c("https://hugomachadorodrigues.r-universe.dev",
                                      "https://cloud.r-project.org"))
torch::install_torch() # once, downloads the torch libraries
```

Or from GitHub, built from the source:

```r
# install.packages("remotes")
remotes::install_github("HugoMachadoRodrigues/PedoGen", build_vignettes = TRUE)
```

Classification needs soilKey (`install.packages("soilKey")`); horizon tables
become `SoilProfileCollection`s when [aqp](https://ncss-tech.github.io/aqp/)
is installed.

## A first simulation

```r
library(PedoGen)

g <- pg_grid(depth = 2, dz = 0.05)            # 40 layers of 5 cm
ages <- c(1e3, 1e4, 1e5, 3e5)                  # four profiles, one batch
proc <- c("carbon", "weathering", "illuviation", "biocycling", "leaching", "bioturbation")
sim <- pg_simulate(pg_params(B = 4, kb = 1e-4, cb = 0.0562), g, years = ages, steps = 200,
                   forcing = pg_forcing(B = 4), processes = proc)

plot(sim, vars = c("soc_pct", "clay_pct", "bs_pct", "ph_h2o"))
pg_as_horizons(sim)                            # horizon table or SoilProfileCollection
pg_textural_ratio(sim)                         # one value per profile
```

Gradients flow through the whole simulation:

```r
raw <- pg_unconstrain(pg_params())
raw$kd$requires_grad_(TRUE)
tr <- pg_textural_ratio(pg_simulate(pg_constrain(raw), g, years = 1e5, steps = 100))
tr$backward()
raw$kd$grad   # d textural ratio / d log kd
```

## Processes

| Process | What it does | Default |
|---|---|---|
| `carbon` | Input with an exponential root profile; fast and slow pools, solved with their mixing; carbon occluded in aggregates; optional deep, clay-held and inherited pools | on |
| `radiocarbon` | The 14C of every carbon pool, with the bomb carbon up to the year of sampling | opt-in |
| `bioturbation` | Diffusive mixing of every state, implicit | on |
| `weathering` | Primary minerals to clay, Arrhenius in temperature, exact | on |
| `illuviation` | Clay mobilised near the surface, filtered below, exact routing | on |
| `fine_clay`, `slow_minerals` | Fine and coarse clay of different mobility; a second, slower stock of primary minerals | opt-in |
| `iron_oxides`, `colour` | Iron oxides from weathering; hematite share with climate and age; Munsell hue, value and chroma | opt-in |
| `kaolinisation`, `gibbsite` | Desilication of the clay; Ki; clay activity | opt-in |
| `leaching`, `biocycling` | Exchangeable bases, CEC, base saturation, pH, exchangeable Al; one coupled step | opt-in |
| `carbonates`, `sodium`, `decalcification`, `capillary` | Calcite and sodium where the water stops; calcite solubility from soil CO2; salts from a shallow water table | opt-in |
| `redox`, `catena` | Water table, iron reduction and loss; soils along a hillslope | opt-in |
| `tillage`, `erosion` | Mixing of the plough layer; lowering of the surface | opt-in |

## Documentation

The website, <https://hugomachadorodrigues.github.io/PedoGen/>, has every
vignette and help page:

| Vignette | Topic |
|---|---|
| [Getting started](https://hugomachadorodrigues.github.io/PedoGen/articles/PedoGen.html) | The column, parameters, climate, outputs, gradients |
| [Your own profiles](https://hugomachadorodrigues.github.io/PedoGen/articles/own-profiles.html) | From CSV files to a fitted model, an age, the future and a land-use change |
| [Carbon and bioturbation](https://hugomachadorodrigues.github.io/PedoGen/articles/carbon-bioturbation.html) | Carbon input and decay; occluded carbon; mixing; carbon at depth and radiocarbon |
| [Weathering and clay](https://hugomachadorodrigues.github.io/PedoGen/articles/weathering-clay.html) | Weathering, slow minerals, illuviation, fine clay, kaolinite and gibbsite |
| [Bases and pH](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.html) | Exchange complex, leaching, biocycling, pH, calcite, sodium, salts from groundwater |
| [Iron and colour](https://hugomachadorodrigues.github.io/PedoGen/articles/iron-colour.html) | Iron oxides, hematite and goethite, colour, redox |
| [Hillslope](https://hugomachadorodrigues.github.io/PedoGen/articles/hillslope.html) | Soils along a catena |
| [Parameters and identifiability](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.html) | All parameters and their sources, gradients, the rate-age symmetry |
| [Inversion](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.html) | Fitting rates to the USGS chronosequences |
| [Learning rates](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.html) | Rates from climate across sites; the carbon of a new soil from its topsoil sample |
| [Classification](https://hugomachadorodrigues.github.io/PedoGen/articles/classification.html) | Horizons, WRB / SiBCS / USDA, taxonomic trajectories |
| [Land use](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.html) | Counterfactuals under cropland, pasture, liming, fertiliser and erosion |

After installation, `browseVignettes("PedoGen")` lists them. Every function
has a help page with a runnable example. The design document,
[`design/design.md`](https://github.com/HugoMachadoRodrigues/PedoGen/blob/main/design/design.md), is the contract between the
equations and the code, with every calibration decision and its evidence.

## Data

The package ships the soil data of USGS Bulletin 1590 (Rogness et al.
2024, public domain): 119 profiles and 765 horizons of western US
chronosequences, from modern to 3 Myr, with particle size, organic carbon,
bulk density, exchangeable cations, pH, iron and colour.

## Citation

`citation("PedoGen")` gives the reference to cite. Each release is archived
on Zenodo: [10.5281/zenodo.25297646](https://doi.org/10.5281/zenodo.25297646)
cites all versions, and each version has its own DOI, listed there.

## Status

Version 0.3.0. The interface may still change; [NEWS](https://hugomachadorodrigues.github.io/PedoGen/news/)
lists what is new. The results of 0.2.0 do not change; those of 0.1.0 do.
