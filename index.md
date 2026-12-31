# PedoGen

**Differentiable models of soil formation in R.**

PedoGen simulates how a soil profile forms, from fresh parent material
through thousands to millions of years. Organic carbon builds up,
primary minerals weather into clay, clay moves down into a textural B
horizon, bases are leached and the profile acidifies, iron oxides redden
it, and in dry climates calcite and sodium accumulate. The model is
written in [torch](https://torch.mlverse.org/), so every simulated
property is a differentiable function of the rates, the climate and the
age. With it you can:

- **simulate** batches of profiles, each with its own parameters,
  climate and age, in one call;
- **fit** process rates to measured profiles by gradient descent, with
  chronosequences as the anchor of the time scale;
- **learn** rates from soil-forming factors across sites (differentiable
  parameter learning);
- **classify** simulated profiles with the WRB, SiBCS and USDA keys of
  [soilKey](https://github.com/HugoMachadoRodrigues/soilKey) and follow
  their **taxonomic trajectory** through time;
- ask **what if**: the same soil under cropland, pasture or liming.

![Four profiles of a simulated chronosequence, 1 to 300 kyr old: organic
carbon, clay, base saturation and
pH.](reference/figures/README-chronosequence.png)

Four profiles of a simulated chronosequence, 1 to 300 kyr old: organic
carbon, clay, base saturation and pH.

## Installation

Binary packages for Windows, macOS and Linux, with soilKey, from
[r-universe](https://hugomachadorodrigues.r-universe.dev):

\
[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"PedoGen"``, repos ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"https://hugomachadorodrigues.r-universe.dev"``,`\
`                                      ``"https://cloud.r-project.org"``)``)`\
`torch``::`[`install_torch`](https://torch.mlverse.org/docs/reference/install_torch.html)`(``)`` ``# once, downloads the torch libraries`

Or from GitHub, built from the source:

\
`# install.packages("remotes")`\
`remotes``::`[`install_github`](https://remotes.r-lib.org/reference/install_github.html)`(``"HugoMachadoRodrigues/PedoGen"``, build_vignettes ``=`` ``TRUE``)`

Classification needs soilKey (installed with PedoGen from r-universe, or
`remotes::install_github("HugoMachadoRodrigues/soilKey")`); horizon
tables become `SoilProfileCollection`s when
[aqp](https://ncss-tech.github.io/aqp/) is installed.

## A first simulation

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``depth ``=`` ``2``, dz ``=`` ``0.05``)``            ``# 40 layers of 5 cm`\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e3``, ``1e4``, ``1e5``, ``3e5``)``                  ``# four profiles, one batch`\
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"biocycling"``, ``"leaching"``, ``"bioturbation"``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``4``, kb ``=`` ``1e-4``, cb ``=`` ``0.0562``)``, ``g``, years ``=`` ``ages``, steps ``=`` ``200``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``B ``=`` ``4``)``, processes ``=`` ``proc``)`\
\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``, vars ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"soc_pct"``, ``"clay_pct"``, ``"bs_pct"``, ``"ph_h2o"``)``)``   ``# the figure above`\
[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim``)``                            ``# horizon table or SoilProfileCollection`\
[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(``sim``)``                         ``# one value per profile`

Gradients flow through the whole simulation:

\
`raw`` ``<-`` `[`pg_unconstrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``)`\
`raw``$``kd``$``requires_grad_``(``TRUE``)`\
`tr`` ``<-`` `[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(`[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_constrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``raw``)``, ``g``, years ``=`` ``1e5``, steps ``=`` ``100``)``)`\
`tr``$``backward``(``)`\
`raw``$``kd``$``grad``   ``# d textural ratio / d log kd`

## Processes

| Process | What it does | Default |
|----|----|----|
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

The website, <https://hugomachadorodrigues.github.io/PedoGen/>, has
every vignette and help page:

| Vignette | Topic |
|----|----|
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

After installation, `browseVignettes("PedoGen")` lists them. Every
function has a help page with a runnable example. The design document,
[`design/design.md`](https://github.com/HugoMachadoRodrigues/PedoGen/blob/main/design/design.md),
is the contract between the equations and the code, with every
calibration decision and its evidence.

## Data

The package ships the soil data of USGS Bulletin 1590 (Rogness et al.
2024, public domain): 119 profiles and 765 horizons of western US
chronosequences, from modern to 3 Myr, with particle size, organic
carbon, bulk density, exchangeable cations, pH, iron and colour.

## Citation

`citation("PedoGen")` gives the reference to cite. Each release is
archived on Zenodo:
[10.5281/zenodo.25297646](https://doi.org/10.5281/zenodo.25297646) cites
all versions, and each version has its own DOI, listed there.

## Status

Version 0.3.0. The interface may still change;
[NEWS](https://hugomachadorodrigues.github.io/PedoGen/news/) lists what
is new. The results of 0.2.0 do not change; those of 0.1.0 do.
