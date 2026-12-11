# PedoGen

<!-- badges: start -->
[![R-CMD-check](https://github.com/HugoMachadoRodrigues/PedoGen/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/HugoMachadoRodrigues/PedoGen/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Differentiable soil formation models in R.

PedoGen simulates how a soil profile forms over time with process-based
models written in [torch](https://torch.mlverse.org/), so every simulation is
differentiable. Process rates can be estimated from observed profiles by
gradient descent and, following differentiable parameter learning from
hydrology, predicted from soil-forming factors by neural networks.

> Status: early development (milestone M1). Only soil organic carbon and
> bioturbation are implemented. See [`design/design.md`](design/design.md).

## Example

```r
library(PedoGen)

grid <- pg_grid(depth = 2, dz = 0.02)
sim <- pg_simulate(pg_params(), grid, years = 5000, record_every = 500)
sim

# Simulated profile as horizons (an aqp SoilProfileCollection if aqp is installed)
pg_as_horizons(sim)
```

Gradients flow through the whole simulation:

```r
raw <- lapply(pg_unconstrain(pg_params()), \(x) x$requires_grad_(TRUE))
sim <- pg_simulate(pg_constrain(raw), grid, years = 1000)
pg_stock(sim)$sum()$backward()
raw$ks$grad
```
