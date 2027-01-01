# Initial state of a soil column (fresh parent material)

Initial state of a soil column (fresh parent material)

## Usage

``` r
pg_initial_state(
  grid,
  clay = 100,
  primary = 300,
  B = 1L,
  calcite = 0,
  dtype = torch::torch_float64(),
  device = "cpu"
)
```

## Arguments

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- clay:

  Initial clay concentration (kg m-3).

- primary:

  Initial weatherable primary minerals (kg m-3).

- B:

  Number of profiles in the batch.

- calcite:

  Calcite inherited from the parent material (molc m-3 of base
  equivalents; 1 % CaCO3 at 1400 kg m-3 is 280 molc m-3), for the
  `"carbonates"` and `"decalcification"` processes; one value or one per
  profile. 0: no `Cc`.

- dtype, device:

  Torch dtype and device.

## Value

A named list of `[B, N]` tensors: `Cf`, `Cs` (no carbon), `P`, `Cl`, and
`Cc` when `calcite` is positive.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_initial_state.html>

## Examples

``` r
s <- pg_initial_state(pg_grid(1, 0.1), clay = 80, primary = 400)
s <- pg_initial_state(pg_grid(1, 0.1), calcite = 2800) # 10 % CaCO3
```
