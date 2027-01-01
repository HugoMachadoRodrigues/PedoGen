# Apply a transport operator to a batched state

Apply a transport operator to a batched state

## Usage

``` r
pg_apply_transport(op, x)
```

## Arguments

- op:

  Operator from
  [`pg_diffusion_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md),
  `[B, N, N]`.

- x:

  State, `[B, N]`.

## Value

The transported state, `[B, N]`.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_apply_transport.html>

## Examples

``` r
g <- pg_grid(0.5, 0.05)
op <- pg_tillage_operator(torch::torch_tensor(0.2, dtype = torch::torch_float64()), g)
x <- torch::torch_tensor(matrix(seq_len(g$n), 1), dtype = torch::torch_float64())
pg_apply_transport(op, x)
#> torch_tensor
#> Columns 1 to 8  2.5000   2.5000   2.5000   2.5000   5.0000   6.0000   7.0000   8.0000
#> 
#> Columns 9 to 10  9.0000  10.0000
#> [ CPUDoubleType{1,10} ]
```
