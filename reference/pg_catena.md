# A hillslope of chained profiles (catena)

Describes how the profiles of a batch are chained down a hillslope, per
unit width of contour: each profile stands for a segment of horizontal
length `length` and gradient `slope`, and passes water, solutes and soil
to the profile `receiver` below it. Profiles must be ordered from the
top of each hillslope down (`receiver` greater than the profile's own
index); a profile without receiver (`NA`) is the foot of its hillslope,
from which water, solutes and soil leave (to a stream). Several
hillslopes can share a batch, and several profiles may drain to one.

## Usage

``` r
pg_catena(length, slope, receiver = NULL)
```

## Arguments

- length:

  Horizontal length of each segment (m), length 1 or `B`.

- slope:

  Gradient of each segment (m m-1), length `B`.

- receiver:

  Index of the profile downslope of each profile, `NA` at the foot.
  Default: one hillslope, profiles in order from the top.

## Value

A list of class `pg_catena`.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_catena.html>

## Examples

``` r
pg_catena(length = 20, slope = c(0.02, 0.15, 0.25, 0.1, 0.02))
#> <pg_catena> 5 profile(s), 1 foot(s)
#>   profile length slope receiver
#> 1       1     20  0.02        2
#> 2       2     20  0.15        3
#> 3       3     20  0.25        4
#> 4       4     20  0.10        5
#> 5       5     20  0.02       NA
```
