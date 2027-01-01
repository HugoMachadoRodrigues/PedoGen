# pg_sensitivity(): which parameters can the horizons tell

**In one line.** Before any fit: how strongly each parameter shows in
the horizons, and which ones hide behind each other.

\
`s`` ``<-`` `[`pg_sensitivity`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md)`(``params``, ``obs``, ``grid``, ``which``, ``age``)`\
`s``$``jacobian``; ``s``$``sensitivity``; ``s``$``fim``; ``s``$``eigen``; ``s``$``collinearity`\
`s``$``posterior_sd``; ``s``$``posterior_cor`

## The equations

The Jacobian holds the change of each log observation for a small change
of each unknown on its free scale. It is exact, by backpropagation
through the whole simulation. With independent errors of size
\\(\sigma\\) it gives the Fisher information:

\\\[ J\_{nk} = \frac{\partial \ln \hat{y}\_n}{\partial u_k}, \qquad S_k
= \frac{\lVert J\_{\cdot k} \rVert}{\sigma}, \qquad \mathbf{F} =
\frac{1}{\sigma^2}\\,\mathbf{J}^\top \mathbf{J} = \sum_k \lambda_k\\,v_k
v_k^\top . \\\]

An eigenvector with \\(\lambda_k \approx 0\\) is a combination of
unknowns that the data cannot see. The collinearity index of Brun et
al. (2001) measures the same on columns of unit length, and a normal
prior turns the information into a covariance:

\\\[ \gamma =
\frac{1}{\sqrt{\lambda\_\mathrm{min}(\tilde{\mathbf{J}}^\top
\tilde{\mathbf{J}})}} = \frac{1}{\min\_{\lVert \beta \rVert = 1} \lVert
\tilde{\mathbf{J}} \beta \rVert}, \quad \tilde{J}\_{\cdot k} =
\frac{J\_{\cdot k}}{\lVert J\_{\cdot k} \rVert}, \qquad \Sigma =
\left(\mathbf{F} + \tau^{-2}\\,\mathbf{I}\right)^{-1}. \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(\hat{y}\_n\\) | simulated value, one per horizon and variable | as measured | from `obs` |
| \\(u_k\\) | log or logit of a parameter, or log age | 1 | `which`, `include_age` |
| \\(\sigma\\) | error of the log observations (`sigma`) | 1 | 0.1 |
| \\(\tau\\) | standard deviation of the prior (`prior_sd`) | 1 | Inf |
| \\(S_k\\) | sensitivity, in units of the error | 1 | returned |
| \\(\gamma\\) | collinearity: 1 is orthogonal | 1 | returned |
| \\(\Sigma\\) | covariance; `posterior_sd` and `posterior_cor` | 1 | returned |

Symbols. {.table .table .pedo}

A \\(\gamma\\) of 20 means that a change in one unknown can be undone by
the others down to a twentieth of its effect.

## What it looks like

Three soils of 2, 20 and 100 kyr, each with carbon and clay in five
horizons. No measured value is needed, only the depths:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1.5``, ``0.1``)`\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``2e3``, ``2e4``, ``1e5``)`\
`obs`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``1``:``3``, each ``=`` ``5``)``, top ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``10``, ``30``, ``60``, ``100``)``,`\
`                  bottom ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``10``, ``30``, ``60``, ``100``, ``150``)``)`\
`which`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"I_tot"``, ``"ks"``, ``"D0"``, ``"kw"``, ``"kd"``, ``"phi"``)`\
`run`` ``<-`` ``function``(``...``)`` `[`pg_sensitivity`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``3``)``, ``obs``, ``g``, which ``=`` ``which``,`\
`                                    age ``=`` ``ages``, prior_sd ``=`` ``2``, steps ``=`` ``40``, ``...``)`\
`known`` ``<-`` ``run``(``include_age ``=`` ``FALSE``)`\
`unknown`` ``<-`` ``run``(``include_age ``=`` ``TRUE``)`

![Three soils, ten observations each, with an error of 10
%.](pg_sensitivity_files/figure-html/figure-1.png)

Three soils, ten observations each, with an error of 10 %.

## In numbers

| Parameter | Sensitivity \\(S_k\\) | Alone, \\(1/S_k\\) | With the others | And ages unknown |
|:---|---:|---:|---:|---:|
| `I_tot` | 38.7 | 0.026 | 0.37 | 0.69 |
| `ks` | 38.1 | 0.026 | 0.39 | 0.73 |
| `D0` | 8.9 | 0.11 | 0.34 | 0.75 |
| `kw` | 7.2 | 0.14 | 0.16 | 0.76 |
| `kd` | 19.6 | 0.051 | 0.39 | 0.78 |
| `phi` | 23.8 | 0.042 | 0.27 | 0.33 |

Uncertainty of each parameter (log units). {.table .table .pedo}

| Unknowns                   | \\(\gamma\\) |
|:---------------------------|-------------:|
| `I_tot`, `ks`              |         12.5 |
| `kw`, `kd`                 |          1.3 |
| `kd`, `phi`                |          8.3 |
| all six, ages known        |         22.8 |
| all six and the three ages |        507.6 |
| the same and `kf`          |     over 10⁶ |

Collinearity index of some sets. {.table .table .pedo}

With the ages unknown, rates and ages trade almost perfectly. Only `kf`,
held fixed, tells them apart, and it barely shows in a profile. Once
`kf` is unknown too the trade is exact
([`pg_time_symmetry()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_time_symmetry.md)):
the index has no bound, and only a prior keeps the estimate in place.

## Checked

For two unknowns the index has a closed form, with \\(c\\) the cosine
between the two columns: \\(\gamma = 1/\sqrt{1 - \|c\|}\\).

| Check                                                       |  Result |
|:------------------------------------------------------------|--------:|
| Jacobian against finite differences, largest gap            | 2.6e-09 |
| Fisher information against its definition                   |   exact |
| Collinearity index against singular values                  | 1.6e-14 |
| Two unknowns, against the closed form                       | 2.1e-14 |
| Smallest eigenvalue over the largest, `kf` and ages unknown |   1e-17 |

Numerical checks. {.table .table .pedo}

The answer is local: it holds near the parameter values given, for
errors small enough that the model is close to linear.

## Where next

[`pg_time_symmetry()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_time_symmetry.md)
names the blind direction;
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
estimates what this function says can be estimated;
[`vignette("parameters-identifiability")`](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.md)
goes further.

## References

- Brun R, Reichert P, Künsch HR (2001). Practical identifiability
  analysis of large environmental simulation models. *Water Resources
  Research* 37, 1015–1030. [doi](https://doi.org/10.1029%2F2000WR900350)
