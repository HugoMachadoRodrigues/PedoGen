# pg_fit_dpl(): learn rates from soil-forming factors

**In one line.** Instead of one set of rates per site, it fits one
function that turns the climate of any site into its rates, by gradient
descent through the soil simulator.

\
`m`` ``<-`` `[`pg_fit_dpl`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)`(``obs``, ``grid``, ``age``, ``site``, ``covariates``, learn ``=`` ``"ks"``, forcing ``=`` ``forcing``)`\
`m``$``net``         ``# the fitted function: intercept, weights`\
`m``$``estimates``   ``# the rates it gives to each site`\
`m``$``loss``        ``# the loss at each iteration`

## The equations

The covariates \\(x_s\\) of site \\(s\\) are standardised over the
sites. Each learned parameter \\(\theta_k\\) is a function of them on an
unconstrained scale \\(u\\):

\\\[ u_k(s) = u\_{k0} + g_k(\tilde x_s) + \delta\_{ks}, \qquad g(\tilde
x) = \begin{cases} \tilde x^\top W & \texttt{hidden = 0} \\\\
\tanh(\tilde x^\top W_1 + b_1)\\,W_2 & \texttt{hidden \> 0,} \end{cases}
\qquad \tilde x = \frac{x - \bar x}{s_x}. \\\]

A link brings it to the physical scale, \\(\theta_k = e^{u_k}\\) for a
rate and \\(\theta_k = 1/(1 + e^{-u_k})\\) for a fraction. The simulator
\\(\mathcal{S}\\) gives the horizons \\(\hat y_i =
\mathcal{S}(\theta(s), t, \text{forcing})\\), and the loss is the
negative log posterior, up to a constant:

\\\[ \mathcal{L} = \frac12\sum_i\left(\frac{\ln \hat y_i - \ln
y_i}{\sigma}\right)^2 + \frac12\sum_k\left(\frac{u\_{k0} -
u\_{k0}^{\mathrm{start}}}{\sigma_0}\right)^2 +
\frac12\sum\left(\frac{W}{\sigma_W}\right)^2 +
\frac12\sum\_{k,s}\left(\frac{\delta\_{ks}}{\sigma\_{\mathrm{site},k}}\right)^2
. \\\]

Adam lowers it with the gradient \\(\partial\mathcal{L}/\partial W\\),
which comes back through every time step of the simulator. Each
iteration uses all profiles of all sites; there are no minibatches.
Latent ages (`fit_age`) and latent parent clay (`fit_clay`) add one
Gaussian term each.

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(\sigma\\) | error of the log of a horizon | – | 0.1 |
| \\(\sigma_0\\) | prior sd of the intercepts and shared parameters | – | 2 |
| \\(\sigma_W\\) | prior sd of the weights, per sd of a covariate | – | 1 |
| \\(\sigma\_{\mathrm{site}}\\) | prior sd of the site deviations \\(\delta\\) | – | none fitted |
| `hidden` | units of the hidden layer; 0 is a linear map | – | 0 |
| `iter`, `lr` | iterations and step of Adam | – | 300 and 0.05 |

Symbols. {.table .table .pedo}

## What it looks like

Two synthetic worlds with ten sites from 1 to 28 °C, one soil of 5000
years each. The decay rate of the slow carbon, \\(k_s\\), depends on
temperature. The fit sees only the carbon of the horizons, with an error
of 10 %.

\
`# a linear map`\
`m1`` ``<-`` `[`pg_fit_dpl`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)`(``obs1``, ``g``, age ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``5000``, ``S``)``, site ``=`` ``1``:``S``,`\
`                 covariates ``=`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``temp``)``, learn ``=`` ``"ks"``,`\
`                 shared ``=`` `[`character`](https://rdrr.io/r/base/character.html)`(``)``, fit_initial ``=`` `[`character`](https://rdrr.io/r/base/character.html)`(``)``, forcing ``=`` ``f``,`\
`                 steps ``=`` ``15``, iter ``=`` ``60``, lr ``=`` ``0.1``)`\
`m1``$``loss``[`[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``5``, ``20``, ``60``)``]`\
`#> [1] 1889.24417  191.05594   70.85126   40.89918`

![The learned function against the true one it never
saw.](pg_fit_dpl_files/figure-html/figure-1.png)

The learned function against the true one it never saw.

## In numbers

| True relation | Function | Unknowns | Misfit, \\(\overline{r^2}/\sigma^2\\) | Error of \\(k_s\\) (%) |
|:---|:---|---:|---:|---:|
| Exponential | linear | 2 | 0.8 | 1.9 |
| Optimum | linear | 2 | 37.7 | 79.6 |
| Optimum | network | 13 | 1.3 | 2.5 |

How well each function is learned. {.table .table .pedo}

The misfit is the mean squared error of the log carbon over
\\(\sigma^2\\). Near one, only the noise of the measurements is left.

## Checked

The loss is computed again outside the function from the equation above,
for a short fit that also has a shared parameter and site deviations.

| Check                                               |     Result |
|:----------------------------------------------------|-----------:|
| Loss against the equation, relative difference      |    2.2e-16 |
| Site deviations sum to zero                         |    5.6e-17 |
| Factor of the rate for 10 °C more, true and learned | 1.82, 1.85 |

Numerical checks. {.table .table .pedo}

## What it cannot do

A function of climate needs many climates. On five real chronosequences
the model without a learned effect of climate (`climate = FALSE`)
predicted a site left out as well, or better: see
[`vignette("dpl")`](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.md).
The fit returns the most probable function, not its uncertainty.

## Where next

[`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)
applies the function to a new site,
[`pg_parent_clay()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_parent_clay.md)
and
[`pg_topsoil_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_topsoil_input.md)
add what a sample tells of it, and
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
fits the rates of one site.
[`vignette("dpl")`](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.md)
has the real data.

## References

- Kingma DP, Ba J (2014). Adam: a method for stochastic optimization.
  *arXiv*. [doi](https://doi.org/10.48550%2FarXiv.1412.6980)
- Shen C, Appling AP, Gentine P, et al. (2023). Differentiable modelling
  to unify machine learning and physical models for geosciences. *Nature
  Reviews Earth & Environment* 4, 552–567.
  [doi](https://doi.org/10.1038%2Fs43017-023-00450-9)
- Tsai WP, Feng D, Pan M, et al. (2021). From calibration to parameter
  learning: harnessing the scaling effects of big data in geoscientific
  modeling. *Nature Communications* 12, 5988.
  [doi](https://doi.org/10.1038%2Fs41467-021-26107-z)
