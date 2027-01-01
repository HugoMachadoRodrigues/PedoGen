# Contributing to PedoGen

Questions, soils and code are welcome.

| You have | Do this |
|----|----|
| A bug | Open an issue with a small example that shows it |
| A question about your profiles | Open an issue with the horizon table, or a piece of it |
| Dated soils to add to the tests | Open an issue with the source and the licence of the data |
| A new process or a change of an equation | Open an issue first, so that the equation is agreed on before the code |

## How the code is organised

- `design/design.md` is the contract between the equations and the code.
  A change of an equation starts there.
- Every state is a torch tensor `[profiles, layers]` in double
  precision. Use only differentiable torch operations inside a step.
- Every process conserves mass, and a test proves it.

## Before a pull request

\
`devtools``::`[`document`](https://devtools.r-lib.org/reference/document.html)`(``)`\
`devtools``::`[`test`](https://devtools.r-lib.org/reference/test.html)`(``)`\
`devtools``::`[`check`](https://devtools.r-lib.org/reference/check.html)`(``)`

- Add a test for every new behaviour, and an entry in `NEWS.md`.
- A new exported function needs a help page with a runnable example and
  an article in `vignettes/articles/`, built on `vignettes/_style.R`.
- Figures say what they show in their title; captions take one short
  sentence.
