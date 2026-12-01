# RustMix

RustMix is an open-source counterpart to **SuperMix**, the mixed-effects modeling program by Donald Hedeker,
Robert Gibbons, Stephen du Toit and colleagues (Scientific Software International). It has three parts:

1. **A careful analysis of SuperMix** ([docs/SuperMix-program-internals.md](docs/SuperMix-program-internals.md)).
   It covers what the program computes, how, and in which files, checked by running SuperMix 2.1's own engines on
   the Manual's and Primer's examples.
2. **`rustmix`, an R package** ([rustmix/](rustmix/)). It fits the same models, does the computing in Rust, and
   reads and writes SuperMix's files: spreadsheets (`.ss3`), model setups (`.mum`), syntax (`.inp`), data (`.dat`)
   and results.
3. **The RustMix app** ([app/](app/)), in the same design as HLMSteps. It follows SuperMix's workflow: open a
   spreadsheet or a model setup, set the model up (Configuration, Variables, Starting Values, Patterns,
   Advanced), run it, and read SuperMix-style output and results files. Every computation runs in the browser
   (WebAssembly) by `rustmix-core` ([core/](core/)), a pure-Rust port of the package's engines. There is a web
   version for the course server and `RustMix.exe` for Windows.

Where SuperMix is clearly wrong, RustMix doesn't copy the mistake. It fixes the problem and documents the
difference.

## Status (November 30, 2026)

- **Files:**
  - Readers and writers for `.ss3`, `.mum`, `.inp` and `.dat`.
  - Converting a `.mum` gives the syntax SuperMix's setup window writes, for all 13 example pairs.
  - The `.dat` files are byte-identical to SuperMix's.
- **Two-level models for categorical outcomes:** binary and binomial (logistic, probit, complementary log-log,
  log-log), ordinal (including threshold interactions and censored/survival data), nominal, Poisson (with
  exposure offset) and negative binomial.
  - Estimation is by adaptive Gauss-Hermite quadrature with exact Newton-Raphson steps, as SuperMix does it.
  - Design weights are supported.
  - Estimates, standard errors and deviances match SuperMix 2.1 on the Manual's and Primer's examples.
- **Continuous outcomes** (two- and three-level linear mixed models by Fisher scoring): −2lnL matches SuperMix
  on the Reisby, TVSFP, NESARC, Vonesh and MEPS examples.
- **Autocorrelated level-1 errors** in two-level continuous models (stationary AR(1), MA(1), ARMA(1,1),
  non-stationary AR(1), Toeplitz): AR(1), non-stationary AR(1) and MA(1) match SuperMix 2.1
  exactly (its non-stationary AR(1) runs over each person's own occasions; see the analysis, section 5).
- **Non-adaptive quadrature for count models:** SuperMix 2.1 uses a rule of its own there (nodes too close together,
  weights adding to less than 1); RustMix uses the usual rule and reproduces SuperMix's with `compat` (the app's
  "Reproduce SuperMix 2.1's non-adaptive rule for counts"); see the analysis, 4.2.
- **Three-level categorical models** (nested adaptive quadrature): binary and ordinal models match SuperMix 2.1;
  nominal models with the independent pattern fit SuperMix's shared-effect model (see the analysis, 4.4).
- **Population-average estimates** follow SuperMix 2.1's rule and match it on 157 of its 163 printed rows at
  its own estimates (the rest differ by 1e-4 in one survival model); where SuperMix is wrong (Poisson SE, negative
  binomial, nominal models with correlated effects) RustMix is correct and reproduces SuperMix with `compat`
  (see the analysis, 4.2).
- **Fit statistics, linear transforms and results files:** the statistics of the model without random effects
  (likelihood-ratio and Pearson chi-squares, including SuperMix's forms for counts, binomial, ordinal and nominal
  outcomes), scale estimates, SuperMix's TESTING OF TRANSFORMS tables (also from the setup file's Linear Transforms
  grid), and the results files of categorical and two-level continuous models in SuperMix's layouts.
- **Graphs and other programs' data:** SuperMix's data-based and model-based graphs in the app (as SVG), and
  Excel (.xlsx, .xls), OpenDocument, SPSS (.sav, .zsav) and Stata (.dta) data files.
- **Still open:** the Pearson chi-square of censored ordinal models, and the last 1e-4 of one survival model's
  population-average estimates (see the analysis, section 8).

## Layout

| Folder | Contents |
|---|---|
| `rustmix/` | the R package (R code, Rust core in `src/rust`, tests) |
| `core/` | `rustmix-core`: the file formats, engines, output and results files in plain Rust (no R), with tests against the R package and SuperMix |
| `app/` | the RustMix app (Dioxus, WebAssembly) and its Windows/Linux launcher |
| `docs/` | analysis of SuperMix; `docs/supermix/` holds SSI's SuperMix Manual and Primer |
| `examples/` | SuperMix's example files from SSI's public support page (see `examples/README.md`) |
| `validation/` | scripts that run SuperMix's engines under Wine and compare results, plus `supermix-runs/`, the reference results |

SuperMix's programs, installers and license key are not in this repository.
The Manual, the Primer and the example files are publicly available from SSI's SuperMix Support & Examples page:
https://vpg-ssi-support.atlassian.net/servicedesk/customer/portal/3/topic/be8b7113-7eb0-4b88-9385-539512804ef0/article/2949984
