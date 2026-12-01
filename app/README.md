# RustMix app

SuperMix's workflow in the design of the HLMSteps app: a menu bar, the open windows on the left
(Data sheet, Model setup, Output, Results files), the selected window on the right and a status
bar. Written in Rust with Dioxus 0.7.9 and compiled to WebAssembly. Every computation is done
in the browser by `rustmix-core` (`../core`), so the web version needs only a server for its
files, and nothing the user opens leaves the computer.

## The workflow

- **File → Open.** SuperMix spreadsheets (`.ss3`), or comma-, tab- or space-separated text with
  the names in the first row. To open a model setup (`.mum`), select it together with its
  spreadsheet. To open a syntax file (`.inp`), select it together with its `.dat` file, or open
  the `.dat` next. **Examples** has 19 of SuperMix's own example setups (SSI's public examples)
  with their spreadsheets.
- **Data sheet.** The spreadsheet, 100 records a page, with column letters as in SuperMix.
- **Model setup**, with SuperMix's tabs:
  - *Configuration:* model name, titles, level-2 and level-3 IDs, dependent variable type
    (continuous, binary, ordinal, nominal, count) and variable, its categories, cross-tabulation,
    link function (probit, logistic, complementary log-log, log-log), optimization method (MAP,
    adaptive or non-adaptive quadrature), quadrature points, convergence criterion, iterations,
    output type, empirical Bayes estimates, level-1/2/3 weights and missing-value codes.
  - *Variables:* fixed effects and random effects at levels 2 and 3, with the intercept.
  - *Starting Values:* fixed effects, thresholds, error variance, level-2/3 (co)variances and
    autocorrelation terms.
  - *Patterns:* a user-defined FixPat; the Cov2Pat and Cov3Pat types (correlated, independent,
    user-defined) and user-defined patterns.
  - *Advanced:* autocorrelated errors (AR1, NSAR1, MA1, ARMA11, general) with the time variable;
    Poisson or negative binomial with dispersion and an exposure offset; Bernoulli or binomial
    with a trials variable; model terms added or subtracted, right-censoring and threshold
    interactions for ordinal outcomes; the reference category for nominal outcomes.

  The syntax the setup writes is shown under the tabs.
- **Run** (the button, the Run menu or the setup window). The output follows SuperMix's
  layout. For categorical outcomes it has the model and data description, descriptive
  statistics, the model without random effects with goodness of fit, estimates with z and p,
  odds ratios with 95% intervals, the variances and covariances, the covariance and correlation
  matrices, the intracluster correlation and population-average estimates. For continuous
  outcomes it has the numbers of observations, descriptives, the fixed effects, −2lnL with AIC
  and BIC, the variance components and the matrices. The iteration history follows.
- **Results files.** For categorical models: `.est`, `.ba2`, `_res2.bay2` and `_params.acm` in
  SuperMix's layouts. For continuous models: `.est`, `_fixed.acm` and `_random.acm`. Each can be
  previewed and downloaded.
- **File → Save:** the model setup (`.mum`), syntax (`.inp`), data for the syntax (`.dat`), the
  spreadsheet (`.ss3`), the output (`.out`) and the results files.

Help → How RustMix differs from SuperMix lists the known differences. Screenshots are in
`screenshots/`.

## Checks

- `cargo test -p rustmix-core --release` compares the core with the R package `rustmix` (golden
  values from `core/tests/golden/dump_golden.R`, to 1e-6) and with SuperMix 2.1's output on
  SCHIZX1, aspart2, Reisby AR(1)/MA(1), tvb1 (three-level), REISBY1/2/4, TVSFP2, nesarc_poi2,
  SCHIZX2 and sdhouse. It also checks file round trips (`.mum` → `.inp` equals SuperMix's own
  syntax file).
- `cargo run --release -p rustmix-core --features parallel --example validate` fits every
  example setup and compares −2lnL with SuperMix's output.
- `app/tests/drive.py` drives the web build in headless Chrome (Playwright). It opens examples,
  files from disk and a model built by hand in the setup window, runs them and checks the
  numbers shown (for example SCHIZX1: −2lnL 3402.75922 and SuperMix's printed rows).

## Build

```
rustup target add wasm32-unknown-unknown x86_64-pc-windows-gnu
cargo install dioxus-cli --version 0.7.9
cd app && dx build --platform web --release --features web
# the files: ../target/dx/rustmix-app/release/web/public
cargo build --release -p rustmix-local                                   # Linux launcher
cargo build --release -p rustmix-local --target x86_64-pc-windows-gnu    # Windows (MinGW linker)
```

`RustMix` (the launcher, `launcher/`) serves the `public` folder next to it on 127.0.0.1 on a
free port and opens the browser. `RustMix --no-browser --port 8090 PATH` serves PATH on a fixed
port. The Windows download is `RustMix.exe` with the `public` folder beside it.

## Deploy note: the Lightsail server

The app is a set of static files, so any web server can serve it. It needs no R and no sign-in.
On the course server, next to HLMSteps and OpenMMWS:

1. Copy the zip up and unpack it: `cd ~ && unzip -oq rustmix-app.zip -d rustmix-app`.
2. Put the files where Caddy can read them:
   `sudo mkdir -p /srv/rustmix && sudo cp -r ~/rustmix-app/web/public/. /srv/rustmix/`.
   If Caddy runs in Docker, mount `/srv/rustmix` into the container.
3. Add a site to the Caddyfile and reload Caddy:

   ```
   rustmix.3-19-25-47.sslip.io {
       root * /srv/rustmix
       try_files {path} /index.html
       file_server
   }
   ```

Alternatively, run the launcher on the server (`RustMix --no-browser --port 8092
~/rustmix-app/web/public`; it listens on 127.0.0.1 only) and use `reverse_proxy
127.0.0.1:8092`. Nothing is computed or stored on the server.

## Not yet

- The unidimensional covariance pattern (fitted as correlated).
- Transforms.
- SuperMix's graphics.
- Scale estimation (deviance/Pearson) for count and binomial models.
- Empirical Bayes files for continuous models.
- Excel, SPSS and Stata files (save them as .csv first).
- Population-average estimates for nominal outcomes.
- SuperMix's Pearson chi-square for ordinal and nominal outcomes.

Large three-level nominal models are slow in the browser because their scale gradients are
numerical. NHIS with three levels takes about 7 minutes natively.
