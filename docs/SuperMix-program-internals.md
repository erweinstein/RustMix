# SuperMix internals: what the program does, and how we check it

Working notes for RustMix, an open-source re-implementation of SuperMix (Scientific Software International, released 2008), which combines Hedeker and Gibbons's mixed-effects programs MIXREG, MIXOR, MIXNO and MIXPREG in one application (SSI's SuperMix page, https://ssicentral.com/?p=13, checked Dec 2, 2026). Each claim below was checked by running SuperMix's own computing engines on the example files, or by recomputing a printed number independently. Where we haven't pinned something down yet, the note says so.

Last updated: December 2, 2026.

## 1. Sources

| Item | What it is |
|---|---|
| `SuperMix21StudentSetup.exe` | SuperMix 2.1 student edition installer (2011) |
| `SuperMix.zip` | `SuperMix.exe` (GUI, 32-bit, built Oct 2017), `SuperMixSetup.exe` (2011), and the computing engines `mixrega.exe` and `mixregb.exe` (64-bit Intel Fortran console programs, built Mar 2017). It also has a license key file; that file is never copied anywhere. |
| SuperMix Manual (`SuperMix_Manual.pdf`, 737 pages) | Chapter 2: the windows. Chapters 3–8: examples by outcome type. Chapter 9: the syntax. Chapter 10: the theory. |
| SuperMix Primer (`Supermix_Primer.pdf`) | Shorter examples. |
| Hedeker's lecture notes | Eight lectures with SuperMix examples (binary, ordinal/nominal, count, survival, continuous), which SSI posts as "Additional material". From his classes there are also Lectures 7 and 10 with Stata code. |
| Example sets | `SuperMix_all_examples_m.zip` (the Manual's examples) and `SuperMix_all_examples-3.zip` (the Primer's). Both are in `examples/` in the RustMix repository, with notes on where they came from. |

The Manual, the Primer and the example files are all public, with no login, on SSI's SuperMix Support & Examples page (https://vpg-ssi-support.atlassian.net/servicedesk/customer/portal/3/topic/be8b7113-7eb0-4b88-9385-539512804ef0/article/2949984). The Manual, the Primer and Hedeker's lecture notes (the page's "Additional material") are in the RustMix repository under `docs/supermix/`.

The installers, the engines and the key stay out of the repositories. The Manual, the Primer, Hedeker's lecture notes, the two example sets and the outputs SuperMix's engines produce from them are included.

## 2. Components and batch runs

- **`SuperMix.exe`** is the GUI: the spreadsheet, the model-setup window, graphs and output viewing. Running a model does three things: the GUI writes the data as a tab-separated `.dat` file, writes the model as a syntax file (`.inp`), and runs an engine on it.
- **`mixrega.exe`** ("SuperMix Module for Categorical Outcomes") fits binary/binomial, ordinal, nominal and count models.
- **`mixregb.exe`** fits continuous (normal) outcomes. Its keyword table includes IGLS, MAP, OLS and ML methods and autocorrelated errors.
- The GUI also names `MIXREGAS.EXE` and `MIXREGBS.EXE`, which are the student-edition builds.
- **Batch use:** `mixrega input.inp output.out` (the usage string is `Usage: %s input_file output_file`).
  - The engine writes to the input file and to temporary `*.tmp` and `*TMP.RAWFILE` files beside it. A read-only input file stops it with `forrtl: severe (47): write to READONLY file`.
  - It also writes `name.est`, `name.ba2`, `name_res2.bay2` (with `Bayes=Cov_Means`) and `name_params.acm`.
- **Our runner:** `validation/sm-batch.sh ENGINE DIR INPUT OUTPUT` runs an engine under Wine in the `hlm-desktop` Docker image, with no network.
- **Reproducibility check:** the 2017 engines reproduce the 2010 example outputs to the last printed digit, apart from rounding in the fourth decimal for a few models fitted by quadrature.

## 3. Files

### 3.1 `.ss3` spreadsheet (binary)

- **Header:** 20 bytes: a 4-byte tag, a u16, a u16 (25), a u32 (14), a u32 (number of columns) and a u32 (number of rows).
- **Records:** a stream of `u16 type, u16 length` records (the length counts the 4-byte record header), little-endian:

| type | content |
|---|---|
| 0x37 | number: u16 0, u32 column (from 1), u32 row (from 1), f64 |
| 0x38 | text: u16 0, u32 column, u32 row, NUL-terminated text. Row 0 holds the column names as `(A)_Name`. |
| 0x5b, 0x60 | column display settings (width and number format). Column 0 is the whole sheet. |

- Empty cells have no record. `read_ss3()` reads all 29 example spreadsheets, and a file written by `write_ss3()` reads back identically (checked on the survival example). Whether the GUI accepts our written files, given its header checksum bytes, hasn't been tested yet.

### 3.2 `.dat` (written by the GUI for the engines)

- Tab-separated, CR-LF line ends, one line per spreadsheet row, columns in spreadsheet order, plus a trailing column of ones named `intercept`.
- Numbers are written in their shortest form (1.4142, 3476.6668064).
- `write_dat()` reproduces the GUI's `.dat` files byte for byte (all 13 example pairs).

### 3.3 `.mum` model setup (INI)

- **Sections:** `[Main]`, `[Configuration]`, `[Variables]`, `[StartingValues]`, `[MissingValues]`, `[Patterns]`, `[Advanced]` and `[Transforms]`.
- **Columns** are referred to by number (from 1) in the spreadsheet named in `[Main] DataFile`.
- **Choices:**
  - `OptMeth`: 0 MAP, 1 ADAP, 2 NADAP.
  - `FuncModel` (link): 0 probit, 1 logistic, 2 complementary log-log, 3 log-log.
  - `DistModelCount`: 0 Poisson, 1 negative binomial.
  - `DistModelBinary`: 0 Bernoulli, 1 binomial.
  - `WriteBayes`: 1 means `Bayes=Cov_Means`.
  - Pattern types: 0 correlated, 1 independent, 2 unidimensional, 3 user-defined.
  - `RefCat`: 0 first, 1 last.
  - `ModelTerms`: 0 subtract, 1 add.
  - `TimeOffset`/`OffsetCol` give the count model's offset.
  - `ExpVarInter` plus `ExpVarExts` give the ordinal threshold interactions.
  - `Starting=1` makes the starting values be used. Otherwise they're kept in the file but not written to the syntax.
- **Categories** are taken from the data (sorted distinct values other than the missing codes), not from `DepVarCats`.
- `read_mum()` + `write_inp()` reproduce the GUI's syntax file for all 13 example pairs, apart from the folder in `DataFile`.
- **The `[Transforms]` tables** (`ExpVar`, `Random2`, `Random3`, `Thresholds`, `Interactions`, each with a `Num…` count) are "number of transforms, 1, rows, 3", then the grid's cells column by column, one column per transform with `rows` cells (a blank cell is 0). Decoded on the Manual's smkbcd2, whose two transforms (SexM + SexTC, SexM + SexTD; Manual Table 8.8) sit in an 8-row `ExpVar` grid. The grid can have more rows than the model has parameters (schizx2's has 8 for 3 predictors). The setup window reads each column with the model's own count, not the grid's, so a grid with more rows than that shifts every column after the first (problem 9).

### 3.4 `.inp` syntax

- Chapter 9 of the Manual documents the commands. Commands end with `;`, `Model` and `Options` come first, and names with special characters are quoted (`'Tx*SWeek'`).
- The GUI writes them in a fixed order:
  1. Model, Options, Link, Distribution, Dispersion or Scale, ThRandom2
  2. Varnames, Title1, Title2, DataFile
  3. Level2ID, Level3ID, Dependent, Categories, Crosstab, MeansTable, Dependent_Miss, Global_Miss
  4. Predictors, L1–L3Random
  5. FixPatType, FixPat, Cov2PatType, Cov3PatType
  6. Offset, AutoCor, and the transforms
- The spelling of keywords and values is inconsistent: `Distribution=nbin;` but `Distribution=Poi;`, `Method=ADAP`, `RefCat=first`.

### 3.5 Results files

- **`.est`:** one line per parameter (name, value to 6 decimals). The fixed part comes first, then `ScalFac`, then `VarCov( r, s) Level-2`.
- **`.ba2`:** one line per unit and random effect: ID, effect number, EB mean, posterior variance, effect name.
- **`_res2.bay2`:** level-3 ID, level-2 ID, then the EB means and posterior (co)variances.
- **`_params.acm`:** the lower triangle of the free parameters' covariance matrix (equality-constrained and fixed parameters left out), ten values to a line in Fortran's G15.6 format, in the engine's parameter order (thresholds first for ordinal models; for nominal models with the independent pattern, category by category: its fixed effects, then its level-2 and level-3 variances), then a table of their standard deviations.
- **Layouts** (categorical engine, CR-LF line ends): `.est` lines are a space, the name in 24 columns and the value in F19.6, with the regression coefficients first, then `ScalFac`, the level-2 (co)variances as `VarCov( r, s) Level-2` (lower triangle by rows), and the thresholds last. `.ba2` lines are the ID (F15.2), the effect's number (I8), the EB mean and posterior variance (F13.7 each) and the effect's name in 16 columns after two spaces. `_res2.bay2` has a header line, then one line per unit: the level-3 ID (1.00 in two-level models) and level-2 ID (F15.2 each), the EB means and the lower triangle of the posterior covariance (F15.6 each). The continuous engine writes `.EST`, `.BA2`, `_fixed.acm` and `_random.acm`, with upper-case extensions, in other layouts: `.EST` lines are a space, the name in 24 columns and F9.5 (`ScalFac` in F8.5), with no variance terms; `.BA2` lines are F15.2 (ID), I10 (effect), G15.5 (EB mean), G15.5 (posterior variance), 2X and the name in A16, written even with `Bayes=No`. The EB means are Φ Z′V⁻¹(y − Xβ̂) and the variances the diagonal of Φ − ΦZ′V⁻¹ZΦ (REISBY1: 1.0298 and 4.0414 for the first patient's intercept). rustmix writes these four for two-level models, the same to the last digit apart from rounding (checked Dec 1), and `.BA2` and `.BA3` for three-level ones (section 5).
- **rustmix:** `smx_write_results()` writes all four for two-level categorical fits in these layouts. On the NIMH ordinal model every file has SuperMix's layout byte for byte (digits aside), and the values agree to 2 × 10⁻⁴ (SuperMix stops a little earlier). With non-adaptive quadrature (`Method=NADAP`, e.g. the Primer's San Diego housing model) SuperMix's EB means and variances differ from the adaptive ones (0.458 against 0.907 for the first unit), while with `Method=ADAP` they agree with rustmix's to 10⁻⁴; non-adaptive EB estimates use the non-adaptive nodes, which sit far from a unit's posterior when it is concentrated.

## 4. The categorical engine (mixrega)

### 4.1 Models

Linear predictor: η = x′β + z′v (+ log offset), with v ~ N(0, Φ) at level 2 (and level 3).

| Outcome | Model |
|---|---|
| binary / binomial | P(y = 1) = F(η); links logistic, probit, complementary log-log, log-log |
| ordinal | P(y ≤ c) = F(γ_c − η) (`ModelTerms=subtract`, the default) or F(γ_c + η) (add). Threshold interactions apply to thresholds 2…C−1. With a censor variable there are C thresholds, and a censored record contributes 1 − F(γ_c − η). |
| nominal | baseline-category logits, the first or last category as reference. Each non-reference category has its own coefficients and random effects, so q random effects become q(C−1), with one covariance matrix over all of them. |
| Poisson | log link. **The offset variable enters as log(offset)** (an exposure). Checked: the ASPART model with offset NTDays matches only with the log. |
| negative binomial | Var = μ + αμ², with α **fixed** at the `Dispersion` value (not estimated). Checked against runs with α = 1 and α = 0.5. |

### 4.2 Estimation

1. **The model without random effects** is fitted first and printed (with likelihood-ratio and Pearson chi-squares). It keeps the `FixPat` ties (San Diego housing: both SECT8T2 coefficients 0.600324), though its degrees of freedom count the tied coefficients separately (1273 = 1289 − 16).
   - **Count models** (checked Dec 1 on ASPART with and without offset, NESARC unweighted and weighted, and negative binomial runs with α = 1, 0.5 and 0.0001): the "Likelihood Ratio Chi-square" is the deviance against the saturated model, 2 Σ w [y ln(y/μ) − (y − μ)] for the Poisson and 2 Σ w [y ln(y/μ) − (y + 1/α) ln((1 + αy)/(1 + αμ))] for the negative binomial, not −2lnL as for the other outcomes. The "Log Likelihood" leaves out the ln y! terms for the Poisson (Σ w (y ln μ − μ): ASPART −96.1547) but is the full log-likelihood for the negative binomial; AIC and the Schwarz criterion are computed from it. rustmix prints all of these as SuperMix does, to every digit.
   - **Binomial outcomes** (`Distribution=bin` with `NTrials=`; checked Dec 1 on simulated data, 120 units of 4 records with 3 to 11 trials, and on four small data sets): −2lnL includes the binomial coefficients ln C(n, y) (1668.95679 in both programs; rustmix had left them out), the likelihood-ratio chi-square of the model without random effects is the binomial deviance (966.9600), and its log-likelihood is the full one (−945.8591). Its "Pearson Chi-square" is Σ n (y − p)²/(p(1 − p)), the count y compared with the probability p (the Bernoulli form, weighted by n): 194,795.55 where the usual Σ (y − np)²/(np(1 − p)) gives 815.52. Found on intercept-only data sets with all n = 5, all n = 2 and n from 1 to 4 (5389.73, 340.00 and 1421.42, each exactly n (y − p̂)²/(p̂(1 − p̂)) summed; with n = 1 both forms give N). With either scale choice SuperMix also multiplies the standard errors of the model without random effects by (that chi-square/(N − q))^(1/4), q the random-effects model's free parameters (0.0491 → 0.2208), and leaves those of the random-effects model alone (problem 12). rustmix prints the usual Pearson statistic and doesn't rescale; with `compat` it does both as SuperMix does.
   - **Scale** (`Scale=deviance` or `pearson`; Poisson and binomial models, Manual 10.2.10): SuperMix prints "SCALE" with φ = √(χ²/d), d = N − the model's number of free parameters (115 for ASPART's random-intercept model), after the table of estimates of both models, with a note on which statistic it used. The standard errors aren't rescaled. Both choices give the same value, √(244.2857/115) = 1.4575, the deviance's, although the note for `pearson` says Pearson (√(248.2346/115) = 1.4692; problem 11). rustmix prints the same lines, with the Pearson chi-square when asked for it unless `compat`.
   - **Pearson chi-square** (solved Dec 1): binary, Σ (y − n p)²/(n p(1 − p)); counts, Σ (y − μ)²/Var(y). For ordinal and nominal outcomes SuperMix adds a binary Pearson term (I_k − p_k)²/(p_k(1 − p_k)) for each category but one: the last for ordinal outcomes, the reference for nominal ones, where I_k is 1 if the record is in category k. Checked at SuperMix's own estimates, run without random effects to get them to 6 decimals: SCHIZX1 4426.4753 against 4426.4742 (the multinomial Σ (I_k − p_k)²/p_k gives 4490.37, the sum over cumulative splits 4440.37), San Diego housing 2583.7076 against 2583.7078. rustmix's fits converge a little further than SuperMix's, so its values differ in the first or second decimal (SCHIZX1 4426.54, TVOS 4830.33 against 4830.23, NIHS1 19276.81 against 19276.40). **Ordinal models with a censor variable (solved Dec 2):** SuperMix computes both fit statistics as if the outcome were uncensored: C categories with C − 1 thresholds, a censored record counted in its own category, q_k = F(γ_k + η) − F(γ_{k−1} + η) and q_C = 1 − F(γ_{C−1} + η), likelihood-ratio chi-square = −2 Σ ln q_y and Pearson = Σ Σ_{k<C} (I_k − q_k)²/(q_k(1 − q_k)). But the model has C thresholds, and the parameters are read as if it had C − 1: the first coefficient is taken from the last threshold, each later coefficient from the one before it, the last coefficient is unused, and threshold interactions are left out. That is a bug. Found on constructed data (34 records, no covariate: Pearson 133.8753 and LR 99.4294 reproduced at SuperMix's estimates; with one covariate, 242.0580 and 187.4452, where the covariate's effect read was SuperMix's Threshold4, 0.053123) and confirmed on suspend1 (7574.4968 and 5096.2031) and smkccd1 (5409.1431 and 3947.7407, with interactions left out). Both statistics come from the model without random effects: the printed values are the same with and without SuperMix's L2Random. rustmix reproduces them under compatibility; otherwise it gives −2 ln L and the Pearson chi-square with the right coefficients (censored records in their own category, probabilities from all C thresholds).
2. **Starting values** come from the MAP procedure (Manual 10.4): posterior modes of v, β given the modes, and Φ from the modes and their curvature, repeated.
3. **Marginal ML by Gauss-Hermite quadrature.**
   - The parameters are β (with thresholds first for ordinal models) and the non-duplicated elements of Φ, row-wise. **Φ itself** is the parameter, not a Cholesky factor.
   - Steps are Newton-Raphson with the exact Hessian (Manual 10.106–10.107, i.e., Louis' identity: posterior means of the second derivatives plus the posterior covariance of the scores), with step-halving. The iteration log shows F_old, F_new, the gradient norm and the number of step-halvings.
   - Convergence: the largest absolute change in the parameters falls below `Converge`.
4. **Adaptive quadrature** (`ADAP`, the default) centres each unit's nodes at the posterior mean of v and scales them by √2 times the Cholesky factor of the posterior covariance, both from the previous iteration (Manual 10.3.7). `NQuadPTS` is the number of points per dimension.
5. **Standard errors** are the square roots of the diagonal of the inverse of minus the Hessian at the estimates, in the Φ parameterization. They match SuperMix to all printed digits, e.g., NIMH ordinal: 0.3318, 0.2900, 0.2750, 0.3137, 0.1308, 0.1527 and 0.4651 for the variance.
6. **Design weights** are rescaled to sum to the number of units at their level. Checked: the NESARC weighted Poisson and probit models match only with level-1 weights scaled to sum to N.
7. **Statistics:**
   - −2lnL.
   - AIC = −2lnL + 2k.
   - Schwarz criterion = −2lnL + k ln N, where **N is the number of level-1 records**. Checked: 3454.41665 − 3402.75922 = 7 ln 1603.
   - z = estimate / SE, with two-sided p-values, including for the variances.
   - Odds ratios (and event-rate ratios for counts): exp(b), with interval exp(b ± 1.96 SE).
   - ICC for logistic models: σ²/(σ² + π²/3).
8. **Population-average estimates (solved Dec 1).** SuperMix marginalizes as Hedeker, du Toit, Demirtas & Gibbons (Biometrics, 2018) describe: each record's marginal probability (or mean), its link transform, and least squares of those values on X. The details, found by runs on simulated data and checked on every example with a population-average table:
   - **The integral** uses a fixed 6-point Gauss-Hermite rule, whatever `NQuadPTS` and the method, non-adaptive over N(0, Φ). That explains the intercept-only puzzle: −0.0969 is the 6-point value (the exact integral gives −0.0994).
   - **Several random effects:** a 6^q product rule over the directions of Φ's Cholesky factor, not a 1-D rule over z′Φz (the two agree in the limit, not with 6 points).
   - **Least squares** over all records, unweighted.
   - **Standard errors:** the delta method over the fixed effects and the elements of Φ, with the model's covariance matrix.
   - **Ordinal outcomes:** the slopes and the first threshold come from the first cut point (a binary model); each later threshold, and its threshold-interaction terms, from its own cut point with the slopes held there.
   - **Poisson:** β₀ + σ²/2, the other coefficients unchanged. SuperMix's SE takes the derivative with respect to σ² as 1, not ½ (problem 7).
   - **Negative binomial:** SuperMix prints the unit-specific estimates and SEs unchanged (problem 7).
   - **Nominal outcomes** (SuperMix prints the table only for the independent pattern or with a `FixPat` that ties parameters): one standard-normal effect θ per random term, shared by the categories, with category c's effect √Φ_cc θ; the marginal probabilities of all categories from it, then least squares of log(P̄_c / P̄_ref) on X for each contrast. For the independent pattern's shared-effect model (4.4) that is the model itself. With correlated effects it treats them as perfectly correlated whatever Φ's correlations (problem 8). For the SEs SuperMix reads its covariance matrix of the free parameters as if it were laid out category by category (the category's fixed effects, its level-2 variances, its level-3 variances), the shared-effect model's layout. For San Diego housing (correlated, with a tie) that misreads it: the second contrast's intercept is given the row of its SECTION8 coefficient, Φ₁₁ the row of that intercept, and so on (problem 8). Found with simulated runs and checked by searching over the possible index maps: only this one reproduces the printed SEs.
   - **Checks:** at SuperMix's own estimates and covariance matrix (`core/examples/pa_check.rs` with `AT_SM=1`), 157 of the 163 printed rows agree to every digit, including all binary models (logit, probit, complementary log-log), all count models, all ordinal models but one, San Diego housing (16 rows) and the three-level NIHS1 (42 rows). The exception is the smoking-onset survival model with threshold interactions (smkccd1), where 6 rows differ by 10⁻⁴ (σ² = 0.002 there). **Still open.**
   - **rustmix** uses this procedure. Where SuperMix is wrong (problems 7 and 8), rustmix gives the correct values by default and SuperMix's with `spec$compat = TRUE` (in the app: the "Reproduce SuperMix 2.1's…" box on the Configuration tab for count and nominal models). The routine in `mixrega.exe` is function 0x14008d250 (it prints "BETA_PopAve").
   - **Non-adaptive quadrature for counts (solved Nov 30, late evening).** For count models SuperMix's `NADAP` doesn't use Gauss-Hermite against the random effects' distribution. It takes the Gauss-Hermite nodes x_i (for the weight e^(−x²)) as if they were points of the standard normal, without the factor √2, and weights them w_i e^(x_i²) φ(x_i): for unit j, ∫ f_j(v) φ(v; 0, Φ) dv ≈ Σ_i w_i e^(x_i²) φ(x_i) f_j(L x_i), with L the Cholesky factor of Φ. That is the adaptive formula with centre 0 and scale 1/√2 where the prior's scale (1) belongs. The rule converges as points are added, but its weights don't sum to 1: 1/√2 with one point, 0.908 with two. Found by running the ASPART model at 1, 2, 3, 5, 10, 20 and 40 points. With 1 point SuperMix's fixed effects are the Poisson GLM's and its −2lnL is the GLM's 462.323 plus 2·27·log √2 = 481.038, as printed. With 1 to 3 points the variance estimate collapses toward 0 (0.0003, 0.0001, 0.045). The rule gives every printed −2lnL at SuperMix's own estimates: 481.038, 467.476, 446.261, 408.518, 406.658, 406.349 and 406.354. Binary, ordinal and nominal `NADAP` runs use the usual rule (plain Gauss-Hermite, centre 0, scale chol(Φ)).
     - **The iterations.** As with adaptive quadrature, SuperMix holds the nodes fixed within a Newton step (at chol(Φ) of the current estimates) and moves them after it. Its estimates are where the score with the nodes held is zero, not the maximum of the rule's likelihood, which is somewhat higher elsewhere. rustmix had moved the nodes inside its line search, which stopped short of that point with few points. It now holds them as SuperMix does, which leaves the binary, ordinal and nominal matches as they were.
     - **rustmix.** The usual rule is the default. `spec$compat = TRUE` (in the app: "Reproduce SuperMix 2.1's non-adaptive rule and population-average estimates for counts", Configuration tab) gives SuperMix's: ASPART 406.34904 against 406.34905, the offset model (`aspart2`) 404.83069 against 404.83040. With 5 points rustmix's fit, at the fixed point of the same iterations, gives 408.558 (tighter convergence) or 408.555 (`Converge=0.0001`) against SuperMix's 408.518. SuperMix stops 0.04 short: its score with the nodes held is still 0.046 for the intercept. With the usual rule rustmix gives 406.32475 at 20 points. The fit's notes say which rule was used.

9. **Linear transforms** (`TransformNames`, then `Transf_Start= name; FixTransf= …; Cov2Transf= …; ThreshTransf= …; Transf_End= name;` for each; also `Cov1Transf`, `Cov3Transf` and `FixbyThresh` for threshold interactions). The printed table lists every parameter in the engine's order (thresholds, regression coefficients, then the variances as `Var(intercept)`) with each transform's coefficients, then the transform's estimate c′θ, its SE √(c′Vc) with the model's covariance matrix, z and the two-sided p-value ("Exceedence Pobability", sic). With population-average estimates the same table follows for them (no variance rows). Checked Dec 1 on SCHIZX1 with three transforms of our own (thresholds, slopes, and threshold + slope + variance): rustmix gives the same layout and the same estimates and SEs (to SuperMix's stopping), and the same on the Manual's smkbcd2. The population-average transforms' estimates agree too, and for the binary smkbcd2 so do their SEs, but for ordinal models SuperMix's SEs don't follow from the covariance matrix behind its own population-average SEs (problem 10). rustmix uses c′Wc with that matrix W.

### 4.3 Checks against SuperMix (two-level models)

All 2-level categorical examples are fitted with rustmix's Rust engine and compared with −2lnL from SuperMix 2.1's engine.

- **Same to the printed digits:**
  - NIMH ordinal (logistic; probit with one and two random effects)
  - TVSFP ordinal
  - NESARC Poisson (unweighted and weighted)
  - NESARC weighted probit
  - ASPART Poisson with offset
  - ASPART negative binomial (α = 1)
  - NIMH binary
  - San Diego housing (nominal)
- **Within 0.0006 to 0.0033:**
  - smoking-onset survival models (binary and ordinal)
  - NIMH ordinal with interactions
  - IMPS79 nominal

  In all but one of these, our likelihood is the higher one, so SuperMix stops slightly short of the maximum under its convergence rule.
- **Non-adaptive quadrature (`NADAP`)** for counts uses SuperMix's own rule (4.2). With it, ASPART (20 points) and the offset model match SuperMix. The binary, ordinal and nominal `NADAP` examples (TVOS, suspend1, SCHIZX1, San Diego housing) match within 0.0033 with the usual rule.

### 4.4 Three-level models (checked Nov 30)

- **Likelihood:** f(y_k) = ∫ g(v₃; Φ₃) ∏_j [∫ g(v₂; Φ₂) ∏_i f(y_kji | v₂, v₃) dv₂]^{w₂} dv₃ (Manual 10.3), by nested quadrature. rustmix (`src/rust/src/glmm3.rs`) uses nested adaptive Gauss-Hermite quadrature: outer nodes at each level-3 unit's posterior mean and covariance, inner nodes at each level-2 unit's marginal posterior mean and covariance, with the exact gradient and Hessian by Louis' identity at both levels. A trial point's nodes are re-centred before its likelihood is compared (with nodes left at the previous point's posterior, a 10-point rule was several units off when Φ₂ was nearly singular).
- **Estimation:** starting values from the two-level model without the level-3 effects; quasi-Newton (`nlminb`) on the fixed effects and the Cholesky factors of Φ₂ and Φ₃; then Newton-Raphson on Φ (with Levenberg-Marquardt damping when the Hessian isn't negative definite) for the SEs.
- **Checks** (TVSFP data: 1,600 students in 135 classes in 28 schools; our setups, run in SuperMix 2.1):
  - binary logistic, random intercepts at both levels (15 points): −2lnL 2055.70206 in both, every estimate and SE as printed.
  - ordinal logistic, the same random part: 4229.17617 against SuperMix's 4229.17623 (SuperMix stops 6 × 10⁻⁵ short), estimates and SEs as printed.
  - binary probit with a random intercept and PreTHKS slope at level 2 (10 points): rustmix 2053.89760, SuperMix 2053.90082, estimates to 10⁻⁴. Φ₂ is nearly singular (correlation 0.97 in SuperMix, 0.999 in rustmix), and the variance SEs differ (SuperMix 0.0203, 0.0048, 0.0051; rustmix 0.0325, 0.0029, 0.0126); near that boundary they are poorly determined. Newton steps on Φ from the two-level start run into a second, lower maximum near the boundary (2054.20); the Cholesky stage avoids it.
- **Nominal models with the independent pattern are a different model.** With `Cov2PatType=Independent` (and `Cov3PatType`), SuperMix doesn't give each category its own independent effect: each random term has one effect per unit, θ ~ N(0, 1), shared by all categories with a category-specific scale, η_ijc = x′β_c + Σ_r z_r t_rc θ_jr (Hedeker's MIXNO formulation). It prints t_rc² as "intercept1/intercept1" and so on, with zero covariances, although the categories' effects are perfectly correlated. This is the parameterization of Hedeker's MIXNO (Hedeker, 1999, *Journal of Statistical Software* 4(5), eq. 3: one standardized random-effect vector per unit enters every contrast through a contrast-specific Cholesky factor T_k; its DIAG=1 option, "independent random effects", estimates only the diagonal of T_k). Found on the Manual's NHIS example: at SuperMix's estimates, the independent-effects likelihood is 14,892 (adaptive) where SuperMix prints 14,452.04747; the shared-effect likelihood gives 14,452.05 exactly.
  - SuperMix's deviance for these models is the **non-adaptive** 8-point value even with `Method=ADAP` (adaptive evaluation at the same estimates gives 14,438.5 at two levels and 14,724.7 at three).
  - rustmix (`.fit_nominal_shared()`) fits this model by non-adaptive quadrature, as SuperMix computes it: two levels (NHIS without strata, unweighted) 14,452.04746 against 14,452.04747, scales² 4.8819, 3.4534, 1.5200 (SE 0.4285, 0.2786, 0.1630) against 4.8827, 3.4539, 1.5202 (0.4285, 0.2787, 0.1630). Three levels (the Manual's NIHS1, weighted): rustmix 14,733.249, SuperMix 14,733.410 (SuperMix's estimates give 14,733.41 under the same rule, so it stops short), in 6 minutes on 2 cores; SuperMix took 44 s.
  - With `Correlated`, SuperMix fits the full q(C − 1)-dimensional covariance matrix, and rustmix matches it (two-level NHIS: 14,259.20 in both).

## 5. The continuous engine (mixregb)

- **Model:** a normal linear mixed model with 2 or 3 levels. For a level-3 unit,
  V = Z₃Φ₃Z₃′ + blockdiag(Z₂Φ₂Z₂′) + diag(z₁′Φ₁z₁). `L1Random` gives level-1 random effects, i.e., heterogeneous level-1 variances by pattern.
- **Estimation** is by maximum likelihood with Fisher scoring (Browne & du Toit, 1992; Manual 10.1). The fixed effects come by generalized least squares, and the variance parameters (the elements of Φ) by scoring steps with the expected information.
- **Standard errors:**
  - Fixed effects: (Σ X′V⁻¹X)⁻¹. These agree with lme4's ML fit to the last printed digit (Reisby: 0.79435, 0.31181, 1.06905, 0.41947).
  - Variances: the inverse expected information.
- **Statistics:** AIC = −2lnL + 2k. **The Schwarz criterion here uses the number of level-2 units** (Reisby: 2248.4465 − 2214.9292 = 8 ln 66). The categorical engine uses the number of level-1 records instead.
- **Variance p-values** are two-sided normal (0.00041 for z = 3.53142), although Manual 3.2.6.2 says one-tailed.
- **Starting values:**
  - The fixed effects start at OLS. The printed starting SEs are OLS's.
  - The variances' starting values and the "Log Likelihood" printed with them (−2454.2894 for Reisby, which isn't the marginal log-likelihood at those values, −1107.495) come from a preliminary iterative stage. **Still open.**
- **Empirical Bayes estimates of three-level models** (checked Dec 1 on simulated data, 30 level-3 units with level-2 units of 1, 4 and 10 records, and on MEPS): `name.BA2` has one line per level-2 unit, F15.2 (level-3 ID), F15.2 (level-2 ID), I8 (its number of records), I8 (effect), G15.5 (EB mean), G15.5 (posterior variance), 2X, A16; `name.BA3` has the level-3 units in the two-level layout. Both are written even with `Bayes=No`. The level-3 means and variances and the level-2 means are those of the joint posterior of (v₃, v₂₁, …, v₂J) in each level-3 unit, the level-2 ones with v₃ integrated out. The level-2 variances, however, are A⁻¹ − A⁻¹BV₃B′A⁻¹ (A = Φ₂⁻¹ + Z₂′R⁻¹Z₂, B = Z₂′R⁻¹Z₃, V₃ the level-3 effect's posterior covariance), where the posterior variance is A⁻¹ + A⁻¹BV₃B′A⁻¹: on the simulated data 0.43669, 0.12879 and −0.035547 for units of 1, 4 and 10 records, against 0.48741, 0.32137 and 0.25777 (problem 13). rustmix computes the correct ones by the Schur complement over the level-2 units, and SuperMix's with `compat`, which match both runs to the last digit apart from rounding (MEPS: within 0.3%, from the small differences in the fit).
- **The unidimensional pattern** (`Cov2PatType=Unidimensional`, Manual 9.7: Φ replaced by one scalar effect with loadings λ₁…λ_q) isn't implemented in SuperMix 2.1. Checked Dec 1: the continuous engine fits REISBY1 with it exactly as with `Correlated` (6 free parameters, −2lnL 2219.0375), and the categorical engine stops with "INVALID VALUE OR MISSPELT OPTION: "Unidimen" FOUND IN COV2PAT PARAGRAPH" (SCHIZX2). rustmix fits it as correlated and says so in the fit's notes.
- **Parameters the data can't separate:**
  - A random slope for a level-2 variable (Reisby, ENDOG) is held at 0 with SE 0.
  - An aliased predictor is fixed at 0.

  rustmix does the same, using a sweep of the information matrix in parameter order.
- **rustmix's checks:** −2lnL matches SuperMix exactly for these examples:
  - TVSFP (2-level)
  - NESARC
  - Vonesh (with a level-2 variance fixed by pattern)
  - Reisby (depress, depress1 and depress2, and REISBY1, 3 and 31)
  - MEPS (3-level, 19,300 records)

  On REISBY2 and REISBY4, rustmix's likelihood is higher by 0.007 and 0.0002, because SuperMix stops short.
- **The `cbctot` setups:** SuperMix's own results are degenerate. The intercept is printed as 0, only 3 of the 5 predictors appear, the level-1 variance is negative and the SEs are in the thousands. **Still to be examined.**
- **Autocorrelated errors** (2-level only; `AutoCor=All` or `Fixed`, `ErrorForm=`, `TimeVar=`, `AutoStart=`). `mixregb.exe` hands these models to a separate engine, `smixlinear2.exe` (the older MIXREG code: EM iterations, then Fisher scoring, with its own output layout; Manual 3.2.6). That engine and its siblings `smixcount2`, `smixnominal2` and `smixordinal2` aren't in the zip of 2.1's engines; they come from the installer's cabinet, and `mixregb` finds them on the search path (`sm-batch.sh` sets `WINEPATH`). Without them the run stops after the syntax echo with only "Can't recognize 'smixlinear2'" in the console. Checked Nov 30 on the Reisby data (intercept, WEEK, ENDOG and WxENDOG; random intercept and WEEK; `AutoStart=0.1`):
  - **Keywords.** The engine takes `AR1`, `NSAR1`, `MA1` and `ARMA11`. The Manual's syntax table lists `NS_AR1` and `NS_MA1`, which the engine rejects ("INVALID OPTION IN THE ERRORFORM= PARAGRAPH"), and `General` (the setup window's "general autocorrelation") crashes `mixrega` with a Fortran list-directed read error, so the Toeplitz form couldn't be run. In a `.mum` file `ErrorForm=` counts from 0 in the setup window's order: stationary AR1, non-stationary AR1, MA1, ARMA(1,1), general. (rustmix's converter had MA1 for 1; the Manual's `REISBY_AR2.mum` is titled "Non-Stationary AR(1)".)
  - **Stationary AR(1)**: Ω_jk = ρ^|t_j − t_k| / (1 − ρ²), lags from the time variable, σ² the disturbance variance. rustmix matches SuperMix to every printed digit: −2lnL 2206.838, ρ̂ 0.37148 (SE 0.12212), and all estimates and SEs.
  - **MA(1)**: Ω_jj = 1 + θ², Ω_jk = −θ at lag 1. Exact again (−2lnL 2209.317, θ̂ −0.20435).
  - **Non-stationary AR(1)** (solved Nov 30, evening): the process starts at each person's own first occasion and has one disturbance per observed occasion. Over a person's occasions in time order, v₁ = 1 and v_j = 1 + ρ^(2(t_j − t_(j−1))) v_(j−1), and Ω_jk = ρ^|t_j − t_k| v_min(j,k). For people seen every week from week 0 this is the textbook form (Var(e_t) = σ² Σ_{m<t+1} ρ^(2m)); it differs for the 5 people first seen at week 1 (their first variance is σ², not σ²(1 + ρ²)) and the 7 who miss a week (one disturbance across the gap, not two). With it rustmix reproduces SuperMix's −2lnL 2207.441 (2207.440672) and every printed estimate and SE (ρ̂ 0.33248, SE 0.11190; SuperMix's estimates are the ones in the Manual's text). The readings tried earlier gave 2206.111 (time origin at the study's first week, one disturbance per week) and 2205.966 (origin at each person's first week); the recursion by occasion number, ignoring gaps, gives 2209.443. SuperMix's form is a coherent model (an AR(1) whose coefficient over a gap of g weeks is ρ^g), so rustmix follows it.
  - **ARMA(1,1)**: SuperMix reports "Estimation Difficulties" twice and refits with one random effect fewer; rustmix's fit drives the intercept variance negative. Not compared.
  - **The AIC and BIC are wrong.** SuperMix counts only the variance terms: for the AR(1) model, AIC = lnL − 5 (4 + 1 variance and autocorrelation terms), leaving out the 4 fixed effects.
  - **The Manual's `REISBY_AR2.mum` doesn't fit.** Its fixed part is WEEK, WEEKC and WEEKSQ, and WEEKC is WEEK − 2.5, so the model is aliased; the engine reports estimation difficulties. The Manual's text describes WEEK, ENDOG and WxENDOG.
  - rustmix: `smx_fit()` sends these models to `smx_fit_linear_ar()` (Fisher scoring on Φ(2), σ² and the autocorrelation terms, as SuperMix's second stage).

## 6. Problems found in SuperMix 2.1

1. **Negative binomial with `Dispersion=0`** (the ASPART example as shipped) gives NaN for every estimate and statistic. The limit is the Poisson model, which is what rustmix fits.
2. **A title containing a semicolon ends the command.** The GUI writes titles as typed, and the engine then stops with `SYNTAX ERROR: Misspelt keyword`. This happens in 5 of the Manual's example setups: REISBY_AR1, TVSFP3, TVSFP4, TVSFP7 and REISBY_AR2. rustmix writes the semicolon as a comma.
3. **The Manual's `Binary/TVBC`, `TVBCS` and `TVBS` setups don't match their spreadsheet.** They refer to 9 columns, but `Binary/tvsfpors.ss3` has 8. (The 9-column file is the one in `Ordinal/`.) The fourth predictor becomes `'NA'`, and the engine stops with a warning.
4. **Diagnostic lines are left in the output.** The categorical engine writes lines such as `constrain_fix= F`, `INDVEC, BETA=`, `Pop_Ave_Ordinal NZP, NNP`, `BETA_PopAve:` and `Iter, PHI2:` into the `.out` file.
5. **Default output labels are inconsistent:** "Threshold1…" for the thresholds, but a variance is printed as "intercept/intercept".
6. **Non-adaptive quadrature for count models uses a wrong rule** (4.2): the Gauss-Hermite nodes are taken as standard-normal points without the factor √2, and the weights don't sum to 1. With few points the results are far off: with 1 point a model with no random-effect variance gets a −2lnL 2·J·log √2 too high, and with 1 to 3 points the variance estimate collapses toward 0. With 20 points the error is small (0.08 in −2lnL on ASPART). rustmix uses the usual rule unless asked for SuperMix's.
7. **Population-average estimates for count models** (4.2): the Poisson intercept's SE takes the derivative of β₀ + σ²/2 with respect to σ² as 1 (it is the SE of β₀ + σ²), and for the negative binomial model SuperMix prints the unit-specific estimates and SEs as the population-average ones.
8. **Population-average estimates for nominal models with correlated random effects** (4.2): the categories' effects are treated as perfectly correlated, so the covariances are ignored (San Diego housing: −0.5393 and −1.8885 for the intercepts, where integrating over Φ gives about −0.501 and −1.637), and the SEs come from a misread covariance matrix (0.5303 for the second intercept, where the delta method gives 0.2834 with SuperMix's own rule and 0.245 integrating over Φ). rustmix integrates over the full Φ unless asked for SuperMix's numbers.

9. **The setup window misreads a Linear Transforms grid with more rows than the model's parameters** (3.3). The Primer's suspend1 (a censored ordinal model, so 4 thresholds) has a 4-row threshold grid filled in as threshold k − threshold 1 for k = 2, 3, 4, but its syntax file gets the cells 3 at a time: −1 1 0, 0 −1 0 and 1 0 −1. The engine then takes the missing fourth coefficient from whatever is in memory (1.0000, −0.0000 and 0.0002 in the printed table; −0.0002 in the population-average one). rustmix reads the grid as it was filled in, and for a syntax file with too few coefficients takes the rest as 0 and says so in the output.
10. **Population-average transforms of ordinal models get wrong SEs.** On SCHIZX1, for threshold2 − threshold1 SuperMix prints 0.0664, the delta-method SE of threshold3 − threshold2 from the same covariance matrix that gives its population-average SEs; rustmix gives 0.1008 for the transform asked for. No single reordering of that matrix reproduces all three of our test transforms. Binary models are unaffected (smkbcd2).

11. **`Scale=pearson` gives the deviance-based scale** (4.2): the printed φ is √(LR χ²/d) whatever the choice, while the note says it is based on the Pearson chi-square.

12. **Binomial models: the Pearson chi-square of the model without random effects compares the count with the probability**, n (y − p)²/(p(1 − p)), so it is far too large (194,795.55 where Σ (y − np)²/(np(1 − p)) gives 815.52), and with a scale choice that model's SEs are multiplied by the fourth root of its ratio to N − q (4.2).
13. **Three-level continuous models: the level-2 units' posterior variances are too small, and can be negative** (5). SuperMix subtracts the term for the uncertainty of the level-3 effect instead of adding it.
14. **Censored ordinal models: the fit statistics read the wrong coefficients** (4.2). The likelihood-ratio and Pearson chi-squares are computed for an uncensored model with one threshold fewer, so each coefficient is taken from the parameter before it (the first from the last threshold), the last is unused, and threshold interactions are left out (suspend1, smkccd1). rustmix gives the statistics with the right coefficients unless asked for SuperMix's.

## 7. RustMix beyond SuperMix's engines

- **Data files from other programs** (checked Dec 1): Excel workbooks (.xlsx, .xlsm, .xls) and OpenDocument sheets (.ods) through calamine, the first worksheet with the names in the first row; SPSS system files (.sav uncompressed and bytecode-compressed, .zsav), with long and very long variable names, and SPSS's system-missing and user-missing values as missing; Stata files (formats 113 to 115 and 117 to 119), with Stata's missing values as missing. Tested on files written by haven and pandas, and on SuperMix's example .xls workbooks, which give the same data as their .ss3 spreadsheets.
- **Graphs** (Primer, chapter 4), drawn by the app as SVG: the exploratory graphs (one unit at a time with a slider, all units overlaid, group averages, all values at each X), univariate bar and pie charts and histograms, bivariate scatter, line, line-and-scatter and box-and-whisker plots, the scatter-plot matrix, and the model-based graphs (equations, with lines for a marking predictor or for each unit with its EB estimates and the other predictors at 0 or their means; residuals against predicted values; 95% intervals of the EB estimates). SuperMix's .mug graph files and its 3-D bar chart aren't supported.

## 8. Open questions

- The last 10⁻⁴ in the population-average estimates of the survival model with threshold interactions (smkccd1; 4.2). Tried Dec 1: slopes from the last cut point, from the mean over cut points or from a stacked regression, and later cut points' regressions over the records still at risk; the rule in 4.2 stays the closest, with its σ² of 0.002 leaving little to tell the readings apart.
- The binomial "Pearson" scaling's exact role (problem 12): only checked with one data set and the two scale choices.
- Three-level categorical models: SuperMix's exact centring of the inner nodes (rustmix matches its −2lnL to 10⁻⁴ or does better; 4.4).
- The continuous engine's starting-value stage and the Toeplitz form, the `cbctot` setups, and gamma and inverse-Gaussian outcomes (which engine; scale estimation, Manual Table 10.2).
