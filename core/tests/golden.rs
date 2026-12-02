//! rustmix-core against the R package rustmix (golden values written by
//! tests/golden/dump_golden.R) and against SuperMix 2.1's own output for the same models.

use rustmix_core::{data, fit, report, results, spec};
use std::path::{Path, PathBuf};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("..")
}

fn find(dir: &Path, name: &str) -> PathBuf {
    std::fs::read_dir(dir).unwrap().filter_map(|e| e.ok()).map(|e| e.path()).find(|q| q.file_name().unwrap().to_string_lossy().eq_ignore_ascii_case(name)).unwrap_or_else(|| panic!("{name} not in {}", dir.display()))
}

fn text(p: &Path) -> String {
    String::from_utf8_lossy(&std::fs::read(p).unwrap()).to_string()
}

fn load_inp(name: &str) -> (spec::Spec, data::Dataset) {
    let dir = root().join("rustmix/inst/extdata");
    let sp = spec::read_inp(&text(&dir.join(format!("{name}.inp"))));
    let d = data::read_dat(&text(&find(&dir, &sp.datafile)), &sp.varnames).unwrap();
    (sp, d)
}

fn load_mum(rel: &str) -> (spec::Spec, data::Dataset) {
    let p = root().join(rel);
    let t = text(&p);
    let dn = spec::mum_datafile(&t).rsplit(['\\', '/']).next().unwrap().to_string();
    let d = data::read_any(&dn, &std::fs::read(find(p.parent().unwrap(), &dn)).unwrap()).unwrap();
    (spec::read_mum(&t, &d, p.file_stem().unwrap().to_str().unwrap()), d)
}

struct Golden {
    ll: f64,
    theta: Vec<f64>,
    se: Vec<f64>,
}

fn golden(key: &str) -> Golden {
    let t = text(&root().join(format!("core/tests/golden/{key}.txt")));
    let get = |k: &str| -> Vec<f64> { t.lines().find(|l| l.starts_with(&format!("{k} "))).unwrap()[k.len() + 1..].split_whitespace().map(|w| w.parse().unwrap()).collect() };
    Golden { ll: get("ll")[0], theta: get("theta"), se: get("se") }
}

fn check(key: &str, f: &fit::Fit, tol: f64) {
    let g = golden(key);
    assert!((f.ll - g.ll).abs() < tol * 10.0, "{key}: lnL {} vs R {}", f.ll, g.ll);
    assert_eq!(f.theta.len(), g.theta.len(), "{key}: number of parameters");
    for k in 0..g.theta.len() {
        assert!((f.theta[k] - g.theta[k]).abs() < tol * g.theta[k].abs().max(1.0), "{key}: theta[{k}] {} vs R {}", f.theta[k], g.theta[k]);
        assert!((f.se[k] - g.se[k]).abs() < tol * 100.0 * g.se[k].abs().max(1.0), "{key}: se[{k}] {} vs R {}", f.se[k], g.se[k]);
    }
}

fn dev_close(f: &fit::Fit, supermix: f64, tol: f64) {
    assert!((f.deviance() - supermix).abs() < tol, "-2lnL {} vs SuperMix {}", f.deviance(), supermix);
}

#[test]
fn schizx1_ordinal() {
    let (sp, d) = load_inp("SCHIZX1");
    let f = fit::fit(&sp, &d, 1).unwrap();
    check("inp_SCHIZX1", &f, 1e-6);
    dev_close(&f, 3402.75922, 1e-4);
    // the model without random effects and SuperMix's printed estimates (4 decimals)
    let f0 = f.fixed0.as_ref().unwrap();
    assert!((-2.0 * f0.ll - 3756.1953).abs() < 1e-3);
    // (SuperMix's Pearson chi-square for ordinal outcomes, 4426.4742, uses a formula not yet
    // identified; the usual one gives 4490.49. For binary and count outcomes it agrees.)
    let out = report::report(&f, "SCHIZX1", "");
    assert!(out.contains("    Threshold1              -5.8592             0.3318   -17.6565      0.0000"));
    assert!(out.contains("    intercept/intercept               3.7737         0.4651      8.11"));
    assert!(out.contains("    Schwarz Criterion                  3454.41665"));
    // the results files: same layout as SuperMix's, numbers within the last printed digits
    let files = results::results_files(&f, "SCHIZX1");
    let est = &files.iter().find(|x| x.0 == "SCHIZX1.est").unwrap().1;
    let sm = text(&root().join("rustmix/inst/extdata/SCHIZX1.est"));
    for (a, b) in est.lines().zip(sm.lines()) {
        assert_eq!(a[..25], b[..25]);
        let (x, y): (f64, f64) = (a[25..].trim().parse().unwrap(), b[25..].trim().parse().unwrap());
        assert!((x - y).abs() < 2e-4, "{a} | {b}");
    }
}

#[test]
fn aspart2_poisson_with_offset() {
    let (sp, d) = load_inp("aspart2");
    let f = fit::fit(&sp, &d, 1).unwrap();
    check("inp_aspart2", &f, 1e-6);
    dev_close(&f, 404.86839, 1e-4);
    // population-average estimates: exact for a random-intercept Poisson model (SuperMix: -1.4740;
    // its standard error, 0.2559, isn't the delta-method one, 0.2136)
    let pa = f.pa.as_ref().unwrap();
    assert!((pa.theta[0] - -1.4740).abs() < 1e-4);
}

#[test]
fn reisby_autocorrelated() {
    let (sp, d) = load_inp("reisby_ar1");
    let f = fit::fit(&sp, &d, 1).unwrap();
    check("inp_reisby_ar1", &f, 1e-5);
    dev_close(&f, 2206.838, 1e-3);
    let (sp, d) = load_inp("reisby_ma1");
    let f = fit::fit(&sp, &d, 1).unwrap();
    check("inp_reisby_ma1", &f, 1e-5);
    dev_close(&f, 2209.317, 1e-3);
    // non-stationary AR(1), SuperMix's form (the recursion over each person's own occasions)
    let (sp, d) = load_inp("reisby_nsar1");
    let f = fit::fit(&sp, &d, 1).unwrap();
    check("inp_reisby_nsar1", &f, 1e-5);
    dev_close(&f, 2207.441, 1e-3);
}

#[test]
fn tvb1_three_level_binary() {
    let (sp, d) = load_inp("tvb1");
    let f = fit::fit(&sp, &d, 1).unwrap();
    check("inp_tvb1", &f, 1e-5);
    dev_close(&f, 2055.70206, 1e-4);
    // SuperMix's population-average estimates
    let pa = f.pa.as_ref().unwrap();
    for (a, b) in pa.theta.iter().zip([-1.1866, 0.3766, 0.9881, 0.3164, -0.4420]) {
        assert!((a - b).abs() < 1e-4, "PA {a} vs {b}");
    }
}

#[test]
fn linear_models() {
    for (key, rel, sm) in [
        ("mum_REISBY1", "examples/manual/Continuous/REISBY1.mum", 2219.0375),
        ("mum_REISBY2", "examples/manual/Continuous/REISBY2.mum", 2497.2077),
        ("mum_REISBY4", "examples/manual/Continuous/REISBY4.mum", 2217.9035),
        ("mum_TVSFP2", "examples/manual/Continuous/TVSFP2.mum", 5501.4379),
    ] {
        let (sp, d) = load_mum(rel);
        let f = fit::fit(&sp, &d, 1).unwrap();
        check(key, &f, 1e-6);
        // SuperMix stops a little earlier on REISBY2 (rustmix's maximum is higher by 0.007)
        dev_close(&f, sm, 1e-2);
    }
}

#[test]
fn categorical_mums() {
    for (key, rel, sm) in [
        ("mum_nesarc_poi2", "examples/manual/Count/nesarc_poi2.mum", 7000.81243),
        ("mum_SCHIZX2", "examples/manual/Ordinal/SCHIZX2.mum", f64::NAN),
        ("mum_sdhouse", "examples/primer/Nominal/sdhouse.mum", 2187.29829),
    ] {
        let (sp, d) = load_mum(rel);
        let f = fit::fit(&sp, &d, 1).unwrap();
        check(key, &f, 1e-5);
        if sm.is_finite() {
            dev_close(&f, sm, 1e-3);
        }
    }
}

#[test]
fn files_round_trip() {
    // .mum -> spec -> .inp -> spec, and .ss3 write -> read
    let (sp, d) = load_mum("examples/primer/Nominal/sdhouse.mum");
    let inp = spec::write_inp(&sp);
    let sp2 = spec::read_inp(&inp);
    assert_eq!(spec::write_inp(&sp2), inp);
    let mum = spec::write_mum(&sp, &d, "SDHOUSE.ss3");
    let sp3 = spec::read_mum(&mum, &d, "sdhouse");
    assert_eq!(spec::write_inp(&sp3), inp);
    let b = data::write_ss3(&d);
    let d2 = data::read_ss3(&b).unwrap();
    assert_eq!(d2.names, d.names);
    for (a, b) in d.cols.iter().zip(&d2.cols) {
        assert!(a.iter().zip(b).all(|(x, y)| x == y || (x.is_nan() && y.is_nan())));
    }
    // the syntax SuperMix wrote for this setup
    let sm = text(&root().join("examples/primer/Nominal/sdhouse.inp"));
    let norm = |s: &str| s.lines().filter(|l| !l.starts_with("DataFile")).map(|l| l.split_whitespace().collect::<Vec<_>>().join(" ")).collect::<Vec<_>>().join("\n");
    assert_eq!(norm(&inp), norm(&sm));
}

#[test]
fn nadap_counts_supermix_rule() {
    // SuperMix 2.1's non-adaptive rule for count models (compat): nodes x_i, weights w_i exp(x_i^2) phi(x_i)
    // (with 5 points SuperMix stops 0.04 short of the fixed point its own iterations lead to: tolerance 0.05)
    // (SuperMix stops on a change in the estimates below 1e-4 while these iterations converge linearly, so
    // its estimates can sit 1e-3 from the fixed point; with 5 points 0.04 in -2lnL)
    for (name, sm, b0, s2, tol, ptol) in [("aspart_nadap", 406.34905, 0.257179, 0.429044, 2e-3, 5e-4), ("aspart_nadap5", 408.518, 0.388454, 0.314832, 5e-2, 2e-3), ("aspart2_nadap", 404.83040, -1.717872, 0.480504, 2e-3, 2e-3)] {
        let (mut sp, d) = load_inp(name);
        sp.compat = true;
        let f = fit::fit(&sp, &d, 1).unwrap();
        dev_close(&f, sm, tol);
        assert!((f.theta[0] - b0).abs() < ptol, "{name}: intercept {} vs SuperMix {b0}", f.theta[0]);
        assert!((f.theta[f.theta.len() - 1] - s2).abs() < ptol, "{name}: variance {} vs SuperMix {s2}", f.theta[f.theta.len() - 1]);
    }
    // the usual rule: plain 20-point Gauss-Hermite against N(0, Phi), the fixed point of the same iterations
    let (sp, d) = load_inp("aspart_nadap");
    let f = fit::fit(&sp, &d, 1).unwrap();
    dev_close(&f, 406.32475, 2e-3);
}

#[test]
fn nominal_population_average_supermix_rule() {
    // SuperMix 2.1's nominal population-average estimates (compat): one standard-normal effect per
    // random term shared by the categories, scaled by each category's own SD (covariances ignored),
    // and its SEs from its covariance matrix read with the shared-effect model's layout
    let (mut sp, d) = load_mum("examples/primer/Nominal/sdhouse.mum");
    sp.compat = true;
    let f = fit::fit(&sp, &d, 1).unwrap();
    let pa = fit::pop_ave(&f).unwrap();
    let out = text(&root().join("rustmix/inst/extdata/sdhouse.out"));
    let tab = out.split("Population Average Estimates").nth(1).unwrap().split("Odds Ratio").next().unwrap();
    let sm: Vec<(f64, f64)> = tab
        .lines()
        .filter_map(|l| {
            let w: Vec<&str> = l.split_whitespace().collect();
            (w.len() == 5).then(|| (w[1].parse().ok(), w[2].parse().ok())).and_then(|(a, b)| Some((a?, b?)))
        })
        .collect();
    assert_eq!(sm.len(), 16);
    for (k, (a, b)) in sm.iter().enumerate() {
        assert!((pa.theta[k] - a).abs() < 3e-4 && (pa.se[k] - b).abs() < 3e-4, "row {k}: {} ({}) vs SuperMix {a} ({b})", pa.theta[k], pa.se[k]);
    }
    // the usual rule integrates over the full covariance matrix: smaller attenuation here
    sp.compat = false;
    let f = fit::fit(&sp, &d, 1).unwrap();
    let pa = fit::pop_ave(&f).unwrap();
    assert!(pa.theta.iter().chain(&pa.se).all(|x| x.is_finite()));
    assert!((pa.theta[0] - sm[0].0).abs() > 0.01);
}

#[test]
fn pearson_chi_square_without_random_effects() {
    // SuperMix's Pearson chi-square for ordinal and nominal outcomes: a binary term
    // (I_k - p_k)^2 / (p_k (1 - p_k)) for each category but the last (ordinal) or the reference
    // (nominal). The model without random effects keeps the FixPat ties (sdhouse). SuperMix stops
    // that fit a little earlier, hence the tolerance.
    let (sp, d) = load_inp("SCHIZX1");
    let f = fit::fit(&sp, &d, 1).unwrap();
    let p = f.fixed0.as_ref().unwrap().pearson;
    assert!((p - 4426.4742).abs() < 0.1, "SCHIZX1 Pearson {p} vs SuperMix 4426.4742");
    let (sp, d) = load_mum("examples/primer/Nominal/sdhouse.mum");
    let f = fit::fit(&sp, &d, 1).unwrap();
    let f0 = f.fixed0.as_ref().unwrap();
    assert!((f0.pearson - 2583.7078).abs() < 0.1, "sdhouse Pearson {} vs SuperMix 2583.7078", f0.pearson);
    assert!((f0.theta[13] - f0.theta[14]).abs() < 1e-12 && (f0.theta[13] - 0.600324).abs() < 2e-3, "sdhouse's tied coefficients {} {}", f0.theta[13], f0.theta[14]);
}

#[test]
fn censored_ordinal_fit_statistics() {
    // With a censor variable SuperMix computes its likelihood-ratio and Pearson chi-squares as for an
    // uncensored model with C - 1 thresholds and reads the coefficients one place early (the first
    // from the last threshold; threshold interactions left out). Reproduced under compatibility;
    // SuperMix stops its fit without random effects a little earlier, hence the tolerance.
    let (mut sp, d) = load_mum("examples/primer/Survival/suspend1.mum");
    sp.compat = true;
    let f = fit::fit(&sp, &d, 1).unwrap();
    let f0 = f.fixed0.as_ref().unwrap();
    assert!((f0.lr - 5096.2031).abs() < 0.05, "suspend1 LR {} vs SuperMix 5096.2031", f0.lr);
    assert!((f0.pearson - 7574.4968).abs() < 0.1, "suspend1 Pearson {} vs SuperMix 7574.4968", f0.pearson);
    sp.compat = false;
    let f = fit::fit(&sp, &d, 1).unwrap();
    let f0 = f.fixed0.as_ref().unwrap();
    assert!((f0.lr + 2.0 * f0.ll).abs() < 1e-9, "without compatibility the LR statistic is -2 ln L");
}

#[test]
fn linear_transforms() {
    // the Manual's smkbcd2: the gender effect at waves C and D (SexM + SexTC, SexM + SexTD), read
    // from the setup file's Linear Transforms grid
    let (sp, d) = load_mum("examples/manual/Survival/smkbcd2.mum");
    assert_eq!(sp.transforms.len(), 2);
    let f = fit::fit(&sp, &d, 1).unwrap();
    let (tr, pa, notes) = fit::transforms(&f);
    assert!(notes.is_empty(), "{notes:?}");
    for (t, (e, se)) in tr.iter().zip([(-0.1460, 0.1410), (-0.1518, 0.1696)]) {
        assert!((t.est - e).abs() < 5e-4 && (t.se - se).abs() < 5e-4, "{}: {} ({}) vs SuperMix {e} ({se})", t.name, t.est, t.se);
    }
    for (t, (e, se)) in pa.iter().zip([(-0.1459, 0.1410), (-0.1517, 0.1696)]) {
        assert!((t.est - e).abs() < 5e-4 && (t.se - se).abs() < 5e-4, "population-average {}: {} ({}) vs SuperMix {e} ({se})", t.name, t.est, t.se);
    }
    assert!(report::report(&f, "smkbcd2", "").contains("TESTING OF TRANSFORMS"));
    // the setup file's grid survives writing and reading back
    let again = spec::read_mum(&spec::write_mum(&sp, &d, "smkbcd2.ss3"), &d, "smkbcd2");
    assert_eq!(again.transforms, sp.transforms);
    // the Primer's suspend1: 4 thresholds in the grid (the setup window writes only 3 per transform)
    let (sp, _) = load_mum("examples/primer/Survival/suspend1.mum");
    assert_eq!(sp.transforms[1].thresh, vec![-1.0, 0.0, 1.0, 0.0]);
}

#[test]
fn count_fit_statistics_and_scale() {
    // SuperMix's statistics for the count model without random effects: the deviance as the
    // likelihood-ratio chi-square and the log-likelihood without the ln y! terms (ASPART with offset)
    let (mut sp, d) = load_inp("aspart2");
    sp.scale = Some("pearson".into());
    let f = fit::fit(&sp, &d, 1).unwrap();
    let f0 = f.fixed0.as_ref().unwrap();
    assert!((f0.lr - 244.2857).abs() < 2e-3 && (f0.ll_print + 96.1547).abs() < 2e-3, "LR {} lnL {}", f0.lr, f0.ll_print);
    // phi = sqrt(chi-square / (N - free parameters)); SuperMix 2.1 takes the deviance for both choices
    let (phi, _) = report::scale_phi(&f).unwrap();
    assert!((phi - (f0.pearson / 115.0).sqrt()).abs() < 1e-9);
    sp.compat = true;
    let f = fit::fit(&sp, &d, 1).unwrap();
    let (phi, _) = report::scale_phi(&f).unwrap();
    assert!((phi - 1.4575).abs() < 1e-4, "SuperMix's SCALE 1.4575, rustmix {phi}");
    assert!(report::report(&f, "aspart2", "").contains("    SCALE            1.4575"));
}

#[test]
fn continuous_results_files() {
    // REISBY1: SuperMix's continuous engine writes name.EST and name.BA2 (EB means and posterior
    // variances: F15.2, I10, G15.5, G15.5, 2X, A16)
    let dir = root().join("validation/supermix-runs/m_Continuous_REISBY1");
    let sp = spec::read_inp(&text(&dir.join("REISBY1.inp")));
    let d = data::read_dat(&text(&root().join("rustmix/inst/extdata/reisby_ar.dat")), &sp.varnames).unwrap();
    let f = fit::fit(&sp, &d, 1).unwrap();
    let files = results::results_files(&f, "REISBY1");
    let get = |n: &str| files.iter().find(|x| x.0 == n).unwrap_or_else(|| panic!("{n}")).1.replace('\r', "");
    assert_eq!(get("REISBY1.EST"), text(&dir.join("REISBY1.EST")).replace('\r', ""));
    let ours = get("REISBY1.BA2");
    let sm = text(&dir.join("REISBY1.BA2")).replace('\r', "");
    assert_eq!(ours.lines().count(), sm.lines().count());
    for (a, b) in ours.lines().zip(sm.lines()) {
        assert_eq!(a.len(), b.len(), "{a}\n{b}");
        assert_eq!(a[..25], b[..25]);
        let (x, y): (Vec<f64>, Vec<f64>) = (a[25..55].split_whitespace().map(|v| v.parse().unwrap()).collect(), b[25..55].split_whitespace().map(|v| v.parse().unwrap()).collect());
        assert!(x.iter().zip(&y).all(|(p, q)| (p - q).abs() < 1.1e-4 * q.abs().max(0.1)), "{a}\n{b}");
        assert_eq!(a[55..], b[55..]);
    }
}

#[test]
fn three_level_continuous_eb() {
    // simulated 3-level data (30 level-3 units, level-2 units of 1, 4 and 10 records) run in
    // SuperMix 2.1: name.BA2 has the level-2 units' EB means and posterior variances, name.BA3 the
    // level-3 units'. SuperMix's level-2 variances subtract the term for the level-3 effect's
    // uncertainty (so they can be negative); rustmix adds it unless `compat`.
    let dir = root().join("core/tests/golden/eb3");
    let mut sp = spec::read_inp(&text(&dir.join("l3.inp")));
    let d = data::read_dat(&text(&dir.join("l3.dat")), &sp.varnames).unwrap();
    let close = |ours: &str, sm: &str| {
        let (a, b): (Vec<&str>, Vec<&str>) = (ours.lines().collect(), sm.lines().collect());
        assert_eq!(a.len(), b.len());
        for (x, y) in a.iter().zip(&b) {
            assert_eq!(x.len(), y.len(), "{x}\n{y}");
            let n = x.len() - 22;
            let (u, v): (Vec<f64>, Vec<f64>) = (x[n - 30..n].split_whitespace().map(|w| w.parse().unwrap()).collect(), y[n - 30..n].split_whitespace().map(|w| w.parse().unwrap()).collect());
            assert!(u.iter().zip(&v).all(|(p, q)| (p - q).abs() < 2e-4 * q.abs().max(0.05)), "{x}\n{y}");
            assert_eq!(x[..n - 30], y[..n - 30]);
        }
    };
    sp.compat = true;
    let f = fit::fit(&sp, &d, 1).unwrap();
    let files = results::results_files(&f, "l3");
    let get = |n: &str| files.iter().find(|x| x.0 == n).unwrap().1.replace('\r', "");
    close(&get("l3.BA2"), &text(&dir.join("l3.BA2")).replace('\r', ""));
    close(&get("l3.BA3"), &text(&dir.join("l3.BA3")).replace('\r', ""));
    // the correct variances are larger, never negative
    sp.compat = false;
    let f = fit::fit(&sp, &d, 1).unwrap();
    assert!(f.eb_cov.iter().all(|v| *v > 0.0));
}

#[test]
fn other_programs_data_files() {
    // generated SPSS (uncompressed, bytecode, zlib), Stata (113-115, 117-119) and Excel files
    let dir = root().join("core/tests/golden/formats");
    for e in std::fs::read_dir(&dir).unwrap() {
        let p = e.unwrap().path();
        let name = p.file_name().unwrap().to_string_lossy().to_string();
        if name.ends_with(".md") || name.starts_with('.') {
            continue;
        }
        let d = data::read_any(&name, &std::fs::read(&p).unwrap()).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(d.nrow(), 5, "{name}");
        let col = |n: &str| d.col(n).unwrap_or_else(|| panic!("{name}: no {n}")).to_vec();
        assert_eq!(col("id"), vec![1.0, 1.0, 2.0, 2.0, 3.0], "{name}");
        let s = col("score");
        assert!(s[1].is_nan() && s[0] == 2.5 && s[2] == -1.25 && s[3] == 1e6 && s[4] == 0.0, "{name}: {s:?}");
        let g = d.names.iter().position(|n| n == "grp").unwrap();
        assert_eq!(d.text[g].as_ref().unwrap(), &vec!["a", "b", "a", "", "c"], "{name}");
        let n = d.col("n").or(d.col("cnt")).unwrap();
        assert!(n[2].is_nan() && n[3] == 4.0, "{name}");
        if name.ends_with("sav") {
            // SPSS's user-missing code 9 is missing
            let m = col("score_with_missing_code");
            assert!(m[1].is_nan() && m[3].is_nan() && m[4] == 3.0, "{name}: {m:?}");
        }
    }
    // an Excel 97 workbook from SuperMix's examples holds the same data as its spreadsheet
    let x = root().join("examples/primer/Continuous/meps.xls");
    let a = data::read_any("meps.xls", &std::fs::read(x).unwrap()).unwrap();
    let b = data::read_any("meps.ss3", &std::fs::read(root().join("examples/primer/Continuous/meps.ss3")).unwrap()).unwrap();
    assert_eq!(a.names, b.names);
    for (u, v) in a.cols.iter().zip(&b.cols) {
        assert!(u.iter().zip(v).all(|(p, q)| p == q || (p.is_nan() && q.is_nan()) || (p - q).abs() < 1e-9 * q.abs().max(1.0)));
    }
}
