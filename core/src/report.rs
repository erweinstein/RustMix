//! The printed output of a fit, laid out as SuperMix's output files are (the categorical module's
//! layout for categorical outcomes, the continuous module's for continuous ones).

use crate::design::Fam;
use crate::fit::Fit;
use crate::mat::{unvech, vech_rc, Mat};
use crate::math::p_two;
use crate::spec::write_inp;

fn boxed(lines: &[&str], indent: usize) -> String {
    let w = lines.iter().map(|l| l.len()).max().unwrap_or(0);
    let pad = " ".repeat(indent);
    let mut s = format!("{pad}o{}o\n", "=".repeat(w + 2));
    for l in lines {
        s += &format!("{pad}| {:<w$} |\n", l, w = w);
    }
    s += &format!("{pad}o{}o\n", "=".repeat(w + 2));
    s
}

fn mean_sd(v: &[f64]) -> (f64, f64, f64, f64) {
    let n = v.len() as f64;
    let mn = v.iter().cloned().fold(f64::INFINITY, f64::min);
    let mx = v.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let m = v.iter().sum::<f64>() / n;
    let sd = if n > 1.0 { (v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (n - 1.0)).sqrt() } else { 0.0 };
    (mn, mx, m, sd)
}

fn link_name(fit: &Fit) -> &'static str {
    match (fit.fam, fit.link) {
        (Some(Fam::Poisson | Fam::NegBin), _) => "Log",
        (Some(Fam::Nominal), _) => "Multinomial Logit",
        (Some(Fam::Ordinal), 1) => "Cumulative Probit",
        (Some(Fam::Ordinal), 2) => "Cumulative Complementary Log-Log",
        (Some(Fam::Ordinal), 3) => "Cumulative Log-Log",
        (Some(Fam::Ordinal), _) => "Cumulative Logit",
        (_, 1) => "Probit",
        (_, 2) => "Complementary Log-Log",
        (_, 3) => "Log-Log",
        _ => "Logistic",
    }
}

fn dist_name(fit: &Fit) -> &'static str {
    match fit.fam {
        Some(Fam::Binary) => {
            if fit.spec.ntrials.is_empty() {
                "Bernoulli"
            } else {
                "Binomial"
            }
        }
        Some(Fam::Ordinal) | Some(Fam::Nominal) => "Multinomial",
        Some(Fam::Poisson) => "Poisson",
        Some(Fam::NegBin) => "Negative Binomial",
        None => "Normal",
    }
}

/// residual variance on the latent scale, for the intracluster correlation
fn latent_var(link: i32) -> (f64, &'static str) {
    match link {
        1 => (1.0, "1 (assumed)"),
        2 | 3 => (std::f64::consts::PI.powi(2) / 6.0, "pi*pi / 6 (assumed)"),
        _ => (std::f64::consts::PI.powi(2) / 3.0, "pi*pi / 3 (assumed)"),
    }
}

/// groups of fixed parameters for printing: nominal models print one block per category
fn blocks(fit: &Fit) -> Vec<(String, Vec<usize>)> {
    let nf = fit.nf;
    if fit.fam == Some(Fam::Nominal) {
        let ch = fit.channels.as_ref().unwrap();
        let p = nf / ch.nch;
        return ch
            .others
            .iter()
            .enumerate()
            .map(|(c, o)| (format!("Response Code {:>2} vs Code {:>3}", crate::data::fmtnum(ch.cats[o - 1]), crate::data::fmtnum(ch.cats[ch.refcat - 1])), (c * p..(c + 1) * p).collect()))
            .collect();
    }
    vec![(String::new(), (0..nf).collect())]
}

fn short_name(fit: &Fit, k: usize) -> String {
    let n = &fit.fnames[k];
    if fit.fam == Some(Fam::Nominal) {
        if let Some(i) = n.rfind('_') {
            return n[..i].to_string();
        }
    }
    n.clone()
}

fn est_table(fit: &Fit, th: &[f64], se: &[f64]) -> String {
    let mut s = String::new();
    s += "                        Estimated regression weights\n\n";
    s += "                                              Standard\n";
    s += "    Parameter              Estimate           Error       z Value     P Value\n";
    s += "    ---------              --------           --------    -------     -------\n";
    for (h, ks) in blocks(fit) {
        if !h.is_empty() {
            s += &format!("    {h}\n    {}\n", "-".repeat(h.len()));
        }
        for k in ks {
            let z = if se[k] > 0.0 { th[k] / se[k] } else { f64::NAN };
            s += &format!("    {:<20}{:11.4}{:19.4}{:11.4}{:12.4}\n", short_name(fit, k), th[k], se[k], z, p_two(z));
        }
    }
    s
}

fn or_table(fit: &Fit, th: &[f64], se: &[f64]) -> String {
    let logit = fit.link == 0 || matches!(fit.fam, Some(Fam::Nominal));
    let count = matches!(fit.fam, Some(Fam::Poisson | Fam::NegBin));
    if !(logit || count) {
        return String::new();
    }
    // SuperMix's headings: "Odds Ratio and 95% Odds Ratio ..." but "Event Rate Ratio and 95% Event Rate ..."
    let (what, col, ind) = if count { ("Event Rate Ratio", "Event Rate", "      ") } else { ("Odds Ratio", "Odds Ratio", "        ") };
    let mut s = format!("\n\n{ind}{what} and 95% {col} Confidence Intervals\n\n");
    s += "                                                                Bounds\n";
    s += &format!("    Parameter              Estimate   {:>16}      Lower       Upper\n", col);
    s += &format!("    ---------              --------   {:>16}      -----       -----\n", "-".repeat(col.len()));
    for (h, ks) in blocks(fit) {
        if !h.is_empty() {
            s += &format!("    {h}\n    {}\n", "-".repeat(h.len()));
        }
        for k in ks {
            s += &format!("    {:<20}{:11.4}{:19.4}{:11.4}{:12.4}\n", short_name(fit, k), th[k], th[k].exp(), (th[k] - 1.959964 * se[k]).exp(), (th[k] + 1.959964 * se[k]).exp());
        }
    }
    s
}

fn cov_block(names: &[String], phi: &Mat, title: &str, digits: usize) -> String {
    let q = names.len();
    let mut s = format!("\n\n   {title}\n\n\n                 ");
    for n in names {
        s += &format!("{:>15}", n);
    }
    s += "\n\n";
    for r in 0..q {
        s += &format!("   {:<12}", names[r]);
        for c in 0..=r {
            s += &format!("{:15.*}", digits, phi[(r, c)]);
        }
        s += "\n";
    }
    s
}

fn corr(phi: &Mat) -> Mat {
    let q = phi.r;
    let mut c = Mat::zeros(q, q);
    for i in 0..q {
        for j in 0..q {
            let d = (phi[(i, i)] * phi[(j, j)]).sqrt();
            c[(i, j)] = if d > 0.0 { phi[(i, j)] / d } else { 0.0 };
        }
    }
    c
}

fn per_unit_counts(v: &[usize]) -> String {
    let mut s = String::new();
    for ch in v.chunks(12) {
        s += " ";
        for x in ch {
            s += &format!("{:6}", x);
        }
        s += "\n";
    }
    s
}

/// SuperMix-style output for a fit. `stem` names the syntax file shown at the top; `when` is
/// printed as the date of the analysis.
pub fn report(fit: &Fit, stem: &str, when: &str) -> String {
    if fit.kind == "categorical" {
        categorical(fit, stem, when)
    } else {
        continuous(fit, stem, when)
    }
}

fn header(module: &str, stem: &str, when: &str, fit: &Fit) -> String {
    let mut s = String::new();
    s += "         o----------------------------------------------------------o\n";
    s += "         |                                                          |\n";
    s += &format!("         |   {:<55}|\n", format!("RustMix for {module}"));
    s += &format!("         |   {:<55}|\n", "models and output in the layout of SuperMix 2.1");
    s += "         |                                                          |\n";
    if !when.is_empty() {
        s += &format!("         |   {:<55}|\n", format!("Date of analysis: {when}"));
        s += "         |                                                          |\n";
    }
    s += "         o----------------------------------------------------------o\n\n";
    s += &format!(" The following lines were read from file {stem}.inp\n    \n");
    for l in write_inp(&fit.spec).lines() {
        s += &format!(" {l}\n");
    }
    s += "   \n";
    s
}

fn categorical(fit: &Fit, stem: &str, when: &str) -> String {
    let ds = &fit.design;
    let ch = fit.channels.as_ref().unwrap();
    let fam = fit.fam.unwrap();
    let mut s = header("Categorical Outcomes", stem, when, fit);
    s += "\n\n\n";
    let t1 = fit.spec.title1.clone().unwrap_or_default();
    let t2 = fit.spec.title2.clone().unwrap_or_default();
    s += &boxed(&[&t1, &t2], 1);
    s += "\n\n             Model and Data Descriptions\n\n";
    s += &format!("    {:<41}= {}\n", "Sampling Distribution", dist_name(fit));
    s += &format!("    {:<41}= {}\n", "Link Function", link_name(fit));
    if fit.levels == 3 {
        s += &format!("    {:<41}= {}\n", "Number of Level-3 Units", fit.k);
        s += &format!("    {:<41}= {}\n", "Number of Level-2 Units", fit.j);
        s += &format!("    {:<41}= {}\n", "Number of Level-1 Units", ds.n());
        s += "    Number of Level-2 Units per Level-3 Unit = \n";
        s += &per_unit_counts(&fit.n_per3);
    } else {
        s += &format!("    {:<43}{}\n", "Number of Level-2 Units", fit.j);
        s += &format!("    {:<43}{}\n", "Number of Level-1 Units", ds.n());
        s += "    Number of Level-1 Units per Level-2 Unit = \n";
        s += &per_unit_counts(&fit.n_per2);
    }
    if ds.n() < ds.n_all {
        s += &format!("\n    {} of the {} records were dropped for missing values\n", ds.n_all - ds.n(), ds.n_all);
    }
    s += "\n\n\n";
    s += &boxed(&["Descriptive statistics for all the variables in the model"], 5);
    s += "                                                            Standard\n";
    s += "    Variable             Minimum     Maximum        Mean   Deviation\n";
    s += "    --------             -------     -------        ----   ---------\n";
    let dep = &fit.spec.dependent[0];
    if matches!(fam, Fam::Poisson | Fam::NegBin) || !fit.spec.ntrials.is_empty() {
        let (a, b, m, sd) = mean_sd(&ds.y);
        s += &format!("    {:<16}{:12.4}{:12.4}{:12.4}{:12.4}\n", dep, a, b, m, sd);
    } else {
        let cats = if ch.cats.is_empty() { vec![0.0, 1.0] } else { ch.cats.clone() };
        for (k, c) in cats.iter().enumerate() {
            let v: Vec<f64> = ds.y.iter().map(|y| if y == c { 1.0 } else { 0.0 }).collect();
            let (a, b, m, sd) = mean_sd(&v);
            s += &format!("    {:<16}{:12.4}{:12.4}{:12.4}{:12.4}\n", format!("{dep}{}", k + 1), a, b, m, sd);
        }
    }
    let mut shown: Vec<String> = Vec::new();
    for (names, cols) in [(&ds.xnames, &ds.x), (&ds.z2names, &ds.z2), (&ds.z3names, &ds.z3)] {
        for (n, c) in names.iter().zip(cols.iter()) {
            if shown.contains(n) || (fam == Fam::Ordinal && n.eq_ignore_ascii_case("intercept")) {
                continue;
            }
            shown.push(n.clone());
            let (a, b, m, sd) = mean_sd(c);
            s += &format!("    {:<16}{:12.4}{:12.4}{:12.4}{:12.4}\n", n, a, b, m, sd);
        }
    }
    s += "     \n";
    if let Some(cv) = fit.spec.crosstab.first() {
        if let Some(xv) = crosstab_col(fit, cv) {
            s += &format!("\n Two-way table of Response Variable by {cv}\n {}\n", "-".repeat(39 + cv.len()));
            s += "      Y-Category    X-Category     Frequency\n      ----------    ----------     ---------\n";
            let mut ys: Vec<f64> = ds.y.clone();
            ys.sort_by(|a, b| a.partial_cmp(b).unwrap());
            ys.dedup();
            let mut xs = xv.clone();
            xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
            xs.dedup();
            for yv in &ys {
                for x in &xs {
                    let n = ds.y.iter().zip(&xv).filter(|(a, b)| *a == yv && *b == x).count();
                    s += &format!("{:16}{:14.2}{:14}\n", crate::data::fmtnum(*yv), x, n);
                }
            }
            s += &format!("{:>30}{:14}\n", "Total:", ds.n());
        }
    }
    // the model without random effects
    if let Some(f0) = &fit.fixed0 {
        let n = ds.n() as f64;
        let k0 = f0.theta.len();
        let df = ds.n() - k0;
        let dev = f0.lr;
        let ll0 = f0.ll_print;
        s += "\n\n\n";
        s += &boxed(&["Results for the model without any random effects"], 5);
        s += "\n                        Goodness of fit statistics\n\n";
        s += "    Statistic                                    Value          DF          Ratio\n";
        s += "    ---------                                    -----          --          -----\n";
        s += &format!("    {:<36}{:14.4}{:12}{:15.4}\n", "Likelihood Ratio Chi-square", dev, df, dev / df as f64);
        s += &format!("    {:<36}{:14.4}{:12}{:15.4}\n", "Pearson Chi-square", f0.pearson, df, f0.pearson / df as f64);
        s += &format!("    {:<36}{:14.4}\n", "Log Likelihood", ll0);
        s += &format!("    {:<36}{:14.4}\n", "Akaike Information Criterion", -2.0 * ll0 + 2.0 * k0 as f64);
        s += &format!("    {:<36}{:14.4}\n\n\n", "Schwarz Criterion", -2.0 * ll0 + k0 as f64 * n.ln());
        s += &est_table(fit, &f0.theta, &f0.se);
        s += &or_table(fit, &f0.theta, &f0.se);
        s += &scale_note(fit);
        s += "    \n";
    }
    let meth = match fit.method.as_str() {
        "NADAP" => "Optimization Method: Non-Adaptive Quadrature",
        "MAP" => "Optimization Method: MAP and Adaptive Quadrature",
        _ => "Optimization Method: Adaptive Quadrature",
    };
    s += "\n\n\n";
    s += &boxed(&[meth], 5);
    let dev = fit.deviance();
    let k = fit.nfree as f64;
    s += "    \n";
    s += &format!("    {:<29}{:16}\n", "Number of quadrature points =", fit.nq);
    s += &format!("    {:<29}{:16}\n", "Number of free parameters =", fit.nfree);
    s += &format!("    {:<29}{:16}\n", "Number of iterations used =", fit.iter);
    s += "    \n";
    s += &format!("    {:<29}{:16.5}\n", "-2lnL (deviance statistic) =", dev);
    s += &format!("    {:<29}{:16.5}\n", "Akaike Information Criterion", dev + 2.0 * k);
    s += &format!("    {:<29}{:16.5}\n\n\n", "Schwarz Criterion", dev + k * (ds.n() as f64).ln());
    s += &est_table(fit, &fit.theta, &fit.se);
    s += &or_table(fit, &fit.theta, &fit.se);
    s += &scale_note(fit);
    let nf = fit.nf;
    let mut off = nf;
    let levels: Vec<(usize, usize, &Vec<String>)> = if fit.levels == 3 { vec![(2, fit.q, &fit.rnames), (3, fit.q3, &fit.r3names)] } else { vec![(2, fit.q, &fit.rnames)] };
    for (lev, q, names) in levels {
        if q == 0 {
            continue;
        }
        let np = q * (q + 1) / 2;
        s += &format!("\n\n                   Estimated level {lev} variances and covariances\n\n");
        s += "                                                   Standard  \n";
        s += "    Parameter                       Estimate       Error        z Value   P Value\n";
        s += "    ---------                       --------       --------     -------   -------\n";
        for (e, (r, c)) in vech_rc(q).into_iter().enumerate() {
            let k = off + e;
            if fit.shared_signs.is_some() && r != c {
                continue;
            }
            let z = if fit.se[k] > 0.0 { fit.theta[k] / fit.se[k] } else { f64::NAN };
            s += &format!("    {:<28}{:12.4}{:15.4}{:12.4}{:10.4}\n", format!("{}/{}", names[r], names[c]), fit.theta[k], fit.se[k], z, p_two(z));
        }
        let phi = unvech(&fit.theta[off..off + np], q);
        s += &cov_block(names, &phi, &format!("Level {lev} covariance matrix"), 6);
        s += &cov_block(names, &corr(&phi), &format!("Level {lev} correlation matrix"), 6);
        if fit.levels == 2 && fam != Fam::Poisson && fam != Fam::NegBin {
            let (rv, txt) = latent_var(fit.link);
            let ints: Vec<usize> = (0..q).filter(|r| names[*r].to_lowercase().starts_with("intercept") || names[*r].to_lowercase().starts_with("intcept")).collect();
            for (m, r) in ints.iter().enumerate() {
                let v = phi[(*r, *r)];
                let rvs = if fit.link == 1 { "1".to_string() } else if fit.link == 0 { "(pi*pi/3)".into() } else { "(pi*pi/6)".into() };
                let title = if ints.len() > 1 { format!("Calculation of intracluster correlation ({:02})", m + 1) } else { "Calculation of the intracluster correlation".into() };
                s += &format!("\n\n\n {title}\n {}\n", "-".repeat(title.len()));
                s += &format!(" residual variance = {txt}\n cluster  variance = {:10.4}\n\n", v);
                s += &format!(" intracluster correlation = {:10.4} / ({:11.4} + {rvs}) = {:.3}\n", v, v, v / (v + rv));
            }
        }
        off += np;
    }
    if let Some(pa) = &fit.pa {
        s += "\n\n                        Population Average Estimates\n";
        s += "                (marginalized as in Hedeker et al., 2018, by SuperMix 2.1's rule)\n\n";
        let mut se = pa.se.clone();
        se.resize(nf, 0.0);
        let mut th = pa.theta.clone();
        th.resize(nf, 0.0);
        s += &est_table(fit, &th, &se)["                        Estimated regression weights\n\n".len()..];
        s += &or_table(fit, &th, &se);
    }
    s += &transforms_section(fit);
    s += "\n\n\n";
    s += &boxed(&[&format!("RustMix: {} iterations", fit.iter)], 5);
    s
}

fn crosstab_col(fit: &Fit, name: &str) -> Option<Vec<f64>> {
    let ds = &fit.design;
    if let Some(k) = ds.xnames.iter().position(|n| n == name) {
        return Some(ds.x[k].clone());
    }
    ds.crosstab.clone()
}

fn continuous(fit: &Fit, stem: &str, when: &str) -> String {
    let ds = &fit.design;
    let mut s = header("Continuous Outcomes", stem, when, fit);
    s += "\n";
    if let Some(f) = &fit.errorform {
        s += &format!(" Autocorrelated error structure: {}\n\n", f.to_uppercase());
    }
    s += " Numbers of observations \n ----------------------- \n";
    if fit.levels == 3 {
        s += &format!(" Level 3 observations = {:8}\n", fit.k);
    }
    s += &format!(" Level 2 observations = {:8}\n", fit.j);
    s += &format!(" Level 1 observations = {:8}\n\n", ds.n());
    for (c, ch) in fit.n_per2.chunks(8).enumerate() {
        s += " N2     :";
        for i in 0..ch.len() {
            s += &format!("{:8}", c * 8 + i + 1);
        }
        s += "\n N1     :";
        for v in ch {
            s += &format!("{:8}", v);
        }
        s += "\n";
    }
    if ds.n() < ds.n_all {
        s += &format!("\n {} of the {} records were dropped for missing values\n", ds.n_all - ds.n(), ds.n_all);
    }
    s += "\n Descriptive statistics for all variables\n ----------------------------------------\n\n";
    s += " Variable                   Minimum       Maximum         Mean      Stand. Dev.\n\n";
    let row = |n: &str, v: &[f64]| {
        let (a, b, m, sd) = mean_sd(v);
        format!(" {:<21}{:12.4}{:14.4}{:14.4}{:15.4}\n", n, a, b, m, sd)
    };
    s += " Dependent\n ---------\n";
    s += &row(&fit.spec.dependent[0], &ds.y);
    s += "\n Random-Effects\n --------------\n";
    for (n, c) in ds.z3names.iter().zip(&ds.z3) {
        s += &row(&format!("{:<16} (3)", n), c);
    }
    for (n, c) in ds.z2names.iter().zip(&ds.z2) {
        s += &row(&format!("{:<16} (2)", n), c);
    }
    if ds.z1.is_empty() {
        s += &row(&format!("{:<16} (1)", "intercept"), &vec![1.0; ds.n()]);
    } else {
        for (n, c) in ds.z1names.iter().zip(&ds.z1) {
            s += &row(&format!("{:<16} (1)", n), c);
        }
    }
    s += "\n Fixed Regressor(s)\n ------------------\n";
    for (n, c) in ds.xnames.iter().zip(&ds.x) {
        s += &row(n, c);
    }
    let t1 = fit.spec.title1.clone().unwrap_or_default();
    let t2 = fit.spec.title2.clone().unwrap_or_default();
    s += "\n\n";
    s += &boxed(&[&t1, &t2], 1);
    s += "\n\n Maximum likelihood estimates\n ----------------------------\n\n Fixed regressor(s)\n ------------------\n";
    s += "  Variable                 Estimate      Std.Err.      Z-value       p-value\n";
    s += "  -------                  --------      --------      -------       -------\n";
    for k in 0..fit.nf {
        if fit.aliased_fixed.contains(&k) {
            s += &format!("  {:<20}{:>13}   (aliased, fixed at 0)\n", fit.fnames[k], "0.00000");
            continue;
        }
        let z = fit.theta[k] / fit.se[k];
        s += &format!("  {:<20}{:13.5}{:14.5}{:14.5}{:14.5}\n", fit.fnames[k], fit.theta[k], fit.se[k], z, p_two(z));
    }
    let dev = fit.deviance();
    let k = fit.nfree as f64;
    s += "\n";
    s += &format!(" {:<31}={:14.4}\n", "Log Likelihood", fit.ll);
    s += &format!(" {:<31}={:14.4}\n", "-2 Log Likelihood (Deviance)", dev);
    s += &format!(" {:<31}={:14.4}\n", "Akaike's Information Criterion", dev + 2.0 * k);
    s += &format!(" {:<31}={:14.4}\n", "Schwarz's Bayesian Criterion", dev + k * (fit.j as f64).ln());
    s += &format!(" {:<31}={:14}\n\n", "Number of free parameters", fit.nfree);
    s += " Variance/covariance components\n ------------------------------\n";
    let nf = fit.nf;
    let mut off = nf;
    let mut lv: Vec<(usize, usize, Vec<String>)> = Vec::new();
    if fit.kind == "linear_ar" {
        lv.push((2, fit.q, ds.z2names.clone()));
    } else {
        if fit.levels == 3 {
            lv.push((3, fit.q3, ds.z3names.clone()));
        }
        if fit.q > 0 {
            lv.push((2, fit.q, ds.z2names.clone()));
        }
        lv.push((1, fit.q1, if ds.z1names.is_empty() { vec!["intercept".into()] } else { ds.z1names.clone() }));
    }
    let mut mats = Vec::new();
    for (lev, q, names) in &lv {
        let np = q * (q + 1) / 2;
        s += &format!("\n  Level {lev}                               Estimate     Std.Err.      Z-value   p-value\n");
        s += "  -------                               --------     --------      -------   -------\n";
        for (e, (r, c)) in vech_rc(*q).into_iter().enumerate() {
            let kk = off + e;
            let z = fit.theta[kk] / fit.se[kk];
            let al = fit.aliased_var.contains(&(kk - nf));
            if al {
                s += &format!("  {:<16}/{:<16}{:13.5}   (aliased, fixed at 0)\n", names[r], names[c], 0.0);
            } else {
                s += &format!("  {:<16}/{:<16}{:13.5}{:13.5}{:13.5}{:10.5}\n", names[r], names[c], fit.theta[kk], fit.se[kk], z, p_two(z));
            }
        }
        mats.push((*lev, names.clone(), unvech(&fit.theta[off..off + np], *q)));
        off += np;
    }
    if fit.kind == "linear_ar" {
        let z = fit.theta[off] / fit.se[off];
        s += "\n  Residual variance\n";
        s += &format!("  {:<33}{:13.5}{:13.5}{:13.5}{:10.5}\n", "", fit.theta[off], fit.se[off], z, p_two(z));
        s += "\n  Autocorrelation term(s)\n";
        for a in 0..fit.nac {
            let kk = off + 1 + a;
            let z = fit.theta[kk] / fit.se[kk];
            s += &format!("  {:<33}{:13.5}{:13.5}{:13.5}{:10.5}\n", format!("AutoCor{}", a + 1), fit.theta[kk], fit.se[kk], z, p_two(z));
        }
    }
    for (lev, names, phi) in mats {
        if names.is_empty() {
            continue;
        }
        s += &format!("\n Level {lev} Covariance Matrix\n -------------------------\n\n               ");
        for n in &names {
            s += &format!("{:>15}", n);
        }
        s += "\n";
        for r in 0..names.len() {
            s += &format!("   {:<12}", names[r]);
            for c in 0..=r {
                s += &format!("{:15.5}", phi[(r, c)]);
            }
            s += "\n";
        }
        let cr = corr(&phi);
        s += &format!("\n Level {lev} Correlation Matrix\n --------------------------\n\n               ");
        for n in &names {
            s += &format!("{:>15}", n);
        }
        s += "\n";
        for r in 0..names.len() {
            s += &format!("   {:<12}", names[r]);
            for c in 0..=r {
                s += &format!("{:15.4}", cr[(r, c)]);
            }
            s += "\n";
        }
    }
    if fit.kind == "linear" && fit.q > 0 && fit.levels == 2 {
        // intraclass correlation for a random intercept
        if let (Some(i2), Some(i1)) = (ds.z2names.iter().position(|n| n.eq_ignore_ascii_case("intercept")), Some(0)) {
            let v2 = unvech(&fit.theta[nf..nf + fit.q * (fit.q + 1) / 2], fit.q)[(i2, i2)];
            let v1 = fit.theta[nf + fit.q * (fit.q + 1) / 2 + i1];
            s += &format!("\n Intracluster correlation (level-2 intercept variance / total) = {:.4}\n", v2 / (v2 + v1));
        }
    }
    s += &transforms_section(fit);
    s += &format!("\n Iterations used: {}\n", fit.iter);
    s += "\n o---------------------------------------------------o \n |  End of RustMix Analysis for Continuous Outcomes  | \n o---------------------------------------------------o \n";
    s
}

/// names of theta's entries as SuperMix's transform table prints them (Var(intercept), ...)
fn transform_names(fit: &Fit) -> Vec<String> {
    let mut n: Vec<String> = fit.fnames[..fit.nf].to_vec();
    if fit.kind.starts_with("linear") {
        n.extend(fit.vnames.iter().cloned());
    } else {
        for names in [&fit.rnames, &fit.r3names] {
            for (r, c) in crate::mat::vech_rc(names.len()) {
                n.push(if r == c { format!("Var({})", names[r]) } else { format!("Cov({},{})", names[r], names[c]) });
            }
        }
    }
    n.resize(fit.theta.len(), String::new());
    n
}

fn transform_table(names: &[String], theta: &[f64], tr: &[crate::fit::TransformResult]) -> String {
    let mut s = String::new();
    // SuperMix's rule widths: 77 dashes for one transform, 85 for two, 90 for three (more: a guess)
    let dash = format!("  {}\n", "-".repeat(match tr.len() { 0 | 1 => 77, 2 => 85, n => 60 + 10 * n }));
    s += &dash;
    s += "    Coefficients                                      Estimate    Transform No.   \n";
    s += &" ".repeat(60);
    for k in 0..tr.len() {
        s += &format!("{:10}", k + 1);
    }
    s += "\n";
    s += &dash;
    for (i, v) in theta.iter().enumerate() {
        s += &format!("{:6} {:<40}{:>13.5}", i + 1, names.get(i).map(|x| x.as_str()).unwrap_or(""), v);
        for t in tr {
            s += &format!("{:10.4}", t.coef.get(i).copied().unwrap_or(0.0));
        }
        s += "\n";
    }
    s += "   \n";
    let row = |lab: &str, f: &dyn Fn(&crate::fit::TransformResult) -> f64| -> String {
        let mut l = format!("{:<60}", format!("    {lab}"));
        for t in tr {
            l += &format!("{:10.4}", f(t));
        }
        l + "\n"
    };
    s += &row("Transform Estimate", &|t| t.est);
    s += &row("Standard Error", &|t| t.se);
    s += &row("Z-Statistic", &|t| t.est / t.se);
    s += &row("Exceedence Pobability", &|t| crate::math::p_two(t.est / t.se));
    s
}

/// SuperMix's TESTING OF TRANSFORMS and, with population-average estimates, their transforms
fn transforms_section(fit: &Fit) -> String {
    let (tr, pa, notes) = crate::fit::transforms(fit);
    if tr.is_empty() {
        return String::new();
    }
    let mut s = String::from("\n\n");
    s += "            |--------------------------------------| \n";
    s += "            |        TESTING OF TRANSFORMS         | \n";
    s += "            |  (General Linear Hypothesis Testing) | \n";
    s += "            |--------------------------------------| \n\n\n";
    let names = transform_names(fit);
    s += &transform_table(&names, &fit.theta, &tr);
    if let (false, Some(p)) = (pa.is_empty(), &fit.pa) {
        s += "\n\n     Population average results for Linear transforms \n";
        s += "     ------------------------------------------------ \n\n";
        s += &transform_table(&names[..p.theta.len()], &p.theta, &pa);
    }
    for n in notes {
        s += &format!("\n Note: {n}\n");
    }
    s
}

/// `Scale=deviance` or `Scale=pearson` (count and binomial models): SuperMix prints
/// phi = sqrt(chi-square / d) after each table of estimates, with the chi-square of the model
/// without random effects and d = N - the model's number of free parameters (Manual 10.2.10), and
/// doesn't change the standard errors. SuperMix 2.1 uses the likelihood-ratio chi-square for both
/// options; rustmix uses the Pearson chi-square when asked for it, unless `compat`.
pub fn scale_phi(fit: &Fit) -> Option<(f64, bool)> {
    let sc = fit.spec.scale.as_deref()?.to_lowercase();
    if !(sc == "deviance" || sc == "pearson") || !(fit.spec.model == "count" || fit.spec.model == "binary") {
        return None;
    }
    let f0 = fit.fixed0.as_ref()?;
    let pearson = sc == "pearson";
    let stat = if pearson && !fit.spec.compat { f0.pearson } else { f0.lr };
    let d = fit.design.n() as f64 - fit.nfree as f64;
    (d > 0.0).then(|| ((stat / d).max(0.0).sqrt(), pearson))
}

fn scale_note(fit: &Fit) -> String {
    match scale_phi(fit) {
        None => String::new(),
        Some((phi, true)) => format!("    SCALE{:>18.4}\n\n\n Note: The scale parameter estimate is based on the Pearson Chi-square value\n       phi = Square Root of (The Pearson Chi-square value/degrees of freedom)\n", phi),
        Some((phi, false)) => format!("    SCALE{:>18.4}\n\n\n Note: The scale parameter estimate is based on the Likelihood Ratio (LR) Chi-square\n       phi = Square Root of (The LR Chi-square value/degrees of freedom)\n", phi),
    }
}
