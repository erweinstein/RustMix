//! Model fitting: two- and three-level models for categorical outcomes (ports of the R package's
//! engine.R and engine3.R), and the dispatch to the linear models (linear.rs). Every fit returns a
//! `Fit`, which the report and results-file writers read.

use crate::data::Dataset;
use crate::design::{channels, design, link_code, run_ptr, runs, runs2, Channels, Design, Fam};
use crate::glmm::{self, Data};
use crate::glmm3::{self, Data3};
use crate::mat::{unvech, vech, vech_names, vech_rc, Mat};
use crate::math::{gauss_hermite, link_cdf, link_inv};
use crate::spec::Spec;

#[derive(Clone, Debug, Default)]
pub struct Fixed0 {
    pub theta: Vec<f64>,
    pub se: Vec<f64>,
    pub ll: f64,
    pub iter: usize,
    pub pearson: f64,
    /// what SuperMix prints as its likelihood-ratio chi-square and log-likelihood: -2 lnL and lnL,
    /// except for counts, where they are the deviance against the saturated model and the
    /// log-likelihood without the terms in y alone
    pub lr: f64,
    pub ll_print: f64,
}

/// Population-average estimates (marginalized fixed effects) with delta-method standard errors
#[derive(Clone, Debug, Default)]
pub struct PopAve {
    pub theta: Vec<f64>,
    pub se: Vec<f64>,
    /// their covariance matrix (delta method)
    pub vcov: Mat,
}

/// A linear transform of the parameters (SuperMix's TESTING OF TRANSFORMS): its coefficients over
/// theta (or over the population-average estimates), estimate L'theta and SE sqrt(L'VL)
#[derive(Clone, Debug, Default)]
pub struct TransformResult {
    pub name: String,
    pub coef: Vec<f64>,
    pub est: f64,
    pub se: f64,
}

#[derive(Clone, Debug, Default)]
pub struct Fit {
    pub spec: Spec,
    /// "categorical", "linear" or "linear_ar"
    pub kind: String,
    pub fam: Option<Fam>,
    pub link: i32,
    pub levels: usize,
    pub design: Design,
    pub channels: Option<Channels>,
    pub theta: Vec<f64>,
    pub se: Vec<f64>,
    pub vcov: Mat,
    pub vcov_free: Mat,
    pub ll: f64,
    pub ll_units: Vec<f64>,
    pub nfree: usize,
    pub iter: usize,
    /// per iteration: -lnL before, after, gradient norm, iteration, step halvings
    pub history: Vec<[f64; 5]>,
    pub fnames: Vec<String>,
    /// names of the variance parameters (after the fixed part of theta)
    pub vnames: Vec<String>,
    pub rnames: Vec<String>,
    pub r3names: Vec<String>,
    pub nf: usize,
    pub q: usize,
    pub q3: usize,
    pub j: usize,
    pub k: usize,
    pub fixed0: Option<Fixed0>,
    pub eb_mean: Vec<f64>,
    pub eb_cov: Vec<f64>,
    pub eb3_mean: Vec<f64>,
    pub eb3_cov: Vec<f64>,
    pub unit_ids: Vec<f64>,
    pub unit3_ids: Vec<f64>,
    /// level-1 records per level-2 unit, level-2 units per level-3 unit
    pub n_per2: Vec<usize>,
    pub n_per3: Vec<usize>,
    pub nq: usize,
    pub method: String,
    pub alpha: f64,
    pub pa: Option<PopAve>,
    // linear models
    pub q1: usize,
    pub aliased_fixed: Vec<usize>,
    pub aliased_var: Vec<usize>,
    pub vcov_fixed: Mat,
    pub vcov_var: Mat,
    pub errorform: Option<String>,
    pub nac: usize,
    pub start_ll: Option<f64>,
    pub start_theta: Vec<f64>,
    pub warnings: Vec<String>,
    /// nominal models with the independent pattern (SuperMix's shared-effect model): the sign of
    /// every category scale t_rc (level 2, then level 3); the variances in theta are t_rc^2
    pub shared_signs: Option<(Vec<f64>, Vec<f64>)>,
}

impl Default for Mat {
    fn default() -> Mat {
        Mat::zeros(0, 0)
    }
}

impl Fit {
    pub fn deviance(&self) -> f64 {
        -2.0 * self.ll
    }
    pub fn n(&self) -> usize {
        self.design.n()
    }
}

/// Fit the model a specification describes, to `data`
pub fn fit(spec: &Spec, data: &Dataset, threads: usize) -> Result<Fit, String> {
    let mut f = fit_model(spec, data, threads)?;
    // SuperMix 2.1 with a scale choice for binomial outcomes: the standard errors of the model
    // without random effects are multiplied by (its Pearson chi-square / (N - free parameters))^(1/4)
    if spec.compat && spec.model == "binary" && f.design.nt.iter().any(|n| *n > 1.0) && matches!(spec.scale.as_deref(), Some("deviance" | "pearson")) {
        let d = f.design.n() as f64 - f.nfree as f64;
        if let Some(f0) = f.fixed0.as_mut() {
            if d > 0.0 {
                let k = (f0.pearson / d).max(0.0).powf(0.25);
                f0.se.iter_mut().for_each(|s| *s *= k);
            }
        }
    }
    let uni = [&spec.cov2pattype, &spec.cov3pattype].iter().any(|t| t.as_deref().map(|t| t.to_lowercase().starts_with("unidim")).unwrap_or(false));
    if uni {
        f.warnings.push(if spec.model == "continuous" {
            "The unidimensional covariance pattern is fitted as correlated, as SuperMix 2.1's continuous engine does.".into()
        } else {
            "The unidimensional covariance pattern is fitted as correlated; SuperMix 2.1's categorical engine stops with an error for it.".into()
        });
    }
    Ok(f)
}

fn fit_model(spec: &Spec, data: &Dataset, threads: usize) -> Result<Fit, String> {
    if spec.model == "continuous" {
        if spec.autocor.as_deref().map(|a| a != "none").unwrap_or(false) {
            return crate::linear::fit_linear_ar(spec, data);
        }
        return crate::linear::fit_linear(spec, data);
    }
    if spec.model == "nominal" && spec.cov2pattype.as_deref() == Some("independent") && !spec.l2random.is_empty() {
        return fit_nominal_shared(spec, data, threads);
    }
    if !spec.level3id.is_empty() && !spec.l3random.is_empty() {
        return fit3(spec, data, threads);
    }
    let mut f = fit2(spec, data, threads)?;
    if spec.model.eq_ignore_ascii_case("count") && spec.opt("method").map(|m| m.eq_ignore_ascii_case("NADAP")).unwrap_or(false) && !spec.l2random.is_empty() {
        f.warnings.push(if spec.compat {
            "Non-adaptive quadrature by SuperMix 2.1's rule for count models (its points too close together, its weights adding to less than 1), to reproduce its results.".into()
        } else {
            "Non-adaptive quadrature: Gauss-Hermite points of the random effects' normal distribution. SuperMix 2.1 uses another rule for count models, so its -2lnL and estimates differ (by 0.08 in -2lnL on its ASPART example with 20 points); tick \"Reproduce SuperMix 2.1's non-adaptive rule\" on the Configuration tab to get its numbers.".into()
        });
    }
    Ok(f)
}

// ------------------------------------------------------------------------------------------
// helpers

/// equality constraints and fixed values: theta = A free + b, A of 0/1 columns
#[derive(Clone, Debug)]
pub struct PMap {
    pub idx: Vec<Option<usize>>,
    pub nfree: usize,
    pub b: Vec<f64>,
    pub free_index: Vec<usize>,
}

impl PMap {
    pub fn new(codes: &[i64], start: &[f64]) -> PMap {
        let mut free: Vec<i64> = Vec::new();
        for c in codes {
            if *c > 0 && !free.contains(c) {
                free.push(*c);
            }
        }
        let idx: Vec<Option<usize>> = codes.iter().map(|c| if *c > 0 { free.iter().position(|f| f == c) } else { None }).collect();
        let b = codes.iter().zip(start).map(|(c, s)| if *c == 0 { *s } else { 0.0 }).collect();
        let free_index = free.iter().map(|f| codes.iter().position(|c| c == f).unwrap()).collect();
        PMap { idx, nfree: free.len(), b, free_index }
    }
    pub fn theta(&self, fr: &[f64]) -> Vec<f64> {
        self.idx.iter().zip(&self.b).map(|(i, b)| i.map(|k| fr[k]).unwrap_or(*b)).collect()
    }
    pub fn grad(&self, g: &[f64]) -> Vec<f64> {
        let mut o = vec![0.0; self.nfree];
        for (i, k) in self.idx.iter().enumerate() {
            if let Some(k) = k {
                o[*k] += g[i];
            }
        }
        o
    }
    pub fn hess(&self, h: &[f64]) -> Mat {
        let n = self.idx.len();
        let mut o = Mat::zeros(self.nfree, self.nfree);
        for c in 0..n {
            if let Some(kc) = self.idx[c] {
                for r in 0..n {
                    if let Some(kr) = self.idx[r] {
                        o[(kr, kc)] += h[r + c * n];
                    }
                }
            }
        }
        o
    }
    /// A V A'
    pub fn expand(&self, v: &Mat) -> Mat {
        let n = self.idx.len();
        let mut o = Mat::zeros(n, n);
        for c in 0..n {
            if let Some(kc) = self.idx[c] {
                for r in 0..n {
                    if let Some(kr) = self.idx[r] {
                        o[(r, c)] = v[(kr, kc)];
                    }
                }
            }
        }
        o
    }
    pub fn rows_fixed(&self) -> Vec<bool> {
        self.idx.iter().map(|i| i.is_none()).collect()
    }
}

/// codes of the (co)variance elements of one level, given its pattern type (R's .cov_codes)
pub fn cov_codes(q: usize, ty: &str, user: &[f64], offset: usize) -> Vec<i64> {
    let rc = vech_rc(q);
    let mut pc: Vec<i64> = (0..rc.len()).map(|k| (offset + k + 1) as i64).collect();
    if ty == "independent" {
        for (k, (r, c)) in rc.iter().enumerate() {
            if r != c {
                pc[k] = 0;
            }
        }
    }
    if ty == "user-defined" && !user.is_empty() {
        pc = (0..rc.len()).map(|k| user.get(k).copied().unwrap_or(0.0)).map(|u| if u == 0.0 { 0 } else { offset as i64 + u as i64 }).collect();
    }
    pc
}

fn fix_codes(spec: &Spec, nf: usize) -> Result<Vec<i64>, String> {
    let mut c: Vec<i64> = (1..=nf as i64).collect();
    if spec.fixpattype.as_deref() == Some("user-defined") && !spec.fixpat.is_empty() {
        if spec.fixpat.len() != nf {
            return Err(format!("FixPat needs {nf} values"));
        }
        c = spec.fixpat.iter().map(|v| *v as i64).collect();
    }
    Ok(c)
}

/// lower Cholesky factor of every unit's covariance (n units of q x q), the square roots of the
/// diagonal where it fails
fn cholv(cv: &[f64], n: usize, q: usize) -> Vec<f64> {
    let mut out = Vec::with_capacity(n * q * q);
    for j in 0..n {
        let m = &cv[j * q * q..(j + 1) * q * q];
        match crate::la::chol_lower(m, q) {
            Some(l) => out.extend(l),
            None => {
                let mut l = vec![0.0; q * q];
                for r in 0..q {
                    l[r + r * q] = m[r + r * q].max(1e-8).sqrt();
                }
                out.extend(l)
            }
        }
    }
    out
}

fn rep_chol(phi: &Mat, n: usize) -> Option<Vec<f64>> {
    let l = phi.chol()?;
    let mut o = Vec::with_capacity(n * l.d.len());
    for _ in 0..n {
        o.extend_from_slice(&l.d);
    }
    Some(o)
}

fn opt_conv(spec: &Spec) -> (f64, usize, usize, String) {
    (spec.opt_f64("converge", 1e-4), spec.opt_usize("maxiter", 100), spec.opt_usize("nquadpts", 10).max(1), spec.opt("method").unwrap_or("ADAP").to_uppercase())
}

struct Ev {
    ll: f64,
    ll_units: Vec<f64>,
    grad: Vec<f64>,
    hess: Mat,
}

/// Newton-Raphson with step-halving (R's .newton); f(theta, need) gives (ll, grad, hess)
/// the model without random effects under the FixPat constraints (ties, values fixed at their
/// starting values), as SuperMix fits it: (theta, lnL, covariance matrix over theta, iterations)
fn newton_fixpat(f: &dyn Fn(&[f64], u8) -> Option<(f64, Vec<f64>, Vec<f64>)>, theta0: &[f64], codes: &[i64], conv: f64, maxit: usize) -> Result<(Vec<f64>, f64, Mat, usize), String> {
    if codes.iter().enumerate().all(|(k, c)| *c == k as i64 + 1) {
        let (t, ll, h, it) = newton(f, theta0, conv, maxit)?;
        return Ok((t, ll, h.scale(-1.0).safe_inv(), it));
    }
    let pm = PMap::new(codes, theta0);
    let g = |fr: &[f64], need: u8| -> Option<(f64, Vec<f64>, Vec<f64>)> {
        let r = f(&pm.theta(fr), need)?;
        let gr = if need >= 1 { pm.grad(&r.1) } else { vec![] };
        let he = if need >= 2 { pm.hess(&r.2).d } else { vec![] };
        Some((r.0, gr, he))
    };
    let fr0: Vec<f64> = pm.free_index.iter().map(|i| theta0[*i]).collect();
    let (fr, ll, h, it) = newton(&g, &fr0, conv, maxit)?;
    Ok((pm.theta(&fr), ll, pm.expand(&h.scale(-1.0).safe_inv()), it))
}

fn newton(f: &dyn Fn(&[f64], u8) -> Option<(f64, Vec<f64>, Vec<f64>)>, theta0: &[f64], conv: f64, maxit: usize) -> Result<(Vec<f64>, f64, Mat, usize), String> {
    let n = theta0.len();
    let mut theta = theta0.to_vec();
    let mut cur = f(&theta, 2).ok_or("the likelihood can't be computed at the starting values")?;
    let mut iter = 0;
    loop {
        iter += 1;
        let h = Mat::from_vec(n, n, cur.2.iter().map(|x| -x).collect());
        let step = match h.solve(&cur.1) {
            Some(s) if s.iter().all(|x| x.is_finite()) => s,
            _ => cur.1.iter().map(|g| g * 1e-3).collect(),
        };
        let mut t = 1.0;
        let mut new = None;
        for _ in 0..=30 {
            let cand: Vec<f64> = theta.iter().zip(&step).map(|(a, s)| a + t * s).collect();
            let r = f(&cand, 2);
            let ok = r.as_ref().map(|r| r.0.is_finite() && r.0 >= cur.0 - 1e-10).unwrap_or(false);
            new = r;
            if ok {
                break;
            }
            t /= 2.0;
        }
        let new = match new {
            Some(r) if r.0.is_finite() => r,
            _ => break,
        };
        let d = step.iter().map(|s| (t * s).abs()).fold(0.0, f64::max);
        for (a, s) in theta.iter_mut().zip(&step) {
            *a += t * s;
        }
        cur = new;
        if d < conv * 1e-2 || iter >= maxit {
            break;
        }
    }
    let h = Mat::from_vec(n, n, cur.2.clone());
    Ok((theta, cur.0, h, iter))
}

/// starting values for the model without random effects (R's .start_fixed)
fn start_fixed(fam: Fam, link: i32, ch: &Channels, ds: &Design) -> Vec<f64> {
    if fam == Fam::Ordinal {
        let c = ch.cats.len();
        let n = ch.y.len() as f64;
        let mut cnt = vec![0.0; c];
        for y in &ch.y {
            cnt[*y as usize - 1] += 1.0;
        }
        let mut th = vec![0.0; ch.nf];
        let mut cum = 0.0;
        for k in 0..ch.nthr {
            cum += cnt.get(k).copied().unwrap_or(0.0);
            th[k] = link_inv(link, (cum / n).clamp(1e-4, 1.0 - 1e-4));
        }
        return th;
    }
    let mut th = vec![0.0; ch.nf];
    if matches!(fam, Fam::Poisson | Fam::NegBin) {
        if let Some(i) = ds.x.iter().position(|c| c.iter().all(|v| *v == 1.0)) {
            let my = ds.y.iter().sum::<f64>() / ds.n() as f64;
            let mo = ds.off.iter().sum::<f64>() / ds.n() as f64;
            th[i] = my.max(1e-3).ln() - mo;
        }
    }
    th
}

fn unit_weights(w: &Option<Vec<f64>>, ends: &[usize]) -> Vec<f64> {
    let j = ends.len();
    match w {
        Some(w) => {
            let v: Vec<f64> = ends.iter().map(|e| w[*e]).collect();
            let s: f64 = v.iter().sum();
            v.iter().map(|x| x * j as f64 / s).collect()
        }
        None => vec![1.0; j],
    }
}

fn rand_names(fam: Fam, ch: &Channels, names: &[String]) -> Vec<String> {
    if fam == Fam::Nominal {
        let mut o = Vec::new();
        for oc in &ch.others {
            for n in names {
                o.push(format!("{n}_{}", crate::data::fmtnum(ch.cats[oc - 1])));
            }
        }
        o
    } else {
        names.to_vec()
    }
}

// ------------------------------------------------------------------------------------------
// two-level categorical models

pub fn fit2(spec: &Spec, data: &Dataset, threads: usize) -> Result<Fit, String> {
    let famc = Fam::of(spec)?;
    let ds = design(spec, data)?;
    let link = link_code(spec);
    let alpha = spec.dispersion.unwrap_or(1.0);
    let ch = channels(famc, &ds, &ds.z2, spec)?;
    let run = runs(&ds.id2);
    let ptr = run_ptr(&run);
    let jn = ptr.len() - 1;
    let ends: Vec<usize> = (0..jn).map(|j| ptr[j + 1] as usize - 1).collect();
    let qq = ch.q;
    let rnames = rand_names(famc, &ch, &ds.z2names);
    let np = qq * (qq + 1) / 2;
    let nf = ch.nf;
    let w2 = unit_weights(&ds.w2v, &ends);
    let (conv, maxit, nq, method) = opt_conv(spec);
    let (gx, gw) = gauss_hermite(nq);
    let family = famc.family(link, alpha);
    // 1. the model without random effects
    let th0 = start_fixed(famc, link, &ch, &ds);
    let empty: Vec<f64> = Vec::new();
    let f0 = |t: &[f64], need: u8| -> Option<(f64, Vec<f64>, Vec<f64>)> {
        let d = data2(&family, &ch, &ds, &ptr, &w2, 0, &ch.c0, &empty);
        glmm::total(&d, t, &gx, &gw, &empty, &empty, need, threads).ok().map(|r| (r.ll, r.grad, r.hess))
    };
    let (t0, ll0, v0, it0) = newton_fixpat(&f0, &th0, &fix_codes(spec, nf)?, conv, maxit)?;
    let mut pearson = pearson_chi(famc, link, alpha, &ch, &ds, &t0, spec.compat);
    let (mut lr, ll_print) = count_gof(famc, link, alpha, &ch, &ds, &t0).map(|(d, l)| (d, l.unwrap_or(ll0))).unwrap_or((-2.0 * ll0, ll0));
    if let Some((l, p)) = sm_censored_gof(famc, link, &ch, &ds, &t0, spec.compat) {
        (lr, pearson) = (l, p);
    }
    let fixed0 = Fixed0 { se: v0.diag_vec().iter().map(|x| x.max(0.0).sqrt()).collect(), theta: t0.clone(), ll: ll0, iter: it0, pearson, lr, ll_print };
    // 2. starting values for the variance components
    let mut start = t0.clone();
    start.extend(vech(&Mat::diag(&vec![0.1; qq])));
    if !spec.fixstart.is_empty() && spec.fixstart.len() <= nf {
        let o = nf - spec.fixstart.len();
        start[o..nf].copy_from_slice(&spec.fixstart);
    }
    if !spec.thresholdstart.is_empty() && ch.nthr > 0 {
        for (k, v) in spec.thresholdstart.iter().enumerate().take(nf) {
            start[k] = *v;
        }
    }
    for (k, v) in spec.cov2start.iter().enumerate().take(np) {
        start[nf + k] = *v;
    }
    let mut codes = fix_codes(spec, nf)?;
    let ctype = spec.cov2pattype.clone().unwrap_or_else(|| "correlated".into());
    codes.extend(cov_codes(qq, &ctype, &spec.cov2pat, nf));
    let pm = PMap::new(&codes, &start);
    let fixedrow = pm.rows_fixed();
    let mut th = start.clone();
    let mut mu = vec![0.0; jn * qq];
    let mut cv: Vec<f64> = (0..jn).flat_map(|_| Mat::diag(&vec![0.1; qq]).d).collect();
    let n = ch.y.len();
    let nch = ch.nch;
    // MAP (Manual 10.4): posterior modes given (beta, Phi); beta given the modes; Phi from the modes
    if qq > 0 {
        for _it in 0..30 {
            let d = data2(&family, &ch, &ds, &ptr, &w2, qq, &ch.c0, &ch.jv);
            let (m, c, _) = match glmm::modes(&d, &th, &mu, threads) {
                Ok(r) => r,
                Err(_) => break,
            };
            mu = m;
            cv = c;
            let mut c0s = ch.c0.clone();
            for i in 0..n {
                let j = run[i];
                for k in 0..nch {
                    let row = i * nch + k;
                    let mut s = 0.0;
                    for r in 0..qq {
                        s += ch.jv[row * qq + r] * mu[j * qq + r];
                    }
                    c0s[row] += s;
                }
            }
            let fx_f = |t: &[f64], need: u8| -> Option<(f64, Vec<f64>, Vec<f64>)> {
                let d = data2(&family, &ch, &ds, &ptr, &w2, 0, &c0s, &empty);
                glmm::total(&d, t, &gx, &gw, &empty, &empty, need, threads).ok().map(|r| (r.ll, r.grad, r.hess))
            };
            let fx = match newton(&fx_f, &th[..nf], conv, 10) {
                Ok(r) => r.0,
                Err(_) => th[..nf].to_vec(),
            };
            let mut s = Mat::zeros(qq, qq);
            for j in 0..jn {
                for a in 0..qq {
                    for b in 0..qq {
                        s[(a, b)] += mu[j * qq + a] * mu[j * qq + b] + cv[j * qq * qq + a + b * qq];
                    }
                }
            }
            let s = s.scale(1.0 / jn as f64);
            let mut newp = vech(&s);
            for k in 0..np {
                if fixedrow[nf + k] {
                    newp[k] = th[nf + k];
                    if ctype == "independent" {
                        newp[k] = 0.0;
                    }
                }
            }
            let mut newf = fx;
            for k in 0..nf {
                if fixedrow[k] {
                    newf[k] = th[k];
                }
            }
            let mut dlt: f64 = 0.0;
            for k in 0..np {
                dlt = dlt.max((newp[k] - th[nf + k]).abs());
            }
            for k in 0..nf {
                dlt = dlt.max((newf[k] - th[k]).abs());
            }
            th[nf..].copy_from_slice(&newp);
            th[..nf].copy_from_slice(&newf);
            if dlt < conv.max(1e-3) {
                break;
            }
        }
    }
    let adaptive = method != "NADAP";
    // SuperMix 2.1's non-adaptive rule for count models takes the Gauss-Hermite nodes x_i as points of
    // the standard normal (without the factor sqrt(2)) and weights w_i exp(x_i^2) phi(x_i): the adaptive
    // formula with centre 0 and scale 1/sqrt(2). Its weights don't sum to 1 (1/sqrt(2) with one point),
    // so it is kept for `compat` only; binary, ordinal and nominal models use the usual rule in SuperMix too.
    let na_scale = if !adaptive && spec.compat && spec.model.eq_ignore_ascii_case("count") { std::f64::consts::FRAC_1_SQRT_2 } else { 1.0 };
    // Non-adaptive nodes sit at chol(Phi) of the current estimates and, like the adaptive centres, are
    // held fixed within a Newton step and moved after it (SuperMix's estimates are where the score with
    // the nodes held is zero; moving them inside the line search stopped short with few points).
    let na_cent = |theta: &[f64]| -> Option<(Vec<f64>, Vec<f64>)> {
        let cl = rep_chol(&unvech(&theta[nf..], qq), jn)?.into_iter().map(|v| v * na_scale).collect::<Vec<f64>>();
        Some((vec![0.0; jn * qq], cl))
    };
    let mut cent = if adaptive { (mu.clone(), cholv(&cv, jn, qq)) } else { na_cent(&th).ok_or("the starting variances aren't positive definite")? };
    let f = |free: &[f64], need: u8, cent: &(Vec<f64>, Vec<f64>)| -> Option<(Ev, Vec<f64>, Vec<f64>)> {
        let theta = pm.theta(free);
        let d = data2(&family, &ch, &ds, &ptr, &w2, qq, &ch.c0, &ch.jv);
        let r = glmm::total(&d, &theta, &gx, &gw, &cent.0, &cent.1, need, threads).ok()?;
        let g = if need >= 1 { pm.grad(&r.grad) } else { vec![] };
        let h = if need >= 2 { pm.hess(&r.hess) } else { Mat::zeros(0, 0) };
        Some((Ev { ll: r.ll, ll_units: r.ll_units, grad: g, hess: h }, r.mu, r.cov))
    };
    let mut free: Vec<f64> = pm.free_index.iter().map(|i| th[*i]).collect();
    let mut cur = f(&free, 2, &cent).ok_or("the starting values give a likelihood that can't be computed")?;
    if adaptive {
        cent = (cur.1.clone(), cholv(&cur.2, jn, qq));
        cur = f(&free, 2, &cent).ok_or("the likelihood can't be computed")?;
    }
    let mut hist = Vec::new();
    let mut iter = 0;
    loop {
        iter += 1;
        let h = cur.0.hess.scale(-1.0);
        let step = match h.solve(&cur.0.grad) {
            Some(s) if s.iter().all(|x| x.is_finite()) => s,
            _ => cur.0.grad.iter().map(|g| g * 1e-3).collect(),
        };
        let mut t = 1.0;
        let mut halves = 0;
        let mut cand;
        let mut new;
        loop {
            cand = free.iter().zip(&step).map(|(a, s)| a + t * s).collect::<Vec<_>>();
            new = f(&cand, 2, &cent);
            let ok = new.as_ref().map(|r| r.0.ll.is_finite() && r.0.ll >= cur.0.ll - 1e-8 * cur.0.ll.abs()).unwrap_or(false);
            if ok {
                break;
            }
            t /= 2.0;
            halves += 1;
            if halves > 20 {
                break;
            }
        }
        let gn = cur.0.grad.iter().map(|g| g * g).sum::<f64>().sqrt();
        let new = match new {
            Some(r) => r,
            None => {
                hist.push([-cur.0.ll, f64::NAN, gn, iter as f64, halves as f64]);
                break;
            }
        };
        hist.push([-cur.0.ll, -new.0.ll, gn, iter as f64, halves as f64]);
        let dmax = cand.iter().zip(&free).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        free = cand;
        cur = new;
        let nc = if adaptive { Some((cur.1.clone(), cholv(&cur.2, jn, qq))) } else { na_cent(&pm.theta(&free)) };
        if let Some(c) = nc {
            if let Some(r) = f(&free, 2, &c) {
                cent = c;
                cur = r;
            }
        }
        if dmax < conv || iter >= maxit {
            break;
        }
    }
    let theta = pm.theta(&free);
    let vf = cur.0.hess.scale(-1.0).safe_inv();
    let v = pm.expand(&vf);
    let se = v.diag_vec().iter().map(|x| x.max(0.0).sqrt()).collect();
    let mut fit = Fit {
        spec: spec.clone(),
        kind: "categorical".into(),
        fam: Some(famc),
        link,
        levels: 2,
        theta,
        se,
        vcov: v,
        vcov_free: vf,
        ll: cur.0.ll,
        ll_units: cur.0.ll_units.clone(),
        nfree: pm.nfree,
        iter,
        history: hist,
        fnames: ch.fnames.clone(),
        vnames: vech_names(&rnames),
        rnames,
        nf,
        q: qq,
        j: jn,
        fixed0: Some(fixed0),
        eb_mean: cur.1.clone(),
        eb_cov: cur.2.clone(),
        unit_ids: ends.iter().map(|e| ds.id2[*e]).collect(),
        n_per2: (0..jn).map(|j| (ptr[j + 1] - ptr[j]) as usize).collect(),
        nq,
        method,
        alpha,
        ..Default::default()
    };
    fit.design = ds;
    fit.channels = Some(ch);
    fit.pa = pop_ave(&fit);
    Ok(fit)
}

fn data2<'a>(family: &crate::fam::Family, ch: &'a Channels, ds: &'a Design, ptr: &'a [i32], w2: &'a [f64], q: usize, c0: &'a [f64], jv: &'a [f64]) -> Data<'a> {
    Data { fam: family.clone(), nch: ch.nch, nf: ch.nf, q, y: &ch.y, nt: &ds.nt, kind: &ch.kind, w1: &ds.w1, c0, jf: &ch.jf, jv, ptr, w2 }
}

// ------------------------------------------------------------------------------------------
// three-level categorical models

#[derive(Clone)]
struct Cen {
    mu2: Vec<f64>,
    cl2: Vec<f64>,
    mu3: Vec<f64>,
    cl3: Vec<f64>,
}

struct Ev3 {
    ll: f64,
    ll_units: Vec<f64>,
    grad: Vec<f64>,
    hess: Mat,
    mu2: Vec<f64>,
    cov2: Vec<f64>,
    mu3: Vec<f64>,
    cov3: Vec<f64>,
    cen: Option<Cen>,
}

/// quasi-Newton (BFGS with backtracking), minimizing f; f returns the value and gradient
fn bfgs(f: &mut dyn FnMut(&[f64]) -> (f64, Vec<f64>), x0: &[f64], maxit: usize, maxeval: usize, reltol: f64) -> Vec<f64> {
    let n = x0.len();
    let mut x = x0.to_vec();
    let (mut fx, mut g) = f(&x);
    let mut evals = 1;
    if !fx.is_finite() {
        return x;
    }
    let mut h = Mat::eye(n);
    for it in 0..maxit {
        let mut d: Vec<f64> = h.mulv(&g).iter().map(|v| -v).collect();
        let mut gd: f64 = g.iter().zip(&d).map(|(a, b)| a * b).sum();
        if !(gd < 0.0) {
            h = Mat::eye(n);
            d = g.iter().map(|v| -v).collect();
            gd = -g.iter().map(|v| v * v).sum::<f64>();
        }
        let mut t = if it == 0 { (1.0 / g.iter().map(|v| v * v).sum::<f64>().sqrt()).min(1.0) } else { 1.0 };
        let mut acc = None;
        for _ in 0..40 {
            let xn: Vec<f64> = x.iter().zip(&d).map(|(a, b)| a + t * b).collect();
            let (fnew, gnew) = f(&xn);
            evals += 1;
            if fnew.is_finite() && fnew <= fx + 1e-4 * t * gd {
                acc = Some((xn, fnew, gnew));
                break;
            }
            t *= 0.5;
            if evals >= maxeval {
                break;
            }
        }
        let (xn, fnew, gnew) = match acc {
            Some(a) => a,
            None => break,
        };
        let s: Vec<f64> = xn.iter().zip(&x).map(|(a, b)| a - b).collect();
        let y: Vec<f64> = gnew.iter().zip(&g).map(|(a, b)| a - b).collect();
        let sy: f64 = s.iter().zip(&y).map(|(a, b)| a * b).sum();
        let done = (fx - fnew).abs() <= reltol * (fx.abs() + reltol) || s.iter().all(|v| v.abs() < 1e-10);
        if sy > 1e-12 {
            let rho = 1.0 / sy;
            let hy = h.mulv(&y);
            let yhy: f64 = y.iter().zip(&hy).map(|(a, b)| a * b).sum();
            let mut hn = h.clone();
            for c in 0..n {
                for r in 0..n {
                    hn[(r, c)] += -rho * (s[r] * hy[c] + hy[r] * s[c]) + (rho * rho * yhy + rho) * s[r] * s[c];
                }
            }
            h = hn;
        }
        x = xn;
        fx = fnew;
        g = gnew;
        if done || evals >= maxeval {
            break;
        }
    }
    x
}

pub fn fit3(spec: &Spec, data: &Dataset, threads: usize) -> Result<Fit, String> {
    let famc = Fam::of(spec)?;
    let ds = design(spec, data)?;
    let link = link_code(spec);
    let alpha = spec.dispersion.unwrap_or(1.0);
    let ch2 = channels(famc, &ds, &ds.z2, spec)?;
    let ch3 = channels(famc, &ds, &ds.z3, spec)?;
    let id3 = ds.id3.clone().ok_or("a level-3 id is needed")?;
    let run2 = runs2(&id3, &ds.id2);
    let ptr = run_ptr(&run2);
    let jn = ptr.len() - 1;
    let ends: Vec<usize> = (0..jn).map(|j| ptr[j + 1] as usize - 1).collect();
    let id3u: Vec<f64> = ends.iter().map(|e| id3[*e]).collect();
    let run3 = runs(&id3u);
    let ptr3 = run_ptr(&run3);
    let kn = ptr3.len() - 1;
    let (q2, q3) = (ch2.q, ch3.q);
    let r2 = rand_names(famc, &ch2, &ds.z2names);
    let r3 = rand_names(famc, &ch2, &ds.z3names);
    let nf = ch2.nf;
    let (np2, np3) = (q2 * (q2 + 1) / 2, q3 * (q3 + 1) / 2);
    let nt = nf + np2 + np3;
    let w2 = unit_weights(&ds.w2v, &ends);
    let ends3: Vec<usize> = (0..kn).map(|k| ptr[ptr3[k + 1] as usize] as usize - 1).collect();
    let w3 = unit_weights(&ds.w3v, &ends3);
    let (conv, maxit, nq, method) = opt_conv(spec);
    let (gx, gw) = gauss_hermite(nq);
    let family = famc.family(link, alpha);
    // 1. the two-level model without the level-3 random effects gives the starting values
    let mut sp2 = spec.clone();
    sp2.level3id.clear();
    sp2.l3random.clear();
    sp2.weight3.clear();
    sp2.cov3pattype = None;
    sp2.set_opt("maxiter", "20");
    sp2.set_opt("converge", &format!("{}", conv.max(1e-3)));
    let f2 = fit2(&sp2, data, threads)?;
    let mut p2 = unvech(&f2.theta[nf..nf + np2], q2);
    let mut p3 = Mat::diag(&vec![0.05; q3]);
    let share: Vec<&String> = r2.iter().filter(|n| r3.contains(n)).collect();
    for nm in &share {
        let i = r2.iter().position(|x| x == *nm).unwrap();
        let i3 = r3.iter().position(|x| x == *nm).unwrap();
        p3[(i3, i3)] = (p2[(i, i)] / 2.0).max(0.01);
    }
    if !share.is_empty() {
        p2 = p2.scale(0.5);
    }
    {
        let (ev, v) = crate::la::sym_eigen(&p2.d, q2);
        let mut o = Mat::zeros(q2, q2);
        for k in 0..q2 {
            let e = ev[k].max(0.01);
            for c in 0..q2 {
                for r in 0..q2 {
                    o[(r, c)] += v[r + k * q2] * v[c + k * q2] * e;
                }
            }
        }
        p2 = o;
    }
    let mut th: Vec<f64> = f2.theta[..nf].to_vec();
    th.extend(vech(&p2));
    th.extend(vech(&p3));
    for (k, v) in spec.cov2start.iter().enumerate().take(np2) {
        th[nf + k] = *v;
    }
    for (k, v) in spec.cov3start.iter().enumerate().take(np3) {
        th[nf + np2 + k] = *v;
    }
    let ct2 = spec.cov2pattype.clone().unwrap_or_else(|| "correlated".into());
    let ct3 = spec.cov3pattype.clone().unwrap_or_else(|| "correlated".into());
    let mut codes = fix_codes(spec, nf)?;
    codes.extend(cov_codes(q2, &ct2, &spec.cov2pat, nf));
    codes.extend(cov_codes(q3, &ct3, &spec.cov3pat, nf + np2));
    for k in nf..nt {
        if codes[k] == 0 {
            th[k] = 0.0;
        }
    }
    let pm = PMap::new(&codes, &th);
    let adaptive = method != "NADAP";
    let mk = || Data3 {
        d: Data { fam: family.clone(), nch: ch2.nch, nf, q: q2, y: &ch2.y, nt: &ds.nt, kind: &ch2.kind, w1: &ds.w1, c0: &ch2.c0, jf: &ch2.jf, jv: &ch2.jv, ptr: &ptr, w2: &w2 },
        q3,
        jv3: &ch3.jv,
        ptr3: &ptr3,
        w3: &w3,
    };
    let mut ce = Cen {
        mu2: if f2.eb_mean.len() == jn * q2 { f2.eb_mean.clone() } else { vec![0.0; jn * q2] },
        cl2: if f2.eb_cov.len() == jn * q2 * q2 { cholv(&f2.eb_cov, jn, q2) } else { rep_chol(&p2, jn).unwrap_or_default() },
        mu3: vec![0.0; kn * q3],
        cl3: rep_chol(&p3, kn).unwrap_or_default(),
    };
    let f = |fr: &[f64], need: u8, cen: &Cen| -> Option<Ev3> {
        let theta = pm.theta(fr);
        let nc;
        let c = if adaptive {
            cen
        } else {
            let a = unvech(&theta[nf..nf + np2], q2);
            let b = unvech(&theta[nf + np2..], q3);
            nc = Cen { mu2: vec![0.0; jn * q2], cl2: rep_chol(&a, jn)?, mu3: vec![0.0; kn * q3], cl3: rep_chol(&b, kn)? };
            &nc
        };
        let dd = mk();
        let r = glmm3::total3(&dd, &theta, &gx, &gw, &c.mu2, &c.cl2, &c.mu3, &c.cl3, need, threads).ok()?;
        if !r.ll.is_finite() {
            return None;
        }
        Some(Ev3 {
            ll: r.ll,
            ll_units: r.ll_units,
            grad: if need >= 1 { pm.grad(&r.grad) } else { vec![] },
            hess: if need >= 2 { pm.hess(&r.hess) } else { Mat::zeros(0, 0) },
            mu2: r.mu2,
            cov2: r.cov2,
            mu3: r.mu3,
            cov3: r.cov3,
            cen: None,
        })
    };
    let adapt = |r: &Ev3| Cen { mu2: r.mu2.clone(), cl2: cholv(&r.cov2, jn, q2), mu3: r.mu3.clone(), cl3: cholv(&r.cov3, kn, q3) };
    let fa = |fr: &[f64], need: u8, ce: &Cen| -> Option<Ev3> {
        if !adaptive {
            return f(fr, need, ce);
        }
        let r = f(fr, 0, ce)?;
        let c1 = adapt(&r);
        let r = f(fr, 0, &c1)?;
        let c2 = adapt(&r);
        let mut r = f(fr, need, &c2)?;
        r.cen = Some(c2);
        Some(r)
    };
    let mut fr: Vec<f64> = pm.free_index.iter().map(|i| th[*i]).collect();
    let mut cur = f(&fr, 2, &ce).ok_or("the starting values give a likelihood that can't be computed")?;
    if adaptive {
        cur = fa(&fr, 2, &ce).ok_or("the likelihood can't be computed")?;
        ce = cur.cen.clone().unwrap();
    }
    // Stage 1: quasi-Newton on the fixed effects and the Cholesky factors of Phi2 and Phi3
    let types_ok = ["correlated", "independent"].contains(&ct2.as_str()) && ["correlated", "independent"].contains(&ct3.as_str()) && spec.fixpattype.as_deref() != Some("user-defined");
    if types_ok {
        let ind = [ct2 == "independent", ct3 == "independent"];
        let n2 = if ind[0] { q2 } else { np2 };
        let n3 = if ind[1] { q3 } else { np3 };
        let lpar = |p: &Mat, q: usize, ind: bool| -> Option<Vec<f64>> {
            let l = p.chol()?;
            let mut u = Vec::new();
            if ind {
                return Some((0..q).map(|r| l[(r, r)].ln()).collect());
            }
            for r in 0..q {
                for c in 0..=r {
                    u.push(if r == c { l[(r, r)].ln() } else { l[(r, c)] });
                }
            }
            Some(u)
        };
        let lmat = |u: &[f64], q: usize, ind: bool| -> Mat {
            let mut l = Mat::zeros(q, q);
            if ind {
                for r in 0..q {
                    l[(r, r)] = u[r].exp();
                }
                return l;
            }
            let mut k = 0;
            for r in 0..q {
                for c in 0..=r {
                    l[(r, c)] = if r == c { u[k].exp() } else { u[k] };
                    k += 1;
                }
            }
            l
        };
        let to_theta = |u: &[f64]| -> Vec<f64> {
            let l2 = lmat(&u[nf..nf + n2], q2, ind[0]);
            let l3 = lmat(&u[nf + n2..nf + n2 + n3], q3, ind[1]);
            let mut t = u[..nf].to_vec();
            t.extend(vech(&l2.mul(&l2.t())));
            t.extend(vech(&l3.mul(&l3.t())));
            t
        };
        let jac = |u: &[f64]| -> Mat {
            let mut jm = Mat::zeros(nt, u.len());
            for i in 0..nf {
                jm[(i, i)] = 1.0;
            }
            let mut blk = |uu: &[f64], q: usize, ind: bool, roff: usize, coff: usize| {
                let l = lmat(uu, q, ind);
                let rc = vech_rc(q);
                let mut k = 0;
                for a in 0..q {
                    for bb in 0..=a {
                        if ind && a != bb {
                            continue;
                        }
                        let mut dl = Mat::zeros(q, q);
                        dl[(a, bb)] = if a == bb { l[(a, a)] } else { 1.0 };
                        let dp = dl.mul(&l.t()).add(&l.mul(&dl.t()));
                        for (e, (r, c)) in rc.iter().enumerate() {
                            jm[(roff + e, coff + k)] = dp[(*r, *c)];
                        }
                        k += 1;
                    }
                }
            };
            blk(&u[nf..nf + n2], q2, ind[0], nf, nf);
            blk(&u[nf + n2..nf + n2 + n3], q3, ind[1], nf + np2, nf + n2);
            jm
        };
        let mut p2s = unvech(&th[nf..nf + np2], q2);
        let mut p3s = unvech(&th[nf + np2..], q3);
        if ind[0] {
            p2s = Mat::diag(&p2s.diag_vec());
        }
        if ind[1] {
            p3s = Mat::diag(&p3s.diag_vec());
        }
        if let (Some(a), Some(b)) = (lpar(&p2s, q2, ind[0]), lpar(&p3s, q3, ind[1])) {
            let mut u0 = th[..nf].to_vec();
            u0.extend(a);
            u0.extend(b);
            let mut cen_u = ce.clone();
            let mut obj = |u: &[f64]| -> (f64, Vec<f64>) {
                let th_u = to_theta(u);
                let fr_u: Vec<f64> = pm.free_index.iter().map(|i| th_u[*i]).collect();
                let r = if adaptive {
                    match f(&fr_u, 0, &cen_u) {
                        Some(r0) => {
                            cen_u = adapt(&r0);
                            f(&fr_u, 1, &cen_u)
                        }
                        None => None,
                    }
                } else {
                    f(&fr_u, 1, &cen_u)
                };
                match r {
                    Some(r) => {
                        let gt: Vec<f64> = pm.idx.iter().map(|i| i.map(|k| r.grad[k]).unwrap_or(0.0)).collect();
                        let g = jac(u).tmulv(&gt).iter().map(|v| -v).collect();
                        (-r.ll, g)
                    }
                    None => (f64::INFINITY, vec![0.0; u.len()]),
                }
            };
            let opt = bfgs(&mut obj, &u0, 200, 400, 1e-12);
            // the centres of the last accepted point
            let _ = obj(&opt);
            let th1 = to_theta(&opt);
            let fr1: Vec<f64> = pm.free_index.iter().map(|i| th1[*i]).collect();
            if let Some(r) = fa(&fr1, 2, &cen_u) {
                if r.ll >= cur.ll - 1e-8 * cur.ll.abs() {
                    fr = fr1;
                    cur = r;
                    if adaptive {
                        ce = cur.cen.clone().unwrap();
                    }
                }
            }
        }
    }
    let mut iter = 0;
    let mut hist = Vec::new();
    let mut lam: f64 = 0.0;
    loop {
        iter += 1;
        let h = cur.hess.scale(-1.0);
        let sc = h.diag_vec().iter().map(|x| x.abs()).fold(0.0, f64::max);
        let mut halves = 0;
        let mut new = None;
        let mut nfr = fr.clone();
        for _tries in 0..12 {
            let mut hl = h.clone();
            for i in 0..hl.r {
                hl[(i, i)] += lam * sc;
            }
            let step = match hl.solve(&cur.grad) {
                Some(s) if s.iter().all(|x| x.is_finite()) => s,
                _ => {
                    lam = (lam * 10.0).max(1e-6);
                    continue;
                }
            };
            let mut t = 1.0;
            halves = 0;
            loop {
                nfr = fr.iter().zip(&step).map(|(a, s)| a + t * s).collect();
                new = fa(&nfr, 2, &ce);
                if new.as_ref().map(|r| r.ll >= cur.ll - 1e-10 * cur.ll.abs()).unwrap_or(false) {
                    break;
                }
                t /= 2.0;
                halves += 1;
                if halves > 3 {
                    break;
                }
            }
            if halves <= 3 {
                break;
            }
            lam = (lam * 10.0).max(1e-6);
        }
        if halves == 0 {
            lam /= 10.0;
        }
        let gn = cur.grad.iter().map(|g| g * g).sum::<f64>().sqrt();
        let ok = new.as_ref().map(|r| r.ll >= cur.ll - 1e-10 * cur.ll.abs()).unwrap_or(false);
        hist.push([-cur.ll, new.as_ref().map(|r| -r.ll).unwrap_or(f64::NAN), gn, iter as f64, halves as f64]);
        if !ok {
            break;
        }
        let new = new.unwrap();
        let dmax = nfr.iter().zip(&fr).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        let gain = new.ll - cur.ll;
        fr = nfr;
        cur = new;
        if adaptive {
            ce = cur.cen.clone().unwrap();
        }
        if dmax < conv || gain < 1e-9 * cur.ll.abs() || iter >= maxit {
            break;
        }
    }
    let theta = pm.theta(&fr);
    let vf = cur.hess.scale(-1.0).safe_inv();
    let v = pm.expand(&vf);
    let se = v.diag_vec().iter().map(|x| x.max(0.0).sqrt()).collect();
    let mut vn: Vec<String> = vech_names(&r2).into_iter().map(|s| format!("{s} (2)")).collect();
    vn.extend(vech_names(&r3).into_iter().map(|s| format!("{s} (3)")));
    let mut fit = Fit {
        spec: spec.clone(),
        kind: "categorical".into(),
        fam: Some(famc),
        link,
        levels: 3,
        theta,
        se,
        vcov: v,
        vcov_free: vf,
        ll: cur.ll,
        ll_units: cur.ll_units.clone(),
        nfree: pm.nfree,
        iter,
        history: hist,
        fnames: ch2.fnames.clone(),
        vnames: vn,
        rnames: r2,
        r3names: r3,
        nf,
        q: q2,
        q3,
        j: jn,
        k: kn,
        fixed0: f2.fixed0.clone(),
        eb_mean: cur.mu2.clone(),
        eb_cov: cur.cov2.clone(),
        eb3_mean: cur.mu3.clone(),
        eb3_cov: cur.cov3.clone(),
        unit_ids: ends.iter().map(|e| ds.id2[*e]).collect(),
        unit3_ids: (0..kn).map(|k| id3u[ptr3[k + 1] as usize - 1]).collect(),
        n_per2: (0..jn).map(|j| (ptr[j + 1] - ptr[j]) as usize).collect(),
        n_per3: (0..kn).map(|k| (ptr3[k + 1] - ptr3[k]) as usize).collect(),
        nq,
        method,
        alpha,
        ..Default::default()
    };
    fit.design = ds;
    fit.channels = Some(ch2);
    fit.pa = pop_ave(&fit);
    Ok(fit)
}

// ------------------------------------------------------------------------------------------
// fit statistics for the model without random effects, and population-average estimates

/// linear predictors of every observation without random effects: for ordinal outcomes, one per
/// threshold (cumulative), for nominal outcomes one per non-reference category, otherwise one
fn lin_pred(fam: Fam, ch: &Channels, ds: &Design, th: &[f64]) -> Vec<Vec<f64>> {
    let n = ds.n();
    let p = ds.x.len();
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        match fam {
            Fam::Ordinal => {
                let nthr = ch.nthr;
                let k = (ch.nf - nthr - p) / nthr.saturating_sub(1).max(1);
                let lin: f64 = (0..p).map(|f| ds.x[f][i] * th[nthr + f]).sum();
                let v = (1..=nthr)
                    .map(|c| {
                        let mut inter = 0.0;
                        if k > 0 && c >= 2 {
                            for f in 0..k {
                                inter += ds.x[f][i] * th[nthr + p + (c - 2) * k + f];
                            }
                        }
                        th[c - 1] + ch.sgn * (lin + inter + ds.off[i])
                    })
                    .collect();
                out.push(v);
            }
            Fam::Nominal => {
                let nch = ch.nch;
                out.push((0..nch).map(|c| (0..p).map(|f| ds.x[f][i] * th[c * p + f]).sum()).collect());
            }
            _ => out.push(vec![ds.off[i] + (0..p).map(|f| ds.x[f][i] * th[f]).sum::<f64>()]),
        }
    }
    out
}

/// SuperMix 2.1's fit statistics for ordinal models with a censor variable (found Dec 2, 2026, and
/// reproduced exactly on suspend1 and on constructed data). They are computed as for an uncensored
/// model: C categories and C - 1 thresholds, a censored record counted in its category, and
///   likelihood-ratio chi-square = -2 sum w ln q_y,  Pearson = sum w sum_{k<C} (I_k - q_k)^2 / (q_k (1 - q_k)),
/// where q_k = F(g_k + eta) - F(g_{k-1} + eta) and q_C = 1 - F(g_{C-1} + eta). But the model has C
/// thresholds, and the parameters are read with C - 1: the first coefficient is taken from the last
/// threshold, each later coefficient from the one before it, and the last coefficient is unused;
/// threshold interactions are left out (smkccd1). Only under compatibility; otherwise None.
fn sm_censored_gof(fam: Fam, link: i32, ch: &Channels, ds: &Design, th: &[f64], compat: bool) -> Option<(f64, f64)> {
    if !compat || fam != Fam::Ordinal || ds.cens.is_none() || ch.nthr < 2 {
        return None;
    }
    let (nthr, p) = (ch.nthr, ds.x.len());
    let t = nthr - 1; // the thresholds SuperMix's code expects
    let c = ch.cats.len();
    let (mut lr, mut pe) = (0.0, 0.0);
    for i in 0..ds.n() {
        let w = ds.w1[i];
        let lin: f64 = (0..p).map(|f| ds.x[f][i] * th[t + f]).sum();
        let cum: Vec<f64> = (1..=t).map(|cc| link_cdf(link, th[cc - 1] + ch.sgn * (lin + ds.off[i]))).collect();
        let q = |kk: usize| -> f64 {
            let hi = if kk <= t { cum[kk - 1] } else { 1.0 };
            let lo = if kk >= 2 { cum[kk - 2] } else { 0.0 };
            (hi - lo).clamp(1e-300, 1.0)
        };
        let yc = ch.y[i] as usize;
        lr += -2.0 * w * q(yc).ln();
        for kk in 1..c {
            let pk = q(kk).min(1.0 - 1e-16);
            let ind = if kk == yc { 1.0 } else { 0.0 };
            pe += w * (ind - pk).powi(2) / (pk * (1.0 - pk));
        }
    }
    Some((lr, pe))
}

/// count and binomial models without random effects: SuperMix's likelihood-ratio chi-square (the deviance,
/// 2 sum w [y ln(y/mu) - (y - mu)] for Poisson outcomes, 2 sum w [y ln(y/mu) - (y + 1/a) ln((1 + a y)/(1 + a mu))]
/// for the negative binomial) and, for Poisson outcomes, its log-likelihood sum w (y ln mu - mu),
/// without the ln y! terms (for the negative binomial SuperMix prints the full log-likelihood)
fn count_gof(fam: Fam, link: i32, alpha: f64, ch: &Channels, ds: &Design, th: &[f64]) -> Option<(f64, Option<f64>)> {
    if fam == Fam::Binary && ds.nt.iter().any(|n| *n > 1.0) {
        // binomial outcomes: the deviance 2 sum w [y ln(y / (n p)) + (n - y) ln((n - y) / (n (1 - p)))]
        let eta = lin_pred(fam, ch, ds, th);
        let mut dev = 0.0;
        for (i, e) in eta.iter().enumerate() {
            let p = link_cdf(link, e[0]).clamp(1e-300, 1.0 - 1e-16);
            let (y, n) = (ch.y[i], ds.nt[i]);
            let t = |a: f64, b: f64| if a > 0.0 { a * (a / b).ln() } else { 0.0 };
            dev += ds.w1[i] * 2.0 * (t(y, n * p) + t(n - y, n * (1.0 - p)));
        }
        return Some((dev, None));
    }
    if !matches!(fam, Fam::Poisson | Fam::NegBin) {
        return None;
    }
    let eta = lin_pred(fam, ch, ds, th);
    let (mut dev, mut ll) = (0.0, 0.0);
    for (i, e) in eta.iter().enumerate() {
        let w = ds.w1[i];
        let y = ds.y[i];
        let mu = e[0].exp();
        let ylog = |a: f64| if y > 0.0 { y * (y / a).ln() } else { 0.0 };
        if fam == Fam::Poisson {
            dev += w * 2.0 * (ylog(mu) - (y - mu));
            ll += w * (y * e[0] - mu);
        } else {
            let a = alpha;
            dev += w * 2.0 * (ylog(mu) - (y + 1.0 / a) * ((1.0 + a * y) / (1.0 + a * mu)).ln());
        }
    }
    Some((dev, (fam == Fam::Poisson).then_some(ll)))
}

fn pearson_chi(fam: Fam, link: i32, alpha: f64, ch: &Channels, ds: &Design, th: &[f64], compat: bool) -> f64 {
    let eta = lin_pred(fam, ch, ds, th);
    let mut s = 0.0;
    for (i, e) in eta.iter().enumerate() {
        let w = ds.w1[i];
        s += w * match fam {
            Fam::Binary => {
                let p = link_cdf(link, e[0]).clamp(1e-12, 1.0 - 1e-12);
                let nt = ds.nt[i];
                let y = ch.y[i];
                if compat {
                    // SuperMix 2.1 for binomial outcomes: n (y - p)^2 / (p (1 - p)), the count y compared
                    // with the probability (the usual form for Bernoulli outcomes)
                    nt * (y - p).powi(2) / (p * (1.0 - p))
                } else {
                    (y - nt * p).powi(2) / (nt * p * (1.0 - p))
                }
            }
            Fam::Poisson => {
                let mu = e[0].exp();
                (ds.y[i] - mu).powi(2) / mu
            }
            Fam::NegBin => {
                let mu = e[0].exp();
                (ds.y[i] - mu).powi(2) / (mu + alpha * mu * mu)
            }
            Fam::Ordinal => {
                let c = ch.cats.len();
                let yc = ch.y[i] as usize;
                // SuperMix: a binary Pearson term (I_k - p_k)^2 / (p_k (1 - p_k)) for each category but
                // the last. With a censor variable a censored record counts as an event in its category,
                // with the probabilities from all the thresholds (SuperMix's own reading, which also
                // shifts the coefficients, is sm_censored_gof, under compatibility).
                let mut prev = 0.0;
                let mut t = 0.0;
                for k in 1..c {
                    let cum = link_cdf(link, e[k - 1]);
                    let pk = (cum - prev).clamp(1e-12, 1.0 - 1e-12);
                    prev = cum;
                    let ind = if k == yc { 1.0 } else { 0.0 };
                    t += (ind - pk).powi(2) / (pk * (1.0 - pk));
                }
                t
            }
            Fam::Nominal => {
                let mx = e.iter().cloned().fold(0.0, f64::max);
                let den: f64 = (-mx).exp() + e.iter().map(|v| (v - mx).exp()).sum::<f64>();
                let yc = ch.y[i] as usize;
                // SuperMix: a binary Pearson term (I_c - p_c)^2 / (p_c (1 - p_c)) for each category
                // but the reference
                let mut t = 0.0;
                for k in 1..=e.len() {
                    let pk = (e[k - 1] - mx).exp() / den;
                    let ind = if k == yc { 1.0 } else { 0.0 };
                    t += (ind - pk).powi(2) / (pk * (1.0 - pk)).max(1e-12);
                }
                t
            }
        };
    }
    s
}

fn ols(rows: &[Vec<f64>], y: &[f64]) -> Option<Vec<f64>> {
    let p = rows.first()?.len();
    let mut a = Mat::zeros(p, p);
    let mut b = vec![0.0; p];
    for (r, yi) in rows.iter().zip(y) {
        for c in 0..p {
            b[c] += r[c] * yi;
            for d in 0..p {
                a[(d, c)] += r[d] * r[c];
            }
        }
    }
    a.solve(&b)
}

/// variance of the random part of every observation's linear predictor (per channel pair for
/// nominal outcomes: nch x nch, column-major)
fn rand_var(fit: &Fit, theta: &[f64], i: usize) -> Vec<f64> {
    let ds = &fit.design;
    let ch = fit.channels.as_ref().unwrap();
    let nf = fit.nf;
    let nch = if fit.fam == Some(Fam::Nominal) { ch.nch } else { 1 };
    let mut s = vec![0.0; nch * nch];
    if let Some((sg2, sg3)) = &fit.shared_signs {
        // one effect per term, shared by the categories: Cov(c, c') = sum_r z_r^2 t_rc t_rc'
        let mut add = |z: &[Vec<f64>], signs: &[f64], off: usize, qq: usize| {
            let qz = z.len();
            let t: Vec<f64> = (0..qq).map(|k| signs[k] * theta[off + k * (k + 1) / 2 + k].max(0.0).sqrt()).collect();
            for c in 0..nch {
                for c2 in 0..nch {
                    for r in 0..qz {
                        s[c + c2 * nch] += z[r][i] * z[r][i] * t[c * qz + r] * t[c2 * qz + r];
                    }
                }
            }
        };
        add(&ds.z2, sg2, nf, fit.q);
        if fit.levels == 3 {
            add(&ds.z3, sg3, nf + fit.q * (fit.q + 1) / 2, fit.q3);
        }
        return s;
    }
    let mut add = |z: &[Vec<f64>], q: usize, off: usize| {
        let qz = z.len();
        if q == 0 {
            return;
        }
        let phi = unvech(&theta[off..off + q * (q + 1) / 2], q);
        for c in 0..nch {
            for c2 in 0..nch {
                let mut v = 0.0;
                for r in 0..qz {
                    for t in 0..qz {
                        v += z[r][i] * z[t][i] * phi[(c * qz + r, c2 * qz + t)];
                    }
                }
                s[c + c2 * nch] += v;
            }
        }
    };
    add(&ds.z2, fit.q, nf);
    if fit.levels == 3 {
        add(&ds.z3, fit.q3, nf + fit.q * (fit.q + 1) / 2);
    }
    s
}

/// Nominal models, SuperMix's population-average rule: for record i, one direction per random
/// term (level 2, then level 3), category c's loading z_r * sqrt(Phi[(c, r), (c, r)]). Returns the
/// nch x nd loadings (column k for direction k) and nd.
fn shared_dirs(fit: &Fit, theta: &[f64], i: usize, nch: usize) -> (Vec<f64>, usize) {
    let ds = &fit.design;
    let nf = fit.channels.as_ref().map(|c| c.nf).unwrap_or(fit.nf);
    let mut out = vec![0.0; nch * nch];
    let mut k = 0;
    let none = vec![];
    let (sg2, sg3) = fit.shared_signs.as_ref().map(|(a, b)| (a, b)).unwrap_or((&none, &none));
    let mut add = |z: &[Vec<f64>], q: usize, off: usize, sg: &[f64]| {
        if q == 0 {
            return;
        }
        let qz = z.len();
        let phi = unvech(&theta[off..off + q * (q + 1) / 2], q);
        for r in 0..qz {
            if k >= nch {
                break;
            }
            for c in 0..nch {
                let sign = sg.get(c * qz + r).copied().unwrap_or(1.0);
                out[c + k * nch] = z[r][i] * sign * phi[(c * qz + r, c * qz + r)].max(0.0).sqrt();
            }
            k += 1;
        }
    };
    add(&ds.z2, fit.q, nf, sg2);
    if fit.levels == 3 {
        add(&ds.z3, fit.q3, nf + fit.q * (fit.q + 1) / 2, sg3);
    }
    (out, k)
}

/// Nominal models: the free parameters in the order of SuperMix's covariance matrix, as
/// positions in theta. The independent pattern's shared-effect model: category by category (its
/// fixed effects, its level-2 variances, its level-3 variances). Otherwise: the distinct FixPat
/// codes, then the level-3 and level-2 variance terms (as in the .est file).
fn sm_free(fit: &Fit) -> Option<Vec<usize>> {
    let nf = fit.nf;
    let nch = fit.channels.as_ref()?.nch;
    let codes = fix_codes(&fit.spec, nf).ok()?;
    let off3 = nf + fit.q * (fit.q + 1) / 2;
    let mut free: Vec<usize> = Vec::new();
    if fit.shared_signs.is_some() {
        if nf % nch != 0 {
            return None;
        }
        let p = nf / nch;
        let (qz2, qz3) = (fit.design.z2.len(), if fit.levels == 3 { fit.design.z3.len() } else { 0 });
        for c in 0..nch {
            for k in c * p..(c + 1) * p {
                if codes[k] != 0 && !codes[..k].contains(&codes[k]) {
                    free.push(k);
                }
            }
            for r in 0..qz2 {
                let d = c * qz2 + r;
                free.push(nf + d * (d + 1) / 2 + d);
            }
            for r in 0..qz3 {
                let d = c * qz3 + r;
                free.push(off3 + d * (d + 1) / 2 + d);
            }
        }
        return Some(free);
    }
    let mut first: Vec<(i64, usize)> = Vec::new();
    for (k, c) in codes.iter().enumerate() {
        if *c != 0 && !codes[..k].contains(c) {
            first.push((*c, k));
        }
    }
    first.sort();
    free.extend(first.iter().map(|x| x.1));
    let block = |q: usize, off: usize, ind: bool, free: &mut Vec<usize>| {
        for r in 0..q {
            for c in 0..=r {
                if !ind || r == c {
                    free.push(off + r * (r + 1) / 2 + c);
                }
            }
        }
    };
    if fit.levels == 3 {
        block(fit.q3, off3, fit.spec.cov3pattype.as_deref() == Some("independent"), &mut free);
    }
    block(fit.q, nf, fit.spec.cov2pattype.as_deref() == Some("independent"), &mut free);
    Some(free)
}

/// SuperMix 2.1's nominal population-average SEs: its covariance matrix of the free parameters
/// (sm_free) read with the shared-effect model's layout (category c: its p fixed effects, its
/// level-2 variances, its level-3 variances) whatever the model, expanded to theta; covariance
/// terms get nothing. Right for the independent pattern, misread for any other layout.
fn sm_nominal_vcov(fit: &Fit) -> Option<Mat> {
    let nch = fit.channels.as_ref()?.nch;
    let free = sm_free(fit)?;
    let na = free.len();
    let nt = fit.theta.len();
    let nf = fit.nf;
    if nf % nch != 0 {
        return None;
    }
    let p = nf / nch;
    let (qz2, qz3) = (fit.design.z2.len(), if fit.levels == 3 { fit.design.z3.len() } else { 0 });
    let bl = p + qz2 + qz3;
    let mut m: Vec<Option<usize>> = vec![None; nt];
    for k in 0..nf {
        m[k] = Some((k / p) * bl + k % p);
    }
    let diag = |q: usize, off: usize, qz: usize, first: usize, m: &mut Vec<Option<usize>>| {
        for c in 0..nch {
            for r in 0..qz {
                let d = c * qz + r;
                if d < q {
                    m[off + d * (d + 1) / 2 + d] = Some(c * bl + p + first + r);
                }
            }
        }
    };
    diag(fit.q, nf, qz2, 0, &mut m);
    if fit.levels == 3 {
        diag(fit.q3, nf + fit.q * (fit.q + 1) / 2, qz3, qz2, &mut m);
    }
    let mut v = Mat::zeros(nt, nt);
    for i in 0..nt {
        for j in 0..nt {
            if let (Some(a), Some(b)) = (m[i], m[j]) {
                if a < na && b < na {
                    v[(i, j)] = fit.vcov[(free[a], free[b])];
                }
            }
        }
    }
    Some(v)
}

fn pa_beta(fit: &Fit, theta: &[f64], gh: &(Vec<f64>, Vec<f64>)) -> Option<Vec<f64>> {
    let fam = fit.fam?;
    let ch = fit.channels.as_ref()?;
    let ds = &fit.design;
    let link = fit.link;
    let eta = lin_pred(fam, ch, ds, theta);
    let n = ds.n();
    let p = ds.x.len();
    let sp = std::f64::consts::PI.sqrt();
    let s2 = std::f64::consts::SQRT_2;
    let marg1 = |e: f64, v: f64| -> f64 {
        let sd = (2.0 * v.max(0.0)).sqrt();
        gh.0.iter().zip(&gh.1).map(|(x, w)| w * link_cdf(link, e + sd * x)).sum::<f64>() / sp
    };
    // With several level-2 random effects SuperMix integrates over all of them, a product of the
    // Gauss-Hermite rule in each dimension at Phi's Cholesky factor, not over the single direction
    // z'v (the two agree exactly, but not with 6 points)
    let q = fit.q;
    let prod: Option<(Mat, Vec<f64>, Vec<f64>)> = if q >= 2 && fit.levels == 2 && matches!(fam, Fam::Binary | Fam::Ordinal) {
        let l = unvech(&theta[ch.nf..ch.nf + q * (q + 1) / 2], q).chol()?;
        let (z, lw) = glmm::grid(&gh.0, &gh.1, q);
        let tot: f64 = lw.iter().map(|x| x.exp()).sum();
        Some((l, z, lw.iter().map(|x| x.exp() / tot).collect()))
    } else {
        None
    };
    let marg = |i: usize, e: f64, v: f64| -> f64 {
        match &prod {
            None => marg1(e, v),
            Some((l, z, w)) => {
                let zi: Vec<f64> = (0..q).map(|r| ds.z2[r][i]).collect();
                // z_i' L: the loading of each standardized dimension
                let a: Vec<f64> = (0..q).map(|c| (c..q).map(|r| zi[r] * l[(r, c)]).sum::<f64>()).collect();
                w.iter().enumerate().map(|(k, wk)| wk * link_cdf(link, e + s2 * (0..q).map(|d| a[d] * z[k * q + d]).sum::<f64>())).sum()
            }
        }
    };
    let xrow = |i: usize| -> Vec<f64> { (0..p).map(|f| ds.x[f][i]).collect() };
    match fam {
        Fam::Binary | Fam::Poisson | Fam::NegBin => {
            let mut rows = Vec::with_capacity(n);
            let mut y = Vec::with_capacity(n);
            for i in 0..n {
                let v = rand_var(fit, theta, i)[0];
                let e = eta[i][0];
                let t = if fam == Fam::Binary { link_inv(link, marg(i, e, v)) } else { e + 0.5 * v };
                y.push(t - ds.off[i]);
                rows.push(xrow(i));
            }
            ols(&rows, &y)
        }
        Fam::Ordinal => {
            let nthr = ch.nthr;
            let k = (ch.nf - nthr - p) / nthr.saturating_sub(1).max(1);
            // marginal cumulative logits at every threshold
            let mut lc: Vec<Vec<f64>> = vec![Vec::with_capacity(n); nthr];
            for i in 0..n {
                let v = rand_var(fit, theta, i)[0];
                for c in 1..=nthr {
                    lc[c - 1].push(link_inv(link, marg(i, eta[i][c - 1], v)) - ch.sgn * ds.off[i]);
                }
            }
            if k == 0 {
                // the slopes and the first threshold from the first cut point (a binary model),
                // the other thresholds with the slopes held there (as SuperMix's output suggests)
                let rows: Vec<Vec<f64>> = (0..n).map(|i| std::iter::once(1.0).chain((0..p).map(|f| ch.sgn * ds.x[f][i])).collect()).collect();
                let b = ols(&rows, &lc[0])?;
                let mut out = vec![0.0; ch.nf];
                out[0] = b[0];
                out[nthr..nthr + p].copy_from_slice(&b[1..]);
                for c in 2..=nthr {
                    let m: f64 = (0..n).map(|i| lc[c - 1][i] - (0..p).map(|f| ch.sgn * ds.x[f][i] * b[1 + f]).sum::<f64>()).sum::<f64>() / n as f64;
                    out[c - 1] = m;
                }
                return Some(out);
            }
            // with threshold interactions too: the slopes and the first threshold from the first
            // cut point, then at each later cut point its threshold and its interaction terms with
            // the slopes held there
            let rows: Vec<Vec<f64>> = (0..n).map(|i| std::iter::once(1.0).chain((0..p).map(|f| ch.sgn * ds.x[f][i])).collect()).collect();
            let b = ols(&rows, &lc[0])?;
            let mut out = vec![0.0; ch.nf];
            out[0] = b[0];
            out[nthr..nthr + p].copy_from_slice(&b[1..]);
            for c in 2..=nthr {
                let rc: Vec<Vec<f64>> = (0..n).map(|i| std::iter::once(1.0).chain((0..k).map(|f| ch.sgn * ds.x[f][i])).collect()).collect();
                let yc: Vec<f64> = (0..n).map(|i| lc[c - 1][i] - (0..p).map(|f| ch.sgn * ds.x[f][i] * b[1 + f]).sum::<f64>()).collect();
                let bc = ols(&rc, &yc)?;
                out[c - 1] = bc[0];
                for f in 0..k {
                    out[nthr + p + (c - 2) * k + f] = bc[1 + f];
                }
            }
            Some(out)
        }
        Fam::Nominal => {
            let nch = ch.nch;
            let mut grids: Vec<Option<(Vec<f64>, Vec<f64>)>> = vec![None; nch + 1];
            let mut ys: Vec<Vec<f64>> = vec![Vec::with_capacity(n); nch];
            let mut rows = Vec::with_capacity(n);
            for i in 0..n {
                // integrate over the directions the random part actually varies in (its rank)
                let sv = rand_var(fit, theta, i);
                let (mut ev, mut vecs) = crate::la::sym_eigen(&sv, nch);
                if fit.spec.compat {
                    // SuperMix 2.1: one standard-normal effect per random term, shared by the categories
                    // and scaled by each category's own SD, i.e. the categories' effects taken as
                    // perfectly correlated whatever Phi's correlations (the independent pattern's
                    // shared-effect form, applied to every pattern)
                    let (dirs, nd) = shared_dirs(fit, theta, i, nch);
                    for k in 0..nch {
                        ev[k] = if k < nd { 1.0 } else { 0.0 };
                        for c in 0..nch {
                            vecs[c + k * nch] = if k < nd { dirs[c + k * nch] } else { 0.0 };
                        }
                    }
                }
                let emax = ev.iter().cloned().fold(0.0, f64::max);
                let keep: Vec<usize> = (0..nch).filter(|k| ev[*k] > 1e-10 * emax.max(1e-300) && ev[*k] > 0.0).collect();
                let r = keep.len();
                if grids[r].is_none() {
                    let npt = if r == 0 { 1 } else { gh.0.len() };
                    let (gx, gw) = gauss_hermite(npt);
                    grids[r] = Some(glmm::grid(&gx, &gw, r));
                }
                let (z, lw) = grids[r].as_ref().unwrap();
                let nn = lw.len();
                let mut pc = vec![0.0; nch + 1];
                let mut tot = 0.0;
                for k in 0..nn {
                    let w = lw[k].exp();
                    tot += w;
                    let zz = &z[k * r..(k + 1) * r];
                    let mut e = eta[i].clone();
                    for c in 0..nch {
                        for (d, kk) in keep.iter().enumerate() {
                            e[c] += s2 * vecs[c + kk * nch] * ev[*kk].sqrt() * zz[d];
                        }
                    }
                    let mx = e.iter().cloned().fold(0.0, f64::max);
                    let den = (-mx).exp() + e.iter().map(|v| (v - mx).exp()).sum::<f64>();
                    pc[0] += w * (-mx).exp() / den;
                    for c in 0..nch {
                        pc[c + 1] += w * (e[c] - mx).exp() / den;
                    }
                }
                for c in 0..nch {
                    ys[c].push((pc[c + 1] / tot).ln() - (pc[0] / tot).ln());
                }
                rows.push(xrow(i));
            }
            let mut out = Vec::new();
            for c in 0..nch {
                out.extend(ols(&rows, &ys[c])?);
            }
            Some(out)
        }
    }
}

/// Population-average (marginal) estimates: every observation's marginal probability (or mean)
/// is computed by integrating over the random effects at the estimates, transformed back by the
/// link, and regressed on the fixed-effect design by least squares (Hedeker et al., 2018);
/// standard errors by the delta method over the fixed effects and the variance terms. This is
/// SuperMix 2.1's procedure (internals doc 4.2): a 6-point Gauss-Hermite rule whatever NQuadPTS,
/// a product rule over Phi's Cholesky directions with several random effects, unweighted least
/// squares over all records, and for ordinal outcomes the slopes and first threshold from the
/// first cut point with the later thresholds (and threshold interactions) fitted with the slopes
/// held. Nominal outcomes integrate over the full covariance matrix of the categories' effects.
/// With `spec.compat`, SuperMix's own mistakes are reproduced: the Poisson SE, the negative
/// binomial's unit-specific values, and for nominal outcomes its shared-effect rule (categories'
/// effects perfectly correlated) and its reading of the covariance matrix (sm_nominal_vcov).
pub fn pop_ave(fit: &Fit) -> Option<PopAve> {
    if fit.q == 0 && fit.q3 == 0 {
        return None;
    }
    // SuperMix integrates with 6 Gauss-Hermite points whatever the model's own number (internals doc 4.2)
    let gh = gauss_hermite(6);
    let b0 = pa_beta(fit, &fit.theta, &gh)?;
    let nt = fit.theta.len();
    let m = b0.len();
    let mut jac = Mat::zeros(m, nt);
    for j in 0..nt {
        if fit.vcov[(j, j)] <= 0.0 {
            continue;
        }
        let h = 1e-5 * fit.theta[j].abs().max(1.0);
        let mut tp = fit.theta.clone();
        let mut tm = fit.theta.clone();
        tp[j] += h;
        tm[j] -= h;
        let (bp, bm) = (pa_beta(fit, &tp, &gh), pa_beta(fit, &tm, &gh));
        if let (Some(bp), Some(bm)) = (bp, bm) {
            for r in 0..m {
                jac[(r, j)] = (bp[r] - bm[r]) / (2.0 * h);
            }
        }
    }
    if fit.spec.compat && fit.fam == Some(Fam::Poisson) {
        // SuperMix 2.1's SE for the Poisson intercept takes the derivative of beta0 + sigma^2/2 with
        // respect to sigma^2 as 1, not 1/2 (the SE of beta0 + sigma^2; the estimate itself is right)
        for j in fit.nf..nt {
            for r in 0..m {
                jac[(r, j)] *= 2.0;
            }
        }
    }
    if fit.spec.compat && fit.fam == Some(Fam::NegBin) {
        // SuperMix 2.1 prints the unit-specific estimates and SEs unchanged as the negative
        // binomial model's population-average ones (the log link's sigma^2/2 left out)
        let mut v = Mat::zeros(m, m);
        for a in 0..m {
            for b in 0..m {
                v[(a, b)] = fit.vcov[(a, b)];
            }
        }
        return Some(PopAve { theta: fit.theta[..m].to_vec(), se: fit.se[..m].to_vec(), vcov: v });
    }
    if fit.spec.compat && fit.fam == Some(Fam::Nominal) {
        // SuperMix 2.1 reads its covariance matrix of the free parameters as if it were laid out
        // category by category (the category's fixed effects, then its own variances), the layout
        // of the independent pattern's shared-effect model, whatever the model's own layout
        if let Some(v) = sm_nominal_vcov(fit) {
            let v = jac.mul(&v).mul(&jac.t());
            return Some(PopAve { theta: b0, se: v.diag_vec().iter().map(|x| x.max(0.0).sqrt()).collect(), vcov: v });
        }
    }
    let v = jac.mul(&fit.vcov).mul(&jac.t());
    Some(PopAve { theta: b0, se: v.diag_vec().iter().map(|x| x.max(0.0).sqrt()).collect(), vcov: v })
}

// ------------------------------------------------------------------------------------------
// nominal models with the independent pattern: SuperMix's shared-effect model (port of
// nominal_shared.R). Each random term has one effect per unit, theta ~ N(0, 1), shared by the
// categories and scaled by a coefficient t_rc per category (Hedeker's MIXNO formulation):
//   eta_ijc = x_ij' beta_c + sum_r z_ijr t_rc theta_jr   (and t3_rc theta3_kr at level 3).
// SuperMix prints t_rc^2 as the "variance" of term r in category c, with zero covariances, and its
// deviance is the non-adaptive Gauss-Hermite value with NQuadPTS points even with Method=ADAP, so
// that is what is computed here.

pub fn fit_nominal_shared(spec: &Spec, data: &Dataset, threads: usize) -> Result<Fit, String> {
    let famc = Fam::Nominal;
    let ds = design(spec, data)?;
    let link = link_code(spec);
    let three = !spec.level3id.is_empty() && !spec.l3random.is_empty();
    let ind2 = spec.cov2pattype.as_deref() == Some("independent");
    let ind3 = three && spec.cov3pattype.as_deref() == Some("independent");
    if three && ind2 != ind3 {
        return Err("a nominal model with the independent pattern at one level only isn't supported yet".into());
    }
    // channels without random effects; the random part is built from the scales below
    let ch = channels(famc, &ds, &[], spec)?;
    let c1 = ch.nch;
    let nf = ch.nf;
    let n = ch.y.len();
    let (z2, z3) = (&ds.z2, &ds.z3);
    let q2 = z2.len();
    let q3 = if three { z3.len() } else { 0 };
    let run2 = if three { runs2(ds.id3.as_ref().unwrap(), &ds.id2) } else { runs(&ds.id2) };
    let ptr = run_ptr(&run2);
    let jn = ptr.len() - 1;
    let ends: Vec<usize> = (0..jn).map(|j| ptr[j + 1] as usize - 1).collect();
    let (ptr3, kn, id3u) = if three {
        let id3u: Vec<f64> = ends.iter().map(|e| ds.id3.as_ref().unwrap()[*e]).collect();
        let p3 = run_ptr(&runs(&id3u));
        let k = p3.len() - 1;
        (p3, k, id3u)
    } else {
        (vec![0, 0], 0, vec![])
    };
    let w2 = unit_weights(&ds.w2v, &ends);
    let w3 = vec![1.0; kn];
    let (conv, maxit, nq, _method) = opt_conv(spec);
    let (gx, gw) = gauss_hermite(nq);
    let family = famc.family(link, 1.0);
    let (np2, np3) = (q2 * c1, q3 * c1);
    let ntot = nf + np2 + np3;
    let jvof = |z: &[Vec<f64>], t: &[f64]| -> Vec<f64> {
        let q = z.len();
        let mut a = vec![0.0; n * c1 * q];
        for i in 0..n {
            for cc in 0..c1 {
                for r in 0..q {
                    a[(i * c1 + cc) * q + r] = z[r][i] * t[cc * q + r];
                }
            }
        }
        a
    };
    let eye = |q: usize| Mat::eye(q);
    let rep_eye = |q: usize, m: usize| -> Vec<f64> { (0..m).flat_map(|_| eye(q).d).collect() };
    let cl2 = rep_eye(q2, jn);
    let cl3 = rep_eye(q3, kn);
    let mu2 = vec![0.0; jn * q2];
    let mu3 = vec![0.0; kn * q3];
    let eval1 = |u: &[f64], need: u8| -> Option<(f64, Vec<f64>)> {
        let jv2 = jvof(z2, &u[nf..nf + np2]);
        let d = Data { fam: family.clone(), nch: c1, nf, q: q2, y: &ch.y, nt: &ds.nt, kind: &ch.kind, w1: &ds.w1, c0: &ch.c0, jf: &ch.jf, jv: &jv2, ptr: &ptr, w2: &w2 };
        let mut th = u[..nf].to_vec();
        th.extend(vech(&eye(q2)));
        if !three {
            let r = glmm::total(&d, &th, &gx, &gw, &mu2, &cl2, need, threads).ok()?;
            return r.ll.is_finite().then_some((r.ll, r.grad));
        }
        let jv3 = jvof(z3, &u[nf + np2..]);
        th.extend(vech(&eye(q3)));
        let dd = Data3 { d, q3, jv3: &jv3, ptr3: &ptr3, w3: &w3 };
        let r = glmm3::total3(&dd, &th, &gx, &gw, &mu2, &cl2, &mu3, &cl3, need, threads).ok()?;
        r.ll.is_finite().then_some((r.ll, r.grad))
    };
    let ll_of = |u: &[f64]| eval1(u, 0).map(|r| r.0).unwrap_or(f64::NEG_INFINITY);
    // analytic gradient for the fixed part, central differences for the scales
    let grad = |u: &[f64]| -> Option<Vec<f64>> {
        let (_, g) = eval1(u, 1)?;
        let mut gr = vec![0.0; ntot];
        gr[..nf].copy_from_slice(&g[..nf]);
        for k in nf..ntot {
            let h = 1e-5 * u[k].abs().max(1.0);
            let mut up = u.to_vec();
            let mut um = u.to_vec();
            up[k] += h;
            um[k] -= h;
            gr[k] = (ll_of(&up) - ll_of(&um)) / (2.0 * h);
        }
        Some(gr)
    };
    // starting values: the model without random effects, then scales of 0.5
    let empty: Vec<f64> = Vec::new();
    let th0 = start_fixed(famc, link, &ch, &ds);
    let f0 = |t: &[f64], need: u8| -> Option<(f64, Vec<f64>, Vec<f64>)> {
        let d = data2(&family, &ch, &ds, &ptr, &w2, 0, &ch.c0, &empty);
        glmm::total(&d, t, &gx, &gw, &empty, &empty, need, threads).ok().map(|r| (r.ll, r.grad, r.hess))
    };
    let (t0, ll0, v0, it0) = newton_fixpat(&f0, &th0, &fix_codes(spec, nf)?, conv, maxit)?;
    let mut pearson = pearson_chi(famc, link, 1.0, &ch, &ds, &t0, spec.compat);
    let mut lr = -2.0 * ll0;
    if let Some((l, p)) = sm_censored_gof(famc, link, &ch, &ds, &t0, spec.compat) {
        (lr, pearson) = (l, p);
    }
    let fixed0 = Fixed0 { se: v0.diag_vec().iter().map(|x| x.max(0.0).sqrt()).collect(), theta: t0.clone(), ll: ll0, iter: it0, pearson, lr, ll_print: ll0 };
    let mut u = t0.clone();
    u.extend(vec![0.5; np2 + np3]);
    let mut iters = 0usize;
    {
        let mut obj = |x: &[f64]| -> (f64, Vec<f64>) {
            iters += 1;
            match grad(x) {
                Some(g) => (-ll_of(x), g.iter().map(|v| -v).collect()),
                None => (f64::INFINITY, vec![0.0; x.len()]),
            }
        };
        u = bfgs(&mut obj, &u, 500, 1000, 1e-12);
    }
    // SuperMix reports t > 0: flip a term's scales when its first category's is negative
    for (off, q) in [(nf, q2), (nf + np2, q3)] {
        for r in 0..q {
            if u[off + r] < 0.0 {
                for cc in 0..c1 {
                    u[off + cc * q + r] = -u[off + cc * q + r];
                }
            }
        }
    }
    // Hessian by central differences of the gradient
    let g0 = grad(&u).ok_or("the likelihood can't be computed at the estimates")?;
    let mut h = Mat::zeros(ntot, ntot);
    for k in 0..ntot {
        let e = 1e-4 * u[k].abs().max(1.0);
        let mut up = u.clone();
        let mut um = u.clone();
        up[k] += e;
        um[k] -= e;
        let (gp, gm) = (grad(&up).unwrap_or(g0.clone()), grad(&um).unwrap_or(g0.clone()));
        for r in 0..ntot {
            h[(r, k)] = (gp[r] - gm[r]) / (2.0 * e);
        }
    }
    let hs = h.add(&h.t()).scale(0.5);
    let vu = hs.scale(-1.0).safe_inv();
    // the "variances" t^2 with delta-method SEs, laid out as diagonal covariance matrices
    let mut dvec = vec![1.0; ntot];
    for k in nf..ntot {
        dvec[k] = 2.0 * u[k];
    }
    let dm = Mat::diag(&dvec);
    let vt = dm.mul(&vu).mul(&dm);
    let (qq2, qq3) = (np2, np3);
    let (pp2, pp3) = (qq2 * (qq2 + 1) / 2, qq3 * (qq3 + 1) / 2);
    let mut map: Vec<usize> = (0..nf).collect(); // position in theta of every u
    for k in 0..qq2 {
        map.push(nf + k * (k + 1) / 2 + k);
    }
    for k in 0..qq3 {
        map.push(nf + pp2 + k * (k + 1) / 2 + k);
    }
    let nt = nf + pp2 + pp3;
    let mut theta = vec![0.0; nt];
    let mut v = Mat::zeros(nt, nt);
    for a in 0..ntot {
        theta[map[a]] = if a < nf { u[a] } else { u[a] * u[a] };
        for b in 0..ntot {
            v[(map[a], map[b])] = vt[(a, b)];
        }
    }
    let se = v.diag_vec().iter().map(|x| x.max(0.0).sqrt()).collect();
    let sign = |a: &[f64]| a.iter().map(|x| if *x < 0.0 { -1.0 } else { 1.0 }).collect::<Vec<f64>>();
    let names = |z: &[String]| -> Vec<String> {
        let mut o = Vec::new();
        for cc in 1..=c1 {
            for r in z {
                o.push(format!("{r}{cc}"));
            }
        }
        o
    };
    let r2 = names(&ds.z2names);
    let r3 = if three { names(&ds.z3names) } else { vec![] };
    let mut vn: Vec<String> = Vec::new();
    for (k, (r, c)) in vech_rc(qq2).into_iter().enumerate() {
        let _ = k;
        vn.push(format!("{}/{}{}", r2[r], r2[c], if three { " (2)" } else { "" }));
    }
    for (r, c) in vech_rc(qq3) {
        vn.push(format!("{}/{} (3)", r3[r], r3[c]));
    }
    let ll = ll_of(&u);
    let mut fit = Fit {
        spec: spec.clone(),
        kind: "categorical".into(),
        fam: Some(famc),
        link,
        levels: if three { 3 } else { 2 },
        theta,
        se,
        vcov: v,
        vcov_free: vt,
        ll,
        nfree: ntot,
        iter: iters,
        fnames: ch.fnames.clone(),
        vnames: vn,
        rnames: r2,
        r3names: r3,
        nf,
        q: qq2,
        q3: qq3,
        j: jn,
        k: kn,
        fixed0: Some(fixed0),
        unit_ids: ends.iter().map(|e| ds.id2[*e]).collect(),
        unit3_ids: if three { (0..kn).map(|k| id3u[ptr3[k + 1] as usize - 1]).collect() } else { vec![] },
        n_per2: (0..jn).map(|j| (ptr[j + 1] - ptr[j]) as usize).collect(),
        n_per3: (0..kn).map(|k| (ptr3[k + 1] - ptr3[k]) as usize).collect(),
        nq,
        method: "NADAP".into(),
        alpha: 1.0,
        shared_signs: Some((sign(&u[nf..nf + np2]), sign(&u[nf + np2..]))),
        warnings: vec!["Nominal model with the independent pattern: SuperMix's shared-effect model (one effect per term, scaled per category); the variances shown are the squared scales, evaluated by non-adaptive quadrature as SuperMix does.".into()],
        ..Default::default()
    };
    fit.design = ds;
    fit.channels = Some(ch);
    fit.pa = pop_ave(&fit);
    Ok(fit)
}

/// (validation) sm_free for the pa_check example
pub fn sm_free_pub(fit: &Fit) -> Option<Vec<usize>> {
    if fit.fam == Some(Fam::Nominal) { sm_free(fit) } else { None }
}

// ------------------------------------------------------------------------------------------
// linear transforms (Transf_Start ... Transf_End; SuperMix's "TESTING OF TRANSFORMS")

/// positions in theta of the threshold, regression, threshold-interaction and level-1/2/3
/// (co)variance parameters
fn transform_slots(fit: &Fit) -> [Vec<usize>; 6] {
    let nthr = fit.channels.as_ref().map(|c| c.nthr).unwrap_or(0);
    let p = fit.design.x.len();
    let nf = fit.nf;
    let th: Vec<usize> = (0..nthr).collect();
    let (fx, fbt): (Vec<usize>, Vec<usize>) = if nthr > 0 { ((nthr..(nthr + p).min(nf)).collect(), ((nthr + p).min(nf)..nf).collect()) } else { ((0..nf).collect(), vec![]) };
    let (mut c1, mut c2, mut c3) = (vec![], vec![], vec![]);
    if fit.kind.starts_with("linear") {
        for (k, n) in fit.vnames.iter().enumerate() {
            let pos = nf + k;
            if n.ends_with("(3)") {
                c3.push(pos)
            } else if n.ends_with("(2)") {
                c2.push(pos)
            } else if n.ends_with("(1)") {
                c1.push(pos)
            }
        }
    } else {
        let n2 = fit.q * (fit.q + 1) / 2;
        c2 = (nf..nf + n2).collect();
        c3 = (nf + n2..nf + n2 + fit.q3 * (fit.q3 + 1) / 2).collect();
    }
    [th, fx, fbt, c1, c2, c3]
}

/// the transforms of the model's estimates, and of the population-average estimates (fixed part
/// only), with notes on coefficient lists that don't fit
pub fn transforms(fit: &Fit) -> (Vec<TransformResult>, Vec<TransformResult>, Vec<String>) {
    let mut notes = Vec::new();
    let (mut out, mut pa) = (Vec::new(), Vec::new());
    if fit.spec.transforms.is_empty() {
        return (out, pa, notes);
    }
    let slots = transform_slots(fit);
    let labels = ["threshold", "fixed-effect", "threshold-interaction", "level-1 (co)variance", "level-2 (co)variance", "level-3 (co)variance"];
    let nt = fit.theta.len();
    for t in &fit.spec.transforms {
        let lists = [&t.thresh, &t.fix, &t.fixbythresh, &t.cov1, &t.cov2, &t.cov3];
        let mut l = vec![0.0; nt];
        for (k, (sl, li)) in slots.iter().zip(lists).enumerate() {
            if !li.is_empty() && li.len() != sl.len() {
                notes.push(format!(
                    "{}: {} {} coefficients for {} {} parameters; {}",
                    t.name,
                    li.len(),
                    labels[k],
                    sl.len(),
                    labels[k],
                    if li.len() < sl.len() { "the rest are taken as 0 (SuperMix 2.1 uses whatever is in memory there)" } else { "the extra ones are ignored" }
                ));
            }
            for (pos, c) in sl.iter().zip(li.iter()) {
                l[*pos] = *c;
            }
        }
        let est: f64 = l.iter().zip(&fit.theta).map(|(a, b)| a * b).sum();
        let mut v = 0.0;
        for a in 0..nt {
            for b in 0..nt {
                v += l[a] * fit.vcov[(a, b)] * l[b];
            }
        }
        if let Some(p) = &fit.pa {
            let m = p.theta.len();
            let lp: Vec<f64> = l[..m].to_vec();
            let e: f64 = lp.iter().zip(&p.theta).map(|(a, b)| a * b).sum();
            let mut vp = 0.0;
            for a in 0..m {
                for b in 0..m {
                    vp += lp[a] * p.vcov[(a, b)] * lp[b];
                }
            }
            pa.push(TransformResult { name: t.name.clone(), coef: lp, est: e, se: vp.max(0.0).sqrt() });
        }
        out.push(TransformResult { name: t.name.clone(), coef: l, est, se: v.max(0.0).sqrt() });
    }
    (out, pa, notes)
}
