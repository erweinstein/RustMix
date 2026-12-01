//! Continuous (normal) outcomes: SuperMix's continuous module (ports of linear.R and autocor.R).
//! Two- and three-level linear mixed models with random effects at levels 1-3, fitted by maximum
//! likelihood with Fisher scoring (Manual 10.1), and two-level models with autocorrelated level-1
//! errors (AR1, NSAR1, MA1, ARMA11, GENERAL; Manual 3.2.6 and 10.6).

use crate::data::Dataset;
use crate::design::{design, runs, Design};
use crate::fit::Fit;
use crate::mat::{unvech, vech, vech_names, vech_rc, Mat};
use crate::spec::Spec;

/// derivative matrices of a q x q symmetric matrix with respect to its vech elements
fn dvech(q: usize) -> Vec<Mat> {
    vech_rc(q)
        .into_iter()
        .map(|(r, s)| {
            let mut m = Mat::zeros(q, q);
            m[(r, s)] = 1.0;
            m[(s, r)] = 1.0;
            m
        })
        .collect()
}

/// Z_ix D Z_ix'
fn zdz(z: &[Vec<f64>], ix: &[usize], d: &Mat) -> Mat {
    let n = ix.len();
    let q = z.len();
    let mut o = Mat::zeros(n, n);
    for a in 0..n {
        for b in 0..n {
            let mut s = 0.0;
            for r in 0..q {
                let zr = z[r][ix[a]];
                if zr == 0.0 {
                    continue;
                }
                for t in 0..q {
                    s += zr * d[(r, t)] * z[t][ix[b]];
                }
            }
            o[(a, b)] = s;
        }
    }
    o
}

struct Gls {
    beta: Vec<f64>,
    ll: f64,
    score: Vec<f64>,
    info: Mat,
    xvx: Mat,
}

/// GLS for the fixed effects given V, the log-likelihood, and the score and expected information
/// of the variance parameters (one entry of dv per parameter)
fn gls(units: &[Vec<usize>], x: &[Vec<f64>], y: &[f64], vparts: &dyn Fn(usize) -> (Mat, Vec<Mat>)) -> Option<Gls> {
    let p = x.len();
    let mut a = Mat::zeros(p, p);
    let mut b = vec![0.0; p];
    let mut vis = Vec::with_capacity(units.len());
    let mut lds = Vec::with_capacity(units.len());
    let mut dvs = Vec::with_capacity(units.len());
    for (i, ix) in units.iter().enumerate() {
        let (v, dv) = vparts(i);
        let n = ix.len();
        let l = v.chol()?;
        let vinv = Mat::from_vec(n, n, crate::la::chol_inverse(&l.d, n));
        let ld: f64 = 2.0 * (0..n).map(|k| l[(k, k)].ln()).sum::<f64>();
        for c in 0..p {
            let vx: Vec<f64> = (0..n).map(|r| (0..n).map(|s| vinv[(r, s)] * x[c][ix[s]]).sum()).collect();
            for d in 0..p {
                a[(d, c)] += (0..n).map(|r| x[d][ix[r]] * vx[r]).sum::<f64>();
            }
            b[c] += (0..n).map(|r| y[ix[r]] * vx[r]).sum::<f64>();
        }
        vis.push(vinv);
        lds.push(ld);
        dvs.push(dv);
    }
    let beta = a.solve(&b)?;
    let nv = dvs.first().map(|d| d.len()).unwrap_or(0);
    let mut ll = 0.0;
    let mut sc = vec![0.0; nv];
    let mut info = Mat::zeros(nv, nv);
    for (i, ix) in units.iter().enumerate() {
        let n = ix.len();
        let r: Vec<f64> = (0..n).map(|k| y[ix[k]] - (0..p).map(|f| x[f][ix[k]] * beta[f]).sum::<f64>()).collect();
        let vinv = &vis[i];
        let u = vinv.mulv(&r);
        ll -= 0.5 * (n as f64 * (2.0 * std::f64::consts::PI).ln() + lds[i] + r.iter().zip(&u).map(|(a, b)| a * b).sum::<f64>());
        let vd: Vec<Mat> = dvs[i].iter().map(|d| vinv.mul(d)).collect();
        for k in 0..nv {
            let tr: f64 = (0..n).map(|j| vd[k][(j, j)]).sum();
            let du = dvs[i][k].mulv(&u);
            sc[k] += -0.5 * tr + 0.5 * u.iter().zip(&du).map(|(a, b)| a * b).sum::<f64>();
            for l in 0..=k {
                let mut t = 0.0;
                for c in 0..n {
                    for rr in 0..n {
                        t += vd[k][(rr, c)] * vd[l][(c, rr)];
                    }
                }
                let v = 0.5 * t;
                info[(k, l)] += v;
                if l != k {
                    info[(l, k)] += v;
                }
            }
        }
    }
    Some(Gls { beta, ll, score: sc, info, xvx: a })
}

fn split_units(run: &[usize]) -> Vec<Vec<usize>> {
    let k = run.last().map(|x| x + 1).unwrap_or(0);
    let mut u = vec![Vec::new(); k];
    for (i, r) in run.iter().enumerate() {
        u[*r].push(i);
    }
    u
}

fn ols(x: &[Vec<f64>], y: &[f64]) -> (Vec<f64>, f64) {
    let p = x.len();
    let n = y.len();
    let mut a = Mat::zeros(p, p);
    let mut b = vec![0.0; p];
    for c in 0..p {
        for d in 0..p {
            a[(d, c)] = (0..n).map(|i| x[d][i] * x[c][i]).sum();
        }
        b[c] = (0..n).map(|i| x[c][i] * y[i]).sum();
    }
    let beta = a.solve(&b).unwrap_or(vec![0.0; p]);
    let rss: f64 = (0..n).map(|i| (y[i] - (0..p).map(|f| x[f][i] * beta[f]).sum::<f64>()).powi(2)).sum();
    (beta, rss / (n as f64 - p as f64).max(1.0))
}

/// columns that are (numerically) linear combinations of earlier columns (R's qr(tol = 1e-9))
fn aliased_cols(x: &[Vec<f64>]) -> Vec<usize> {
    let mut basis: Vec<Vec<f64>> = Vec::new();
    let mut out = Vec::new();
    for (j, c) in x.iter().enumerate() {
        let nrm = c.iter().map(|v| v * v).sum::<f64>().sqrt();
        let mut r = c.clone();
        for bv in &basis {
            let d: f64 = r.iter().zip(bv).map(|(a, b)| a * b).sum();
            for (ri, bi) in r.iter_mut().zip(bv) {
                *ri -= d * bi;
            }
        }
        let rn = r.iter().map(|v| v * v).sum::<f64>().sqrt();
        if nrm == 0.0 || rn <= 1e-9 * nrm {
            out.push(j);
        } else {
            basis.push(r.iter().map(|v| v / rn).collect());
        }
    }
    out
}

fn pat(ty: Option<&str>, pv: &[f64], off: usize, q: usize) -> Vec<i64> {
    let np = q * (q + 1) / 2;
    let mut cc: Vec<i64> = (0..np).map(|k| (off + k + 1) as i64).collect();
    if np == 0 {
        return cc;
    }
    if ty == Some("independent") {
        for (k, (r, c)) in vech_rc(q).into_iter().enumerate() {
            if r != c {
                cc[k] = 0;
            }
        }
    }
    if ty == Some("user-defined") && !pv.is_empty() {
        cc = (0..np).map(|k| pv.get(k).copied().unwrap_or(0.0)).map(|v| if v == 0.0 { 0 } else { off as i64 + v as i64 }).collect();
    }
    cc
}

pub fn fit_linear(spec: &Spec, data: &Dataset) -> Result<Fit, String> {
    let ds = design(spec, data)?;
    let x0 = &ds.x;
    let y = &ds.y;
    let n = y.len();
    let aliased_x = aliased_cols(x0);
    let keepx: Vec<usize> = (0..x0.len()).filter(|j| !aliased_x.contains(j)).collect();
    let x: Vec<Vec<f64>> = keepx.iter().map(|j| x0[*j].clone()).collect();
    let p = x.len();
    let (z1, z1names) = if ds.z1.is_empty() { (vec![vec![1.0; n]], vec!["intercept".to_string()]) } else { (ds.z1.clone(), ds.z1names.clone()) };
    let z2 = &ds.z2;
    let z3 = &ds.z3;
    let three = ds.id3.is_some() && !z3.is_empty();
    let top = if three { runs(ds.id3.as_ref().unwrap()) } else { runs(&ds.id2) };
    let lev2 = runs(&ds.id2);
    let (q1, q2, q3) = (z1.len(), z2.len(), if three { z3.len() } else { 0 });
    let (np1, np2, np3) = (q1 * (q1 + 1) / 2, q2 * (q2 + 1) / 2, q3 * (q3 + 1) / 2);
    let w1 = &ds.w1;
    let units = split_units(&top);
    let (d3, d2, d1) = (dvech(q3), dvech(q2), dvech(q1));
    let nv = np3 + np2 + np1;
    // derivative of V_i with respect to every variance parameter, per unit
    let dv: Vec<Vec<Mat>> = units
        .iter()
        .map(|ix| {
            let ni = ix.len();
            let mut l = Vec::with_capacity(nv);
            for m in &d3 {
                l.push(zdz(z3, ix, m));
            }
            for m in &d2 {
                let mut a = Mat::zeros(ni, ni);
                let mut groups: Vec<usize> = ix.iter().map(|i| lev2[*i]).collect();
                groups.dedup();
                for g in groups {
                    let k: Vec<usize> = (0..ni).filter(|t| lev2[ix[*t]] == g).collect();
                    let sub: Vec<usize> = k.iter().map(|t| ix[*t]).collect();
                    let b = zdz(z2, &sub, m);
                    for (aa, ka) in k.iter().enumerate() {
                        for (bb, kb) in k.iter().enumerate() {
                            a[(*ka, *kb)] = b[(aa, bb)];
                        }
                    }
                }
                l.push(a);
            }
            for m in &d1 {
                let mut a = Mat::zeros(ni, ni);
                for (t, i) in ix.iter().enumerate() {
                    let mut s = 0.0;
                    for r in 0..q1 {
                        for u in 0..q1 {
                            s += z1[r][*i] * m[(r, u)] * z1[u][*i];
                        }
                    }
                    a[(t, t)] = s / w1[*i];
                }
                l.push(a);
            }
            l
        })
        .collect();
    let gls_at = |tv: &[f64]| -> Option<Gls> {
        let vp = |i: usize| -> (Mat, Vec<Mat>) {
            let ni = units[i].len();
            let mut v = Mat::zeros(ni, ni);
            for k in 0..nv {
                if tv[k] != 0.0 {
                    for (a, b) in v.d.iter_mut().zip(&dv[i][k].d) {
                        *a += tv[k] * b;
                    }
                }
            }
            (v, dv[i].clone())
        };
        gls(&units, &x, y, &vp)
    };
    // starting values: OLS for the fixed part; variances split from the OLS residual variance
    let (_, s2) = ols(&x, y);
    let mut tv: Vec<f64> = Vec::new();
    tv.extend(vech(&Mat::diag(&vec![s2 / 4.0; q3])));
    tv.extend(vech(&Mat::diag(&vec![if three { s2 / 4.0 } else { s2 / 2.0 }; q2])));
    tv.extend(vech(&Mat::diag(&vec![s2 / 2.0; q1])));
    for (k, v) in spec.errstart.iter().enumerate().take(np1) {
        tv[np3 + np2 + k] = *v;
    }
    for (k, v) in spec.cov2start.iter().enumerate().take(np2) {
        tv[np3 + k] = *v;
    }
    for (k, v) in spec.cov3start.iter().enumerate().take(np3) {
        tv[k] = *v;
    }
    let mut codes = pat(spec.cov3pattype.as_deref(), &spec.cov3pat, 0, q3);
    codes.extend(pat(spec.cov2pattype.as_deref(), &spec.cov2pat, np3, q2));
    codes.extend(pat(spec.cov1pattype.as_deref(), &spec.cov1pat, np3 + np2, q1));
    for k in 0..nv {
        let given = (k >= np3 && k < np3 + spec.cov2start.len()) || k < spec.cov3start.len();
        if codes[k] == 0 && !given {
            tv[k] = 0.0;
        }
    }
    let mut free: Vec<i64> = Vec::new();
    for c in &codes {
        if *c > 0 && !free.contains(c) {
            free.push(*c);
        }
    }
    // A as column lists of the parameters each free value sets
    let mut acols: Vec<Vec<usize>> = free.iter().map(|f| (0..nv).filter(|k| codes[*k] == *f).collect()).collect();
    let mut b0: Vec<f64> = (0..nv).map(|k| if codes[k] == 0 { tv[k] } else { 0.0 }).collect();
    let mut fv: Vec<f64> = acols.iter().map(|c| tv[c[0]]).collect();
    let to_tv = |fv: &[f64], acols: &[Vec<usize>], b0: &[f64]| -> Vec<f64> {
        let mut t = b0.to_vec();
        for (k, c) in acols.iter().enumerate() {
            for i in c {
                t[*i] = fv[k];
            }
        }
        t
    };
    let reduce = |acols: &[Vec<usize>], g: &[f64], info: &Mat| -> (Vec<f64>, Mat) {
        let m = acols.len();
        let gg: Vec<f64> = acols.iter().map(|c| c.iter().map(|i| g[*i]).sum()).collect();
        let mut ii = Mat::zeros(m, m);
        for a in 0..m {
            for b in 0..m {
                ii[(a, b)] = acols[a].iter().map(|i| acols[b].iter().map(|j| info[(*i, *j)]).sum::<f64>()).sum();
            }
        }
        (gg, ii)
    };
    let conv = spec.opt_f64("converge", 1e-4);
    // SuperMix's Maxiter counts its EM iterations, which come before the Fisher scoring
    // iterations; 0 EM iterations still means scoring to convergence
    let maxit = match spec.opt_usize("maxiter", 100) {
        0 => 100,
        m => m,
    };
    let mut cur = gls_at(&to_tv(&fv, &acols, &b0)).ok_or("the starting values give a covariance matrix that isn't positive definite")?;
    let start_ll = cur.ll;
    let start_theta: Vec<f64> = cur.beta.clone();
    // variance parameters the data cannot separate are fixed at 0 (stepwise inverse)
    let (_, i0) = reduce(&acols, &cur.score, &cur.info);
    let m0 = acols.len();
    let di: Vec<f64> = (0..m0).map(|k| i0[(k, k)]).collect();
    let mut keepv = vec![true; m0];
    let mut mm = i0.clone();
    for k in 0..m0 {
        if mm[(k, k)] <= 1e-8 * di[k] {
            keepv[k] = false;
            continue;
        }
        let piv = mm[(k, k)];
        let rk: Vec<f64> = (0..m0).map(|c| mm[(k, c)]).collect();
        let ck: Vec<f64> = (0..m0).map(|r| mm[(r, k)]).collect();
        for c in 0..m0 {
            for r in 0..m0 {
                mm[(r, c)] -= ck[r] * rk[c] / piv;
            }
        }
        for t in 0..m0 {
            mm[(k, t)] = 0.0;
            mm[(t, k)] = 0.0;
        }
    }
    let mut aliased_v = Vec::new();
    if keepv.iter().any(|k| !k) {
        for (k, c) in acols.iter().enumerate() {
            if !keepv[k] {
                for i in c {
                    aliased_v.push(*i);
                    b0[*i] = 0.0;
                }
            }
        }
        aliased_v.sort();
        acols = acols.into_iter().zip(&keepv).filter(|(_, k)| **k).map(|(c, _)| c).collect();
        fv = fv.into_iter().zip(&keepv).filter(|(_, k)| **k).map(|(c, _)| c).collect();
        cur = gls_at(&to_tv(&fv, &acols, &b0)).ok_or("the model can't be computed")?;
    }
    let mut iter = 0;
    let mut hist = Vec::new();
    loop {
        iter += 1;
        let (g, ii) = reduce(&acols, &cur.score, &cur.info);
        let step = match ii.solve(&g) {
            Some(s) => s,
            None => break,
        };
        let mut t = 1.0;
        let mut new = None;
        for _ in 0..=30 {
            let cand: Vec<f64> = fv.iter().zip(&step).map(|(a, s)| a + t * s).collect();
            new = gls_at(&to_tv(&cand, &acols, &b0));
            if new.as_ref().map(|r| r.ll >= cur.ll - 1e-10).unwrap_or(false) {
                break;
            }
            t /= 2.0;
        }
        let new = match new {
            Some(r) => r,
            None => break,
        };
        let d = step.iter().map(|s| (t * s).abs()).fold(0.0, f64::max);
        hist.push([-cur.ll, -new.ll, g.iter().map(|v| v * v).sum::<f64>().sqrt(), iter as f64, 0.0]);
        for (a, s) in fv.iter_mut().zip(&step) {
            *a += t * s;
        }
        cur = new;
        if d < conv || iter >= maxit {
            break;
        }
    }
    let tv = to_tv(&fv, &acols, &b0);
    let vb = cur.xvx.safe_inv();
    let (_, ii) = reduce(&acols, &cur.score, &cur.info);
    let iv = ii.safe_inv();
    let mut vv = Mat::zeros(nv, nv);
    for (a, ca) in acols.iter().enumerate() {
        for (b, cb) in acols.iter().enumerate() {
            for i in ca {
                for j in cb {
                    vv[(*i, *j)] = iv[(a, b)];
                }
            }
        }
    }
    let p0 = x0.len();
    let mut beta = vec![0.0; p0];
    let mut seb = vec![0.0; p0];
    for (k, j) in keepx.iter().enumerate() {
        beta[*j] = cur.beta[k];
        seb[*j] = vb[(k, k)].max(0.0).sqrt();
    }
    let mut vn = Vec::new();
    if q3 > 0 {
        vn.extend(vech_names(&ds.z3names).into_iter().map(|s| format!("{s} (3)")));
    }
    if q2 > 0 {
        vn.extend(vech_names(&ds.z2names).into_iter().map(|s| format!("{s} (2)")));
    }
    vn.extend(vech_names(&z1names).into_iter().map(|s| format!("{s} (1)")));
    let mut theta = beta;
    theta.extend(&tv);
    let mut se = seb;
    se.extend(vv.diag_vec().iter().map(|x| x.max(0.0).sqrt()));
    let jn = lev2.last().map(|x| x + 1).unwrap_or(0);
    let kn = if three { units.len() } else { 0 };
    let mut fit = Fit {
        spec: spec.clone(),
        kind: "linear".into(),
        levels: if three { 3 } else { 2 },
        theta,
        se,
        ll: cur.ll,
        nfree: p + acols.len(),
        iter,
        history: hist,
        fnames: ds.xnames.clone(),
        vnames: vn,
        rnames: ds.z2names.clone(),
        r3names: if three { ds.z3names.clone() } else { vec![] },
        nf: p0,
        q: q2,
        q3,
        q1,
        j: jn,
        k: kn,
        aliased_fixed: aliased_x,
        aliased_var: aliased_v,
        vcov_fixed: vb,
        vcov_var: vv,
        start_ll: Some(start_ll),
        start_theta,
        ..Default::default()
    };
    fit.n_per2 = count_runs(&lev2);
    if three {
        let id3 = ds.id3.as_ref().unwrap();
        let mut ends = Vec::new();
        for i in 0..n {
            if i + 1 == n || lev2[i + 1] != lev2[i] {
                ends.push(id3[i]);
            }
        }
        fit.n_per3 = count_runs(&runs(&ends));
        fit.unit3_ids = top_ids(id3, &top);
    }
    fit.unit_ids = top_ids(&ds.id2, &lev2);
    if !three && q2 > 0 {
        let (m, c) = eb_linear(&ds, &z1, &lev2, &fit.theta, p0, q2);
        fit.eb_mean = m;
        fit.eb_cov = c;
    }
    if three && q2 > 0 {
        let (m2, c2, m3, c3) = eb_linear3(&ds, &z1, &lev2, &top, &fit.theta, p0, q2, q3, spec.compat);
        fit.eb_mean = m2;
        fit.eb_cov = c2;
        fit.eb3_mean = m3;
        fit.eb3_cov = c3;
    }
    fit.design = ds;
    Ok(fit)
}

/// two-level models: the level-2 units' empirical Bayes means Phi Z' V^-1 (y - X beta) and
/// posterior covariances Phi - Phi Z' V^-1 Z Phi, V = Z Phi Z' + diag(z1' Phi1 z1)
fn eb_linear(ds: &Design, z1: &[Vec<f64>], lev2: &[usize], theta: &[f64], p0: usize, q2: usize) -> (Vec<f64>, Vec<f64>) {
    let n = ds.y.len();
    let q1 = z1.len();
    let n2 = q2 * (q2 + 1) / 2;
    let phi = unvech(&theta[p0..p0 + n2], q2);
    let phi1 = unvech(&theta[p0 + n2..p0 + n2 + q1 * (q1 + 1) / 2], q1);
    let jn = lev2.last().map(|x| x + 1).unwrap_or(0);
    let (mut mo, mut co) = (vec![0.0; jn * q2], vec![0.0; jn * q2 * q2]);
    let mut i = 0;
    while i < n {
        let j = lev2[i];
        let mut e = i;
        while e < n && lev2[e] == j {
            e += 1;
        }
        let m = e - i;
        // Phi^-1 + Z' R^-1 Z and Z' R^-1 r (the same as the V^-1 forms)
        let mut a = Mat::zeros(q2, q2);
        let mut b = vec![0.0; q2];
        for t in i..e {
            let mut r1 = 0.0;
            for u in 0..q1 {
                for w in 0..q1 {
                    r1 += z1[u][t] * phi1[(u, w)] * z1[w][t];
                }
            }
            let res = ds.y[t] - ds.off[t] - (0..p0).map(|f| ds.x[f][t] * theta[f]).sum::<f64>();
            for r in 0..q2 {
                b[r] += ds.z2[r][t] * res / r1;
                for c in 0..q2 {
                    a[(r, c)] += ds.z2[r][t] * ds.z2[c][t] / r1;
                }
            }
        }
        let _ = m;
        let pinv = phi.safe_inv();
        for r in 0..q2 {
            for c in 0..q2 {
                a[(r, c)] += pinv[(r, c)];
            }
        }
        let cov = a.safe_inv();
        for r in 0..q2 {
            mo[j * q2 + r] = (0..q2).map(|c| cov[(r, c)] * b[c]).sum();
            for c in 0..q2 {
                co[j * q2 * q2 + r + c * q2] = cov[(r, c)];
            }
        }
        i = e;
    }
    (mo, co)
}

/// three-level models: the level-2 and level-3 units' empirical Bayes means and posterior
/// covariances from the joint posterior of (v3, v2_1, ..., v2_J) in each level-3 unit (v2_j's
/// marginalized over v3), by the Schur complement over the level-2 units
#[allow(clippy::too_many_arguments)]
fn eb_linear3(ds: &Design, z1: &[Vec<f64>], lev2: &[usize], top: &[usize], theta: &[f64], p0: usize, q2: usize, q3: usize, compat: bool) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let n = ds.y.len();
    let q1 = z1.len();
    let (n3, n2) = (q3 * (q3 + 1) / 2, q2 * (q2 + 1) / 2);
    let phi3 = unvech(&theta[p0..p0 + n3], q3);
    let phi2 = unvech(&theta[p0 + n3..p0 + n3 + n2], q2);
    let phi1 = unvech(&theta[p0 + n3 + n2..p0 + n3 + n2 + q1 * (q1 + 1) / 2], q1);
    let (p2i, p3i) = (phi2.safe_inv(), phi3.safe_inv());
    let jn = lev2.last().map(|x| x + 1).unwrap_or(0);
    let kn = top.last().map(|x| x + 1).unwrap_or(0);
    let (mut m2, mut c2) = (vec![0.0; jn * q2], vec![0.0; jn * q2 * q2]);
    let (mut m3, mut c3) = (vec![0.0; kn * q3], vec![0.0; kn * q3 * q3]);
    let mut i = 0;
    while i < n {
        let k = top[i];
        let mut e = i;
        while e < n && top[e] == k {
            e += 1;
        }
        // per level-2 unit: A = Phi2^-1 + Z2'R^-1 Z2, B = Z2'R^-1 Z3, a = Z2'R^-1 r; and the Z3 sums
        let mut units: Vec<(usize, Mat, Mat, Vec<f64>)> = Vec::new();
        let mut h3 = p3i.clone();
        let mut g3 = vec![0.0; q3];
        let mut t = i;
        while t < e {
            let j = lev2[t];
            let mut u = t;
            while u < e && lev2[u] == j {
                u += 1;
            }
            let mut a = p2i.clone();
            let mut bm = Mat::zeros(q2, q3);
            let mut av = vec![0.0; q2];
            for s in t..u {
                let mut r1 = 0.0;
                for x in 0..q1 {
                    for w in 0..q1 {
                        r1 += z1[x][s] * phi1[(x, w)] * z1[w][s];
                    }
                }
                let res = ds.y[s] - ds.off[s] - (0..p0).map(|f| ds.x[f][s] * theta[f]).sum::<f64>();
                for r in 0..q2 {
                    av[r] += ds.z2[r][s] * res / r1;
                    for c in 0..q2 {
                        a[(r, c)] += ds.z2[r][s] * ds.z2[c][s] / r1;
                    }
                    for c in 0..q3 {
                        bm[(r, c)] += ds.z2[r][s] * ds.z3[c][s] / r1;
                    }
                }
                for r in 0..q3 {
                    g3[r] += ds.z3[r][s] * res / r1;
                    for c in 0..q3 {
                        h3[(r, c)] += ds.z3[r][s] * ds.z3[c][s] / r1;
                    }
                }
            }
            let ai = a.safe_inv();
            // Schur complement: H3 -= B' A^-1 B, g3 -= B' A^-1 a
            let aib = ai.mul(&bm);
            let btaib = bm.t().mul(&aib);
            let aia: Vec<f64> = (0..q2).map(|r| (0..q2).map(|c| ai[(r, c)] * av[c]).sum()).collect();
            for r in 0..q3 {
                g3[r] -= (0..q2).map(|c| bm[(c, r)] * aia[c]).sum::<f64>();
                for c in 0..q3 {
                    h3[(r, c)] -= btaib[(r, c)];
                }
            }
            units.push((j, ai, aib, aia));
            t = u;
        }
        let v3 = h3.safe_inv();
        let mu3: Vec<f64> = (0..q3).map(|r| (0..q3).map(|c| v3[(r, c)] * g3[c]).sum()).collect();
        for r in 0..q3 {
            m3[k * q3 + r] = mu3[r];
            for c in 0..q3 {
                c3[k * q3 * q3 + r + c * q3] = v3[(r, c)];
            }
        }
        // SuperMix 2.1 subtracts the term for v3's uncertainty (so its variances can be negative)
        let sgn = if compat { -1.0 } else { 1.0 };
        for (j, ai, aib, aia) in units {
            // E[v2] = A^-1 (a - B mu3), Var(v2) = A^-1 + A^-1 B V3 B' A^-1
            let extra = aib.mul(&v3).mul(&aib.t());
            for r in 0..q2 {
                m2[j * q2 + r] = aia[r] - (0..q3).map(|c| aib[(r, c)] * mu3[c]).sum::<f64>();
                for c in 0..q2 {
                    c2[j * q2 * q2 + r + c * q2] = ai[(r, c)] + sgn * extra[(r, c)];
                }
            }
        }
        i = e;
    }
    (m2, c2, m3, c3)
}

fn count_runs(run: &[usize]) -> Vec<usize> {
    let k = run.last().map(|x| x + 1).unwrap_or(0);
    let mut c = vec![0; k];
    for r in run {
        c[*r] += 1;
    }
    c
}

fn top_ids(id: &[f64], run: &[usize]) -> Vec<f64> {
    let mut o = Vec::new();
    for i in 0..id.len() {
        if i + 1 == id.len() || run[i + 1] != run[i] {
            o.push(id[i]);
        }
    }
    o
}

// ------------------------------------------------------------------------------------------
// autocorrelated errors

fn omega(form: &str, a: &[f64], t: &[f64], tmin: f64) -> Mat {
    let n = t.len();
    let mut o = Mat::zeros(n, n);
    let lag = |i: usize, j: usize| (t[i] - t[j]).abs();
    match form {
        "ar1" => {
            for i in 0..n {
                for j in 0..n {
                    o[(i, j)] = a[0].powf(lag(i, j)) / (1.0 - a[0] * a[0]);
                }
            }
        }
        "ma1" => {
            for i in 0..n {
                for j in 0..n {
                    let l = lag(i, j);
                    o[(i, j)] = if l == 0.0 {
                        1.0 + a[0] * a[0]
                    } else if l == 1.0 {
                        -a[0]
                    } else {
                        0.0
                    };
                }
            }
        }
        "arma11" => {
            let (r, th) = (a[0], a[1]);
            let g0 = 1.0 + th * th - 2.0 * r * th;
            let g1 = (1.0 - r * th) * (r - th);
            for i in 0..n {
                for j in 0..n {
                    let l = lag(i, j);
                    let v = if l == 0.0 { g0 } else { g1 * r.powf((l - 1.0).max(0.0)) };
                    o[(i, j)] = v / (1.0 - r * r);
                }
            }
        }
        "nsar1" => {
            // SuperMix's form: an AR(1) process started at the unit's own first occasion, with one
            // disturbance per observed occasion: v = 1 there, then v_j = 1 + rho^(2 gap) v_(j-1)
            let _ = tmin;
            let mut ord: Vec<usize> = (0..n).collect();
            ord.sort_by(|&i, &j| t[i].partial_cmp(&t[j]).unwrap_or(std::cmp::Ordering::Equal));
            let mut v = vec![0.0; n];
            for (k, &i) in ord.iter().enumerate() {
                v[i] = if k == 0 { 1.0 } else { 1.0 + a[0].powf(2.0 * (t[i] - t[ord[k - 1]])) * v[ord[k - 1]] };
            }
            for i in 0..n {
                for j in 0..n {
                    let lo = if t[i] <= t[j] { i } else { j };
                    o[(i, j)] = v[lo] * a[0].powf(lag(i, j));
                }
            }
        }
        _ => {
            // general (Toeplitz)
            for i in 0..n {
                for j in 0..n {
                    let l = lag(i, j) as usize;
                    o[(i, j)] = if l == 0 { 1.0 } else { a.get(l - 1).copied().unwrap_or(0.0) };
                }
            }
        }
    }
    o
}

pub fn fit_linear_ar(spec: &Spec, data: &Dataset) -> Result<Fit, String> {
    let ds: Design = design(spec, data)?;
    if ds.id3.is_some() && !ds.z3.is_empty() {
        return Err("autocorrelated errors are for two-level models (as in SuperMix)".into());
    }
    if spec.l1random.len() > 1 || (spec.l1random.len() == 1 && !spec.l1random[0].eq_ignore_ascii_case("intercept")) {
        return Err("autocorrelated errors need a level-1 random intercept only".into());
    }
    let form = spec.errorform.clone().unwrap_or_else(|| "ar1".into()).replace('_', "").to_lowercase();
    let tt = ds.time.clone().ok_or("TimeVar= is needed for autocorrelated errors")?;
    let tmin = tt.iter().cloned().fold(f64::INFINITY, f64::min);
    // aliased fixed effects are fixed at 0, as in the model without autocorrelation
    let aliased_x = aliased_cols(&ds.x);
    let keepx: Vec<usize> = (0..ds.x.len()).filter(|j| !aliased_x.contains(j)).collect();
    let xk: Vec<Vec<f64>> = keepx.iter().map(|j| ds.x[*j].clone()).collect();
    let x = &xk;
    let y = &ds.y;
    let n = y.len();
    let p = x.len();
    let z2 = &ds.z2;
    let q2 = z2.len();
    let np2 = q2 * (q2 + 1) / 2;
    let lev2 = runs(&ds.id2);
    let units = split_units(&lev2);
    let na = match form.as_str() {
        "arma11" => 2,
        "general" => spec.autostart.len().max(1),
        _ => 1,
    };
    let a0: Vec<f64> = if spec.autostart.is_empty() { vec![0.1; na] } else { (0..na).map(|k| spec.autostart[k % spec.autostart.len()]).collect() };
    let estimate_ac = spec.autocor.as_deref().map(|a| a != "fixed").unwrap_or(true);
    let d2 = dvech(q2);
    let w1 = &ds.w1;
    let (_, s2) = ols(x, y);
    let mut ph = vech(&Mat::diag(&vec![s2 / 2.0; q2]));
    let mut sg = s2 / 2.0;
    for (k, v) in spec.cov2start.iter().enumerate().take(np2) {
        ph[k] = *v;
    }
    if let Some(v) = spec.errstart.first() {
        sg = *v;
    }
    let mut par = ph;
    par.push(sg);
    par.extend(&a0);
    let nv = par.len();
    let iac: Vec<usize> = (np2 + 1..np2 + 1 + na).collect();
    let zz: Vec<Vec<Mat>> = units.iter().map(|ix| d2.iter().map(|m| zdz(z2, ix, m)).collect()).collect();
    let gls_at = |par: &[f64]| -> Option<Gls> {
        let vp = |i: usize| -> (Mat, Vec<Mat>) {
            let ix = &units[i];
            let ni = ix.len();
            let ti: Vec<f64> = ix.iter().map(|k| tt[*k]).collect();
            let a: Vec<f64> = iac.iter().map(|k| par[*k]).collect();
            let sw = |o: Mat| -> Mat {
                let mut o = o;
                for c in 0..ni {
                    for r in 0..ni {
                        o[(r, c)] /= (w1[ix[r]] * w1[ix[c]]).sqrt();
                    }
                }
                o
            };
            let o = sw(omega(&form, &a, &ti, tmin));
            let mut v = o.scale(par[np2]);
            for k in 0..np2 {
                v = v.add(&zz[i][k].scale(par[k]));
            }
            let mut dl: Vec<Mat> = zz[i].clone();
            dl.push(o);
            for k in 0..na {
                let h = 1e-6;
                let mut ap = a.clone();
                let mut am = a.clone();
                ap[k] += h;
                am[k] -= h;
                let d = omega(&form, &ap, &ti, tmin).sub(&omega(&form, &am, &ti, tmin)).scale(par[np2] / (2.0 * h));
                dl.push(sw(d));
            }
            (v, dl)
        };
        gls(&units, x, y, &vp)
    };
    let free: Vec<usize> = if estimate_ac { (0..nv).collect() } else { (0..=np2).collect() };
    let ok_ac = |a: &[f64]| a.iter().all(|v| v.abs() < 0.999);
    let conv = spec.opt_f64("converge", 1e-4);
    // SuperMix's Maxiter counts its EM iterations, which come before the Fisher scoring
    // iterations; 0 EM iterations still means scoring to convergence
    let maxit = match spec.opt_usize("maxiter", 100) {
        0 => 100,
        m => m,
    };
    let mut cur = gls_at(&par).ok_or("the starting values give a covariance matrix that isn't positive definite")?;
    let start_ll = cur.ll;
    let start_theta = cur.beta.clone();
    let sub = |info: &Mat| -> Mat {
        let m = free.len();
        let mut o = Mat::zeros(m, m);
        for (a, i) in free.iter().enumerate() {
            for (b, j) in free.iter().enumerate() {
                o[(a, b)] = info[(*i, *j)];
            }
        }
        o
    };
    let mut iter = 0;
    let mut hist = Vec::new();
    loop {
        iter += 1;
        let g: Vec<f64> = free.iter().map(|k| cur.score[*k]).collect();
        let step = match sub(&cur.info).solve(&g) {
            Some(s) => s,
            None => break,
        };
        let mut t = 1.0;
        let mut new = None;
        let mut pn = par.clone();
        for _ in 0..=30 {
            pn = par.clone();
            for (k, f) in free.iter().enumerate() {
                pn[*f] = par[*f] + t * step[k];
            }
            let a: Vec<f64> = iac.iter().map(|k| pn[*k]).collect();
            if ok_ac(&a) {
                new = gls_at(&pn);
                if new.as_ref().map(|r| r.ll >= cur.ll - 1e-10).unwrap_or(false) {
                    break;
                }
            }
            new = None;
            t /= 2.0;
        }
        let new = match new {
            Some(r) => r,
            None => break,
        };
        let d = step.iter().map(|s| (t * s).abs()).fold(0.0, f64::max);
        hist.push([-cur.ll, -new.ll, g.iter().map(|v| v * v).sum::<f64>().sqrt(), iter as f64, 0.0]);
        par = pn;
        cur = new;
        if d < conv * 1e-2 || iter >= maxit {
            break;
        }
    }
    let vb = cur.xvx.safe_inv();
    let iv = sub(&cur.info).safe_inv();
    let mut vv = Mat::zeros(nv, nv);
    for (a, i) in free.iter().enumerate() {
        for (b, j) in free.iter().enumerate() {
            vv[(*i, *j)] = iv[(a, b)];
        }
    }
    let mut vn: Vec<String> = vech_names(&ds.z2names).into_iter().map(|s| format!("{s} (2)")).collect();
    vn.push("Residual".into());
    vn.extend((1..=na).map(|k| format!("AutoCor{k}")));
    let p0 = ds.x.len();
    let mut theta = vec![0.0; p0];
    let mut se = vec![0.0; p0];
    for (k, j) in keepx.iter().enumerate() {
        theta[*j] = cur.beta[k];
        se[*j] = vb[(k, k)].max(0.0).sqrt();
    }
    theta.extend(&par);
    se.extend(vv.diag_vec().iter().map(|x| x.max(0.0).sqrt()));
    let mut fit = Fit {
        spec: spec.clone(),
        kind: "linear_ar".into(),
        levels: 2,
        theta,
        se,
        ll: cur.ll,
        nfree: p + free.len(),
        iter,
        history: hist,
        fnames: ds.xnames.clone(),
        vnames: vn,
        rnames: ds.z2names.clone(),
        nf: p0,
        q: q2,
        q1: 1,
        aliased_fixed: aliased_x,
        j: units.len(),
        vcov_fixed: vb,
        vcov_var: vv,
        errorform: Some(form),
        nac: na,
        start_ll: Some(start_ll),
        start_theta,
        ..Default::default()
    };
    fit.n_per2 = units.iter().map(|u| u.len()).collect();
    fit.unit_ids = top_ids(&ds.id2, &lev2);
    let _ = n;
    fit.design = ds;
    Ok(fit)
}
