// Marginal likelihood of two-level generalized linear mixed models by (adaptive) Gauss-Hermite
// quadrature, with its exact gradient and Hessian, as SuperMix computes them (Manual, sections
// 10.3.2-10.3.7): the random effects v of a level-2 unit are integrated against their normal
// density with covariance Phi, the parameters are (fixed part, the non-duplicated elements of
// Phi row-wise), and second derivatives follow Louis' identity,
//   d2 log f(y)/dt dt' = E[H(v)] + E[s(v) s(v)'] - E[s(v)] E[s(v)]',
// the expectations being over the posterior of v given the unit's data. Adaptive quadrature
// places the nodes at the posterior mean plus sqrt(2) times the Cholesky factor of the posterior
// covariance, both carried over from the previous evaluation.
//
// Observations reach the likelihood through channels (see fam.rs): channel value
// = c0 + Jf . theta_fixed + Jv . v.

use crate::fam::{obs_ll, Family};
use crate::la::{chol_inverse, chol_lower};
use rayon::prelude::*;

pub struct Data<'a> {
    pub fam: Family,
    pub nch: usize,
    pub nf: usize,
    pub q: usize,
    pub y: &'a [f64],
    pub nt: &'a [f64],
    pub kind: &'a [i32],
    pub w1: &'a [f64],
    pub c0: &'a [f64],
    pub jf: &'a [f64],
    pub jv: &'a [f64],
    pub ptr: &'a [i32],
    pub w2: &'a [f64],
}

pub struct UnitOut {
    pub ll: f64,
    pub grad: Vec<f64>,
    pub hess: Vec<f64>,
    pub mu: Vec<f64>,
    pub cov: Vec<f64>,
}

/// row-wise lower-triangle index pairs of a q x q matrix: (0,0), (1,0), (1,1), (2,0), ...
pub fn vech_pairs(q: usize) -> Vec<(usize, usize)> {
    let mut v = Vec::new();
    for r in 0..q {
        for s in 0..=r {
            v.push((r, s));
        }
    }
    v
}

pub fn unvech(phi: &[f64], q: usize) -> Vec<f64> {
    let mut m = vec![0.0; q * q];
    for (k, &(r, s)) in vech_pairs(q).iter().enumerate() {
        m[r + s * q] = phi[k];
        m[s + r * q] = phi[k];
    }
    m
}

/// log density of N(0, Phi) at v (minv = Phi^-1, ldet = log|Phi|), its gradient with respect to
/// the vech elements and (if wanted) their Hessian
pub fn log_g(v: &[f64], minv: &[f64], ldet: f64, q: usize, pairs: &[(usize, usize)], want_h: bool, g: &mut [f64], h: &mut [f64]) -> f64 {
    let mut u = vec![0.0; q];
    for r in 0..q {
        let mut s = 0.0;
        for c in 0..q {
            s += minv[r + c * q] * v[c];
        }
        u[r] = s;
    }
    let vu: f64 = (0..q).map(|r| v[r] * u[r]).sum();
    let m = |a: usize, b: usize| minv[a + b * q];
    let np = pairs.len();
    // (2 - delta)/2 * (uu' - M)_rs : 1 for off-diagonal, 1/2 on the diagonal
    for (k, &(r, s)) in pairs.iter().enumerate() {
        let f = if r == s { 0.5 } else { 1.0 };
        g[k] = f * (u[r] * u[s] - m(r, s));
    }
    if want_h {
        for (a, &(r, s)) in pairs.iter().enumerate() {
            let ca = if r == s { 0.5 } else { 1.0 };
            for (b, &(t, w)) in pairs.iter().enumerate().take(a + 1) {
                let cb = if t == w { 0.5 } else { 1.0 };
                let tr = m(s, t) * m(w, r) + m(s, w) * m(t, r) + m(r, t) * m(w, s) + m(r, w) * m(t, s);
                let qf = u[r] * (m(s, t) * u[w] + m(s, w) * u[t]) + u[s] * (m(r, t) * u[w] + m(r, w) * u[t]);
                let val = ca * cb * (0.5 * tr - qf);
                h[a + b * np] = val;
                h[b + a * np] = val;
            }
        }
    }
    -0.5 * (q as f64) * (2.0 * std::f64::consts::PI).ln() - 0.5 * ldet - 0.5 * vu
}

/// Product Gauss-Hermite rule in q dimensions: nodes (q per node) and log weights
pub fn grid(gx: &[f64], gw: &[f64], q: usize) -> (Vec<f64>, Vec<f64>) {
    let n = gx.len();
    let total = n.pow(q as u32);
    let mut z = Vec::with_capacity(total * q);
    let mut lw = Vec::with_capacity(total);
    let mut idx = vec![0usize; q];
    for _ in 0..total {
        let mut l = 0.0;
        for d in 0..q {
            z.push(gx[idx[d]]);
            l += gw[idx[d]].ln();
        }
        lw.push(l);
        for d in 0..q {
            idx[d] += 1;
            if idx[d] < n {
                break;
            }
            idx[d] = 0;
        }
    }
    (z, lw)
}

/// One level-2 unit: marginal log-likelihood, gradient, Hessian (need = 0, 1, 2) and the
/// posterior mean and covariance of v.
#[allow(clippy::too_many_arguments)]
pub fn unit(d: &Data, j: usize, thf: &[f64], minv: &[f64], ldet: f64, pairs: &[(usize, usize)], z: &[f64], lw: &[f64], mu: &[f64], cl: &[f64], need: u8) -> UnitOut {
    let (q, nch, nf) = (d.q, d.nch, d.nf);
    let np = pairs.len();
    let nt = nf + np;
    let (a, b) = (d.ptr[j] as usize, d.ptr[j + 1] as usize);
    // channel values at v = 0
    let nobs = b - a;
    let mut base = vec![0.0; nobs * nch];
    for i in a..b {
        for k in 0..nch {
            let row = i * nch + k;
            let mut s = d.c0[row];
            let jf = &d.jf[row * nf..(row + 1) * nf];
            for f in 0..nf {
                s += jf[f] * thf[f];
            }
            base[(i - a) * nch + k] = s;
        }
    }
    let ldc: f64 = (0..q).map(|r| cl[r + r * q].ln()).sum::<f64>() + 0.5 * (q as f64) * 2f64.ln();
    let ng = lw.len();
    let mut v = vec![0.0; q];
    let mut ch = vec![0.0; nch];
    let mut dch = vec![0.0; nch];
    let mut ddch = vec![0.0; nch * nch];
    let mut s = vec![0.0; nt];
    let mut hf = vec![0.0; nf * nf];
    let mut gphi = vec![0.0; np];
    let mut hphi = vec![0.0; np * np];
    // running sums, scaled by exp(-mx)
    let mut mx = f64::NEG_INFINITY;
    let mut s0 = 0.0;
    let mut s1 = vec![0.0; if need >= 1 { nt } else { 0 }];
    let mut s2 = vec![0.0; if need >= 2 { nt * nt } else { 0 }];
    let mut sv = vec![0.0; q];
    let mut svv = vec![0.0; q * q];
    let sq2 = std::f64::consts::SQRT_2;
    for g in 0..ng {
        let zg = &z[g * q..(g + 1) * q];
        for r in 0..q {
            let mut t = mu[r];
            for c in 0..=r {
                t += sq2 * cl[r + c * q] * zg[c];
            }
            v[r] = t;
        }
        let zz: f64 = zg.iter().map(|x| x * x).sum();
        let mut l = 0.0;
        if need >= 1 {
            s[..nf].iter_mut().for_each(|x| *x = 0.0);
        }
        if need >= 2 {
            hf.iter_mut().for_each(|x| *x = 0.0);
        }
        for i in a..b {
            let w = d.w1[i];
            if w == 0.0 {
                continue;
            }
            for k in 0..nch {
                let row = i * nch + k;
                let jv = &d.jv[row * q..(row + 1) * q];
                let mut t = base[(i - a) * nch + k];
                for r in 0..q {
                    t += jv[r] * v[r];
                }
                ch[k] = t;
            }
            dch.iter_mut().for_each(|x| *x = 0.0);
            ddch.iter_mut().for_each(|x| *x = 0.0);
            l += w * obs_ll(&d.fam, d.y[i], d.nt[i], d.kind[i] as u8, &ch, &mut dch, &mut ddch);
            if need >= 1 {
                for k in 0..nch {
                    if dch[k] == 0.0 {
                        continue;
                    }
                    let jf = &d.jf[(i * nch + k) * nf..(i * nch + k + 1) * nf];
                    for f in 0..nf {
                        s[f] += w * dch[k] * jf[f];
                    }
                }
            }
            if need >= 2 {
                for k in 0..nch {
                    for k2 in 0..nch {
                        let dd = ddch[k * nch + k2];
                        if dd == 0.0 {
                            continue;
                        }
                        let ja = &d.jf[(i * nch + k) * nf..(i * nch + k + 1) * nf];
                        let jb = &d.jf[(i * nch + k2) * nf..(i * nch + k2 + 1) * nf];
                        for f1 in 0..nf {
                            if ja[f1] == 0.0 {
                                continue;
                            }
                            let x = w * dd * ja[f1];
                            for f2 in 0..nf {
                                hf[f1 + f2 * nf] += x * jb[f2];
                            }
                        }
                    }
                }
            }
        }
        let lg = log_g(&v, minv, ldet, q, pairs, need >= 2, &mut gphi, &mut hphi);
        let lt = l + lg + lw[g] + zz + ldc;
        if !lt.is_finite() {
            continue;
        }
        if lt > mx {
            let sc = (mx - lt).exp();
            if s0 > 0.0 {
                s0 *= sc;
                s1.iter_mut().for_each(|x| *x *= sc);
                s2.iter_mut().for_each(|x| *x *= sc);
                sv.iter_mut().for_each(|x| *x *= sc);
                svv.iter_mut().for_each(|x| *x *= sc);
            }
            mx = lt;
        }
        let e = (lt - mx).exp();
        s0 += e;
        for r in 0..q {
            sv[r] += e * v[r];
            for c in 0..q {
                svv[r + c * q] += e * v[r] * v[c];
            }
        }
        if need >= 1 {
            s[nf..].copy_from_slice(&gphi);
            for t in 0..nt {
                s1[t] += e * s[t];
            }
        }
        if need >= 2 {
            for c in 0..nt {
                for r in 0..nt {
                    s2[r + c * nt] += e * s[r] * s[c];
                }
            }
            for c in 0..nf {
                for r in 0..nf {
                    s2[r + c * nt] += e * hf[r + c * nf];
                }
            }
            for c in 0..np {
                for r in 0..np {
                    s2[(nf + r) + (nf + c) * nt] += e * hphi[r + c * np];
                }
            }
        }
    }
    let ll = mx + s0.ln();
    let mut out = UnitOut { ll, grad: vec![], hess: vec![], mu: vec![0.0; q], cov: vec![0.0; q * q] };
    for r in 0..q {
        out.mu[r] = sv[r] / s0;
    }
    for c in 0..q {
        for r in 0..q {
            out.cov[r + c * q] = svv[r + c * q] / s0 - out.mu[r] * out.mu[c];
        }
    }
    if need >= 1 {
        out.grad = s1.iter().map(|x| x / s0).collect();
    }
    if need >= 2 {
        let mut h = vec![0.0; nt * nt];
        for c in 0..nt {
            for r in 0..nt {
                h[r + c * nt] = s2[r + c * nt] / s0 - out.grad[r] * out.grad[c];
            }
        }
        out.hess = h;
    }
    out
}

pub struct Total {
    pub ll: f64,
    pub ll_units: Vec<f64>,
    pub grad: Vec<f64>,
    pub hess: Vec<f64>,
    pub mu: Vec<f64>,
    pub cov: Vec<f64>,
}

/// All units: weighted sums of the unit log-likelihoods and derivatives (weights w2), and the
/// posterior moments of every unit. `mu`/`cl` hold the adaptive centre and Cholesky factor of
/// every unit (J*q and J*q*q); for non-adaptive quadrature pass zeros and chol(Phi).
#[allow(clippy::too_many_arguments)]
pub fn total(d: &Data, theta: &[f64], gx: &[f64], gw: &[f64], mu: &[f64], cl: &[f64], need: u8, threads: usize) -> Result<Total, String> {
    let (q, nf) = (d.q, d.nf);
    let pairs = vech_pairs(q);
    let np = pairs.len();
    let nt = nf + np;
    let phi = unvech(&theta[nf..nf + np], q);
    let l = chol_lower(&phi, q).ok_or("the level-2 covariance matrix is not positive definite")?;
    let minv = chol_inverse(&l, q);
    let ldet: f64 = 2.0 * (0..q).map(|r| l[r + r * q].ln()).sum::<f64>();
    let (z, lw) = grid(gx, gw, q);
    let nj = d.w2.len();
    let thf = &theta[..nf];
    let f = |j: usize| unit(d, j, thf, &minv, ldet, &pairs, &z, &lw, &mu[j * q..(j + 1) * q], &cl[j * q * q..(j + 1) * q * q], need);
    let outs: Vec<UnitOut> = if threads <= 1 { (0..nj).map(f).collect() } else { crate::par::pool(threads).install(|| (0..nj).into_par_iter().map(f).collect()) };
    let mut t = Total { ll: 0.0, ll_units: Vec::with_capacity(nj), grad: vec![0.0; if need >= 1 { nt } else { 0 }], hess: vec![0.0; if need >= 2 { nt * nt } else { 0 }], mu: Vec::with_capacity(nj * q), cov: Vec::with_capacity(nj * q * q) };
    for (j, o) in outs.into_iter().enumerate() {
        let w = d.w2[j];
        t.ll += w * o.ll;
        t.ll_units.push(o.ll);
        if need >= 1 {
            for k in 0..nt {
                t.grad[k] += w * o.grad[k];
            }
        }
        if need >= 2 {
            for k in 0..nt * nt {
                t.hess[k] += w * o.hess[k];
            }
        }
        t.mu.extend_from_slice(&o.mu);
        t.cov.extend_from_slice(&o.cov);
    }
    Ok(t)
}

/// Posterior mode of every unit's random effects and the inverse of minus the Hessian of the
/// log posterior there (the starting point of adaptive quadrature, and SuperMix's MAP method).
pub fn modes(d: &Data, theta: &[f64], start: &[f64], threads: usize) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>), String> {
    let (q, nf, nch) = (d.q, d.nf, d.nch);
    let pairs = vech_pairs(q);
    let np = pairs.len();
    let phi = unvech(&theta[nf..nf + np], q);
    let l = chol_lower(&phi, q).ok_or("the level-2 covariance matrix is not positive definite")?;
    let minv = chol_inverse(&l, q);
    let thf = &theta[..nf];
    let nj = d.w2.len();
    let f = |j: usize| -> (Vec<f64>, Vec<f64>, f64) {
        let (a, b) = (d.ptr[j] as usize, d.ptr[j + 1] as usize);
        let mut base = vec![0.0; (b - a) * nch];
        for i in a..b {
            for k in 0..nch {
                let row = i * nch + k;
                let mut s = d.c0[row];
                for f in 0..nf {
                    s += d.jf[row * nf + f] * thf[f];
                }
                base[(i - a) * nch + k] = s;
            }
        }
        let obj = |v: &[f64], g: &mut [f64], h: &mut [f64]| -> f64 {
            let mut ch = vec![0.0; nch];
            let mut dch = vec![0.0; nch];
            let mut ddch = vec![0.0; nch * nch];
            g.iter_mut().for_each(|x| *x = 0.0);
            h.iter_mut().for_each(|x| *x = 0.0);
            let mut l = 0.0;
            for i in a..b {
                let w = d.w1[i];
                if w == 0.0 {
                    continue;
                }
                for k in 0..nch {
                    let row = i * nch + k;
                    let mut t = base[(i - a) * nch + k];
                    for r in 0..q {
                        t += d.jv[row * q + r] * v[r];
                    }
                    ch[k] = t;
                }
                dch.iter_mut().for_each(|x| *x = 0.0);
                ddch.iter_mut().for_each(|x| *x = 0.0);
                l += w * obs_ll(&d.fam, d.y[i], d.nt[i], d.kind[i] as u8, &ch, &mut dch, &mut ddch);
                for k in 0..nch {
                    let jk = &d.jv[(i * nch + k) * q..(i * nch + k + 1) * q];
                    for r in 0..q {
                        g[r] += w * dch[k] * jk[r];
                    }
                    for k2 in 0..nch {
                        let jk2 = &d.jv[(i * nch + k2) * q..(i * nch + k2 + 1) * q];
                        let dd = w * ddch[k * nch + k2];
                        for c in 0..q {
                            for r in 0..q {
                                h[r + c * q] += dd * jk[r] * jk2[c];
                            }
                        }
                    }
                }
            }
            for r in 0..q {
                let mut s = 0.0;
                for c in 0..q {
                    s += minv[r + c * q] * v[c];
                    h[r + c * q] -= minv[r + c * q];
                }
                g[r] -= s;
                l -= 0.5 * v[r] * s;
            }
            l
        };
        let mut v: Vec<f64> = start[j * q..(j + 1) * q].to_vec();
        let mut g = vec![0.0; q];
        let mut h = vec![0.0; q * q];
        let mut cur = obj(&v, &mut g, &mut h);
        for _ in 0..100 {
            // Newton step on the concave log posterior: v += (-H)^-1 g, halving if needed
            let neg: Vec<f64> = h.iter().map(|x| -x).collect();
            let lc = match chol_lower(&neg, q) {
                Some(lc) => lc,
                None => break,
            };
            let mut step = g.clone();
            crate::la::chol_solve(&lc, q, &mut step);
            let mut t = 1.0;
            let mut moved = false;
            let mut g2 = vec![0.0; q];
            let mut h2 = vec![0.0; q * q];
            for _ in 0..30 {
                let vn: Vec<f64> = (0..q).map(|r| v[r] + t * step[r]).collect();
                let nv = obj(&vn, &mut g2, &mut h2);
                if nv.is_finite() && nv >= cur - 1e-12 {
                    v = vn;
                    cur = nv;
                    g.copy_from_slice(&g2);
                    h.copy_from_slice(&h2);
                    moved = true;
                    break;
                }
                t *= 0.5;
            }
            let sz: f64 = step.iter().map(|x| (x * t).abs()).fold(0.0, f64::max);
            if !moved || sz < 1e-10 {
                break;
            }
        }
        let neg: Vec<f64> = h.iter().map(|x| -x).collect();
        let cov = match chol_lower(&neg, q) {
            Some(lc) => chol_inverse(&lc, q),
            None => phi.clone(),
        };
        (v, cov, cur)
    };
    let outs: Vec<(Vec<f64>, Vec<f64>, f64)> = if threads <= 1 { (0..nj).map(f).collect() } else { crate::par::pool(threads).install(|| (0..nj).into_par_iter().map(f).collect()) };
    let mut mu = Vec::with_capacity(nj * q);
    let mut cov = Vec::with_capacity(nj * q * q);
    let mut lp = Vec::with_capacity(nj);
    for (m, c, l) in outs {
        mu.extend(m);
        cov.extend(c);
        lp.push(l);
    }
    Ok((mu, cov, lp))
}
