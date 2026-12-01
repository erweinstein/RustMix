// Three-level generalized linear mixed models (Manual 10.3): for level-3 unit k,
//   f(y_k) = int g(v3; Phi3) prod_j [ int g(v2; Phi2) prod_i f(y_kji | v2, v3) dv2 ]^w2_j dv3,
// by nested adaptive Gauss-Hermite quadrature. The outer nodes sit at the posterior mean of v3
// plus sqrt(2) times the Cholesky factor of its posterior covariance; the inner nodes of each
// level-2 unit at that unit's (marginal) posterior mean and covariance, both from the previous
// evaluation. Parameters: (fixed part, vech Phi2, vech Phi3). Derivatives by Louis' identity
// applied at both levels:
//   d log f / dt = E_a[S_a],   S_a = sum_j w2_j E_{b|a}[s] + d log g3/dt,
//   d2 log f / dt dt' = E_a[H_a + S_a S_a'] - E_a[S_a] E_a[S_a]',
//   H_a = sum_j w2_j (E_{b|a}[h + s s'] - E_{b|a}[s] E_{b|a}[s]') + d2 log g3,
// with a the outer and b the inner nodes.

use crate::fam::obs_ll;
use crate::glmm::{grid, log_g, unvech, vech_pairs, Data};
use crate::la::{chol_inverse, chol_lower};
use rayon::prelude::*;

pub struct Data3<'a> {
    pub d: Data<'a>, // level-2 part: q = q2, jv = level-2 design, ptr over records, w2 per level-2 unit
    pub q3: usize,
    pub jv3: &'a [f64],
    pub ptr3: &'a [i32], // level-3 unit k holds level-2 units ptr3[k]..ptr3[k+1]
    pub w3: &'a [f64],
}

struct Inner {
    ll: f64,
    g: Vec<f64>,  // E[s] over (fixed, Phi2)
    h: Vec<f64>,  // E[h + s s'] - E[s]E[s]'
    m1: Vec<f64>, // E[v2]
    m2: Vec<f64>, // E[v2 v2']
}

pub struct Out3 {
    pub ll: f64,
    pub ll_units: Vec<f64>,
    pub grad: Vec<f64>,
    pub hess: Vec<f64>,
    pub mu2: Vec<f64>,
    pub cov2: Vec<f64>,
    pub mu3: Vec<f64>,
    pub cov3: Vec<f64>,
}

#[allow(clippy::too_many_arguments)]
fn inner(d: &Data, j: usize, base: &[f64], minv: &[f64], ldet: f64, pairs: &[(usize, usize)], z: &[f64], lw: &[f64], mu: &[f64], cl: &[f64], need: u8) -> Inner {
    let (q, nch, nf) = (d.q, d.nch, d.nf);
    let np = pairs.len();
    let nt = nf + np;
    let (a, b) = (d.ptr[j] as usize, d.ptr[j + 1] as usize);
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
    let m1: Vec<f64> = sv.iter().map(|x| x / s0).collect();
    let m2: Vec<f64> = svv.iter().map(|x| x / s0).collect();
    let g: Vec<f64> = s1.iter().map(|x| x / s0).collect();
    let mut h = vec![0.0; if need >= 2 { nt * nt } else { 0 }];
    if need >= 2 {
        for c in 0..nt {
            for r in 0..nt {
                h[r + c * nt] = s2[r + c * nt] / s0 - g[r] * g[c];
            }
        }
    }
    Inner { ll, g, h, m1, m2 }
}

/// One level-3 unit
#[allow(clippy::too_many_arguments)]
fn unit3(dd: &Data3, k: usize, thf: &[f64], m2inv: &[f64], ld2: f64, p2: &[(usize, usize)], m3inv: &[f64], ld3: f64, p3: &[(usize, usize)],
         z2: &[f64], lw2: &[f64], z3: &[f64], lw3: &[f64], mu2: &[f64], cl2: &[f64], mu3: &[f64], cl3: &[f64], need: u8)
         -> (f64, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let d = &dd.d;
    let (q2, q3, nch, nf) = (d.q, dd.q3, d.nch, d.nf);
    let (np2, np3) = (p2.len(), p3.len());
    let ni = nf + np2; // parameters the inner integrals depend on
    let nt = ni + np3;
    let (ja, jb) = (dd.ptr3[k] as usize, dd.ptr3[k + 1] as usize);
    let (ra, rb) = (d.ptr[ja] as usize, d.ptr[jb] as usize);
    // channel values at v2 = v3 = 0
    let mut base0 = vec![0.0; (rb - ra) * nch];
    for i in ra..rb {
        for c in 0..nch {
            let row = i * nch + c;
            let mut s = d.c0[row];
            for f in 0..nf {
                s += d.jf[row * nf + f] * thf[f];
            }
            base0[(i - ra) * nch + c] = s;
        }
    }
    let mut base = base0.clone();
    let ldc3: f64 = (0..q3).map(|r| cl3[r + r * q3].ln()).sum::<f64>() + 0.5 * (q3 as f64) * 2f64.ln();
    let sq2 = std::f64::consts::SQRT_2;
    let ng = lw3.len();
    let nj = jb - ja;
    let mut v3 = vec![0.0; q3];
    let mut g3 = vec![0.0; np3];
    let mut h3 = vec![0.0; np3 * np3];
    let mut sa = vec![0.0; nt];
    let mut ha = vec![0.0; if need >= 2 { nt * nt } else { 0 }];
    let mut mx = f64::NEG_INFINITY;
    let mut s0 = 0.0;
    let mut s1 = vec![0.0; if need >= 1 { nt } else { 0 }];
    let mut s2 = vec![0.0; if need >= 2 { nt * nt } else { 0 }];
    let mut sv3 = vec![0.0; q3];
    let mut svv3 = vec![0.0; q3 * q3];
    let mut sm1 = vec![0.0; nj * q2];
    let mut sm2 = vec![0.0; nj * q2 * q2];
    for g in 0..ng {
        let zg = &z3[g * q3..(g + 1) * q3];
        for r in 0..q3 {
            let mut t = mu3[r];
            for c in 0..=r {
                t += sq2 * cl3[r + c * q3] * zg[c];
            }
            v3[r] = t;
        }
        let zz: f64 = zg.iter().map(|x| x * x).sum();
        for i in ra..rb {
            for c in 0..nch {
                let row = i * nch + c;
                let mut t = base0[(i - ra) * nch + c];
                for r in 0..q3 {
                    t += dd.jv3[row * q3 + r] * v3[r];
                }
                base[(i - ra) * nch + c] = t;
            }
        }
        let mut la = 0.0;
        sa.iter_mut().for_each(|x| *x = 0.0);
        ha.iter_mut().for_each(|x| *x = 0.0);
        let mut ins = Vec::with_capacity(nj);
        for j in ja..jb {
            let off = (d.ptr[j] as usize - ra) * nch;
            let o = inner(d, j, &base[off..], m2inv, ld2, p2, z2, lw2, &mu2[j * q2..(j + 1) * q2], &cl2[j * q2 * q2..(j + 1) * q2 * q2], need);
            let w = d.w2[j];
            la += w * o.ll;
            if need >= 1 {
                for t in 0..ni {
                    sa[t] += w * o.g[t];
                }
            }
            if need >= 2 {
                for c in 0..ni {
                    for r in 0..ni {
                        ha[r + c * nt] += w * o.h[r + c * ni];
                    }
                }
            }
            ins.push(o);
        }
        let lg = log_g(&v3, m3inv, ld3, q3, p3, need >= 2, &mut g3, &mut h3);
        let lt = la + lg + lw3[g] + zz + ldc3;
        if !lt.is_finite() {
            continue;
        }
        if need >= 1 {
            sa[ni..].copy_from_slice(&g3);
        }
        if need >= 2 {
            for c in 0..np3 {
                for r in 0..np3 {
                    ha[(ni + r) + (ni + c) * nt] += h3[r + c * np3];
                }
            }
        }
        if lt > mx {
            let sc = (mx - lt).exp();
            if s0 > 0.0 {
                s0 *= sc;
                s1.iter_mut().for_each(|x| *x *= sc);
                s2.iter_mut().for_each(|x| *x *= sc);
                sv3.iter_mut().for_each(|x| *x *= sc);
                svv3.iter_mut().for_each(|x| *x *= sc);
                sm1.iter_mut().for_each(|x| *x *= sc);
                sm2.iter_mut().for_each(|x| *x *= sc);
            }
            mx = lt;
        }
        let e = (lt - mx).exp();
        s0 += e;
        for r in 0..q3 {
            sv3[r] += e * v3[r];
            for c in 0..q3 {
                svv3[r + c * q3] += e * v3[r] * v3[c];
            }
        }
        for (jj, o) in ins.iter().enumerate() {
            for r in 0..q2 {
                sm1[jj * q2 + r] += e * o.m1[r];
            }
            for r in 0..q2 * q2 {
                sm2[jj * q2 * q2 + r] += e * o.m2[r];
            }
        }
        if need >= 1 {
            for t in 0..nt {
                s1[t] += e * sa[t];
            }
        }
        if need >= 2 {
            for c in 0..nt {
                for r in 0..nt {
                    s2[r + c * nt] += e * (ha[r + c * nt] + sa[r] * sa[c]);
                }
            }
        }
    }
    let ll = mx + s0.ln();
    let grad: Vec<f64> = s1.iter().map(|x| x / s0).collect();
    let mut hess = vec![0.0; if need >= 2 { nt * nt } else { 0 }];
    if need >= 2 {
        for c in 0..nt {
            for r in 0..nt {
                hess[r + c * nt] = s2[r + c * nt] / s0 - grad[r] * grad[c];
            }
        }
    }
    let m3: Vec<f64> = sv3.iter().map(|x| x / s0).collect();
    let mut c3 = vec![0.0; q3 * q3];
    for c in 0..q3 {
        for r in 0..q3 {
            c3[r + c * q3] = svv3[r + c * q3] / s0 - m3[r] * m3[c];
        }
    }
    let mut m2v = vec![0.0; nj * q2];
    let mut c2v = vec![0.0; nj * q2 * q2];
    for jj in 0..nj {
        for r in 0..q2 {
            m2v[jj * q2 + r] = sm1[jj * q2 + r] / s0;
        }
        for c in 0..q2 {
            for r in 0..q2 {
                c2v[jj * q2 * q2 + r + c * q2] = sm2[jj * q2 * q2 + r + c * q2] / s0 - m2v[jj * q2 + r] * m2v[jj * q2 + c];
            }
        }
    }
    (ll, grad, hess, m3, c3, m2v, c2v)
}

#[allow(clippy::too_many_arguments)]
pub fn total3(dd: &Data3, theta: &[f64], gx: &[f64], gw: &[f64], mu2: &[f64], cl2: &[f64], mu3: &[f64], cl3: &[f64], need: u8, threads: usize) -> Result<Out3, String> {
    let d = &dd.d;
    let (q2, q3, nf) = (d.q, dd.q3, d.nf);
    let (p2, p3) = (vech_pairs(q2), vech_pairs(q3));
    let (np2, np3) = (p2.len(), p3.len());
    let nt = nf + np2 + np3;
    let inv = |v: &[f64], q: usize, what: &str| -> Result<(Vec<f64>, f64), String> {
        let m = unvech(v, q);
        let l = chol_lower(&m, q).ok_or(format!("the {what} covariance matrix is not positive definite"))?;
        Ok((chol_inverse(&l, q), 2.0 * (0..q).map(|r| l[r + r * q].ln()).sum::<f64>()))
    };
    let (m2inv, ld2) = inv(&theta[nf..nf + np2], q2, "level-2")?;
    let (m3inv, ld3) = inv(&theta[nf + np2..nt], q3, "level-3")?;
    let (z2, lw2) = grid(gx, gw, q2);
    let (z3, lw3) = grid(gx, gw, q3);
    let nk = dd.w3.len();
    let thf = &theta[..nf];
    let f = |k: usize| unit3(dd, k, thf, &m2inv, ld2, &p2, &m3inv, ld3, &p3, &z2, &lw2, &z3, &lw3, mu2, cl2, &mu3[k * q3..(k + 1) * q3], &cl3[k * q3 * q3..(k + 1) * q3 * q3], need);
    let outs: Vec<_> = if threads <= 1 { (0..nk).map(f).collect() } else { crate::par::pool(threads).install(|| (0..nk).into_par_iter().map(f).collect()) };
    let nj = d.w2.len();
    let mut o = Out3 { ll: 0.0, ll_units: Vec::with_capacity(nk), grad: vec![0.0; if need >= 1 { nt } else { 0 }], hess: vec![0.0; if need >= 2 { nt * nt } else { 0 }],
                       mu2: Vec::with_capacity(nj * q2), cov2: Vec::with_capacity(nj * q2 * q2), mu3: Vec::with_capacity(nk * q3), cov3: Vec::with_capacity(nk * q3 * q3) };
    for (k, (ll, g, h, m3, c3, m2, c2)) in outs.into_iter().enumerate() {
        let w = dd.w3[k];
        o.ll += w * ll;
        o.ll_units.push(ll);
        for t in 0..o.grad.len() {
            o.grad[t] += w * g[t];
        }
        for t in 0..o.hess.len() {
            o.hess[t] += w * h[t];
        }
        o.mu3.extend(m3);
        o.cov3.extend(c3);
        o.mu2.extend(m2);
        o.cov2.extend(c2);
    }
    Ok(o)
}
