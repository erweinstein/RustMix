// rustmix's compiled core (Rust, via extendr). The R wrappers are in R/engine.R.
// All indices passed from R are 0-based.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use extendr_api::prelude::*;

mod fam;
mod glmm;
mod glmm3;
mod la;
mod par;

use fam::{Family, Link};

/// TRUE when the compiled core is present
#[extendr]
fn rs_ok() -> bool {
    true
}

fn family(code: i32, link: i32, alpha: f64) -> Family {
    match code {
        1 => Family::Ordinal(Link::from_code(link)),
        2 => Family::Poisson,
        3 => Family::NegBin(alpha),
        4 => Family::Nominal,
        _ => Family::Binary(Link::from_code(link)),
    }
}

/// Two-level marginal log-likelihood by quadrature, with gradient (need >= 1) and Hessian
/// (need >= 2), and every unit's posterior mean and covariance
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_glmm2(fam: i32, link: i32, alpha: f64, nch: i32, nf: i32, q: i32, y: &[f64], nt: &[f64], kind: &[i32], w1: &[f64], c0: &[f64], jf: &[f64], jv: &[f64], ptr: &[i32], w2: &[f64],
            theta: &[f64], gx: &[f64], gw: &[f64], mu: &[f64], cl: &[f64], need: i32, threads: i32) -> Result<List> {
    let d = glmm::Data { fam: family(fam, link, alpha), nch: nch as usize, nf: nf as usize, q: q as usize, y, nt, kind, w1, c0, jf, jv, ptr, w2 };
    let t = glmm::total(&d, theta, gx, gw, mu, cl, need as u8, threads.max(1) as usize).map_err(Error::Other)?;
    Ok(list!(ll = t.ll, ll_units = t.ll_units, grad = t.grad, hess = t.hess, mu = t.mu, cov = t.cov))
}

/// Posterior modes of the level-2 random effects and the curvature there
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_modes2(fam: i32, link: i32, alpha: f64, nch: i32, nf: i32, q: i32, y: &[f64], nt: &[f64], kind: &[i32], w1: &[f64], c0: &[f64], jf: &[f64], jv: &[f64], ptr: &[i32], w2: &[f64],
             theta: &[f64], start: &[f64], threads: i32) -> Result<List> {
    let d = glmm::Data { fam: family(fam, link, alpha), nch: nch as usize, nf: nf as usize, q: q as usize, y, nt, kind, w1, c0, jf, jv, ptr, w2 };
    let (mu, cov, lp) = glmm::modes(&d, theta, start, threads.max(1) as usize).map_err(Error::Other)?;
    Ok(list!(mu = mu, cov = cov, lpost = lp))
}

/// Three-level marginal log-likelihood by nested adaptive quadrature, with gradient and
/// Hessian, and the posterior moments of every level-2 and level-3 unit
#[extendr]
#[allow(clippy::too_many_arguments)]
fn rs_glmm3(fam: i32, link: i32, alpha: f64, nch: i32, nf: i32, q2: i32, q3: i32, y: &[f64], nt: &[f64], kind: &[i32], w1: &[f64], c0: &[f64], jf: &[f64], jv2: &[f64], jv3: &[f64],
            ptr: &[i32], w2: &[f64], ptr3: &[i32], w3: &[f64], theta: &[f64], gx: &[f64], gw: &[f64], mu2: &[f64], cl2: &[f64], mu3: &[f64], cl3: &[f64], need: i32, threads: i32) -> Result<List> {
    let d = glmm::Data { fam: family(fam, link, alpha), nch: nch as usize, nf: nf as usize, q: q2 as usize, y, nt, kind, w1, c0, jf, jv: jv2, ptr, w2 };
    let dd = glmm3::Data3 { d, q3: q3 as usize, jv3, ptr3, w3 };
    let t = glmm3::total3(&dd, theta, gx, gw, mu2, cl2, mu3, cl3, need as u8, threads.max(1) as usize).map_err(Error::Other)?;
    Ok(list!(ll = t.ll, ll_units = t.ll_units, grad = t.grad, hess = t.hess, mu2 = t.mu2, cov2 = t.cov2, mu3 = t.mu3, cov3 = t.cov3))
}

extendr_module! {
    mod rustmix;
    fn rs_ok;
    fn rs_glmm2;
    fn rs_modes2;
    fn rs_glmm3;
}
