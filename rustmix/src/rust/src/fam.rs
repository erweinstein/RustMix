// Outcome distributions and link functions of SuperMix's categorical-outcome models, written in
// terms of "channels": the linear predictors an observation's log-likelihood depends on (one for
// binary and count outcomes, the two cumulative arguments around the observed category for
// ordinal outcomes, one per non-reference category for nominal outcomes). Each family gives the
// log-likelihood and its first and second derivatives with respect to its channels.

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Link {
    Logit,
    Probit,
    Cloglog,
    Loglog,
}

impl Link {
    pub fn from_code(c: i32) -> Link {
        match c {
            1 => Link::Probit,
            2 => Link::Cloglog,
            3 => Link::Loglog,
            _ => Link::Logit,
        }
    }
}

/// log(1 + e^x) without overflow
pub fn softplus(x: f64) -> f64 {
    if x > 0.0 {
        x + (-x).exp().ln_1p()
    } else {
        x.exp().ln_1p()
    }
}

extern "C" {
    fn Rf_pnorm5(x: f64, mu: f64, sigma: f64, lower_tail: i32, log_p: i32) -> f64;
    fn Rf_lgammafn(x: f64) -> f64;
}

/// log of the standard normal cdf (R's pnorm, accurate in both tails; a pure function)
pub fn log_pnorm(x: f64) -> f64 {
    unsafe { Rf_pnorm5(x, 0.0, 1.0, 1, 1) }
}

const LN_SQRT_2PI: f64 = 0.918_938_533_204_672_8;

/// log f(x) - the log density of the link's distribution - and f'(x)/f(x)
fn log_dens(link: Link, x: f64) -> (f64, f64) {
    match link {
        Link::Logit => {
            let lf = -softplus(-x) - softplus(x);
            let p = 1.0 / (1.0 + (-x).exp());
            (lf, 1.0 - 2.0 * p)
        }
        Link::Probit => (-0.5 * x * x - LN_SQRT_2PI, -x),
        Link::Cloglog => (x - x.exp(), 1.0 - x.exp()),
        Link::Loglog => (-x - (-x).exp(), (-x).exp() - 1.0),
    }
}

/// log F(x), d/dx, d2/dx2
pub fn lcdf(link: Link, x: f64) -> (f64, f64, f64) {
    match link {
        Link::Logit => {
            let p = 1.0 / (1.0 + (-x).exp());
            (-softplus(-x), 1.0 - p, -p * (1.0 - p))
        }
        Link::Probit => {
            let lp = log_pnorm(x);
            let r = (-0.5 * x * x - LN_SQRT_2PI - lp).exp();
            (lp, r, -r * (x + r))
        }
        Link::Cloglog => {
            let t = x.exp();
            if t < 1e-300 {
                return (x, 1.0, 0.0);
            }
            let em = t.exp_m1();
            let lf = (-(-t).exp_m1()).ln();
            if !em.is_finite() {
                return (lf, 0.0, 0.0);
            }
            let g = t / em;
            (lf, g, t * (em - t * t.exp()) / (em * em))
        }
        Link::Loglog => {
            let (a, b, c) = lsurv(Link::Cloglog, -x);
            (a, -b, c)
        }
    }
}

/// log(1 - F(x)), d/dx, d2/dx2
pub fn lsurv(link: Link, x: f64) -> (f64, f64, f64) {
    match link {
        Link::Logit | Link::Probit => {
            let (a, b, c) = lcdf(link, -x);
            (a, -b, c)
        }
        Link::Cloglog => {
            let t = x.exp();
            (-t, -t, -t)
        }
        Link::Loglog => {
            let (a, b, c) = lcdf(Link::Cloglog, -x);
            (a, -b, c)
        }
    }
}

/// log(F(hi) - F(lo)) and its derivatives with respect to (hi, lo): value, [d_hi, d_lo],
/// [d_hi_hi, d_hi_lo, d_lo_lo]
pub fn ldiff(link: Link, hi: f64, lo: f64) -> (f64, [f64; 2], [f64; 3]) {
    let (lfh, lsh) = (lcdf(link, hi).0, lsurv(link, hi).0);
    let (lfl, lsl) = (lcdf(link, lo).0, lsurv(link, lo).0);
    // P = F(hi) - F(lo) = S(lo) - S(hi); pick the form without cancellation
    let lp = if hi + lo < 0.0 {
        lfh + (-(lfl - lfh).exp()).ln_1p()
    } else {
        lsl + (-(lsh - lsl).exp()).ln_1p()
    };
    let (dh, gh) = log_dens(link, hi);
    let (dl, gl) = log_dens(link, lo);
    let a = (dh - lp).exp(); // f(hi)/P
    let b = (dl - lp).exp(); // f(lo)/P
    (lp, [a, -b], [gh * a - a * a, a * b, -gl * b - b * b])
}

/// Per-observation log-likelihood in channel space. `ch` holds the channel values; returns the
/// log-likelihood and fills `d` (first derivatives) and `dd` (second derivatives, row-major
/// nch x nch).
#[derive(Clone, Debug)]
pub enum Family {
    /// y successes out of n trials, P(success) = F(eta)
    Binary(Link),
    /// cumulative model; channel 0 = upper argument, 1 = lower argument (kind says which exist)
    Ordinal(Link),
    Poisson,
    /// negative binomial with variance mu + alpha mu^2
    NegBin(f64),
    /// baseline-category logits, one channel per non-reference category
    Nominal,
}

/// kind codes for ordinal observations: which cumulative arguments the probability uses
pub const ORD_LOW: u8 = 0; // P = F(a_hi)          (lowest category)
pub const ORD_MID: u8 = 1; // P = F(a_hi) - F(a_lo)
pub const ORD_TOP: u8 = 2; // P = 1 - F(a_lo)      (highest category, or censored)

pub fn obs_ll(fam: &Family, y: f64, nt: f64, kind: u8, ch: &[f64], d: &mut [f64], dd: &mut [f64]) -> f64 {
    match fam {
        Family::Binary(link) => {
            let (lf, a1, a2) = lcdf(*link, ch[0]);
            let (ls, b1, b2) = lsurv(*link, ch[0]);
            let f = nt - y;
            d[0] = y * a1 + f * b1;
            dd[0] = y * a2 + f * b2;
            // with the binomial coefficient ln C(n, y), as SuperMix's -2lnL has it
            let lc = if nt > 1.0 { ln_gamma(nt + 1.0) - ln_gamma(y + 1.0) - ln_gamma(f + 1.0) } else { 0.0 };
            (if y > 0.0 { y * lf } else { 0.0 }) + (if f > 0.0 { f * ls } else { 0.0 }) + lc
        }
        Family::Ordinal(link) => match kind {
            ORD_LOW => {
                let (l, a, b) = lcdf(*link, ch[0]);
                d[0] = a;
                dd[0] = b;
                l
            }
            ORD_TOP => {
                let (l, a, b) = lsurv(*link, ch[1]);
                d[1] = a;
                dd[3] = b;
                l
            }
            _ => {
                let (l, g, h) = ldiff(*link, ch[0], ch[1]);
                d[0] = g[0];
                d[1] = g[1];
                dd[0] = h[0];
                dd[1] = h[1];
                dd[2] = h[1];
                dd[3] = h[2];
                l
            }
        },
        Family::Poisson => {
            let mu = ch[0].exp();
            d[0] = y - mu;
            dd[0] = -mu;
            y * ch[0] - mu - ln_gamma(y + 1.0)
        }
        Family::NegBin(al) => {
            let mu = ch[0].exp();
            let a = *al;
            let r = 1.0 / a;
            d[0] = (y - mu) / (1.0 + a * mu);
            dd[0] = -mu * (1.0 + a * y) / ((1.0 + a * mu) * (1.0 + a * mu));
            ln_gamma(y + r) - ln_gamma(r) - ln_gamma(y + 1.0) + y * (a * mu).ln() - (y + r) * (a * mu).ln_1p()
        }
        Family::Nominal => {
            let k = ch.len();
            let m = ch.iter().fold(0.0f64, |m, &v| m.max(v));
            let mut s = (-m).exp();
            for &v in ch {
                s += (v - m).exp();
            }
            let lse = m + s.ln();
            let yc = y as usize; // 0 = reference, c = channel c-1
            for c in 0..k {
                let p = (ch[c] - lse).exp();
                d[c] = (if yc == c + 1 { 1.0 } else { 0.0 }) - p;
                for e in 0..k {
                    let pe = (ch[e] - lse).exp();
                    dd[c * k + e] = -p * ((if c == e { 1.0 } else { 0.0 }) - pe);
                }
            }
            (if yc >= 1 { ch[yc - 1] } else { 0.0 }) - lse
        }
    }
}

/// log Gamma(x) (R's lgammafn)
pub fn ln_gamma(x: f64) -> f64 {
    unsafe { Rf_lgammafn(x) }
}
