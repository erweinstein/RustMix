//! Special functions without R: the normal distribution function (W. J. Cody's rational
//! approximations, as R's pnorm uses them, accurate to double precision in both tails) and
//! log Gamma.

const SQRT_32: f64 = 5.656_854_249_492_381;
const ONE_SQRT_2PI: f64 = 0.398_942_280_401_432_7;

/// (log Phi(x), log(1 - Phi(x)))
pub fn log_pnorm_both(x: f64) -> (f64, f64) {
    let a = [2.235_252_035_460_683_9, 161.028_231_068_555_88, 1_067.689_485_460_370_9, 18_154.981_253_343_561, 0.065_682_337_918_207_449];
    let b = [47.202_581_904_688_24, 976.098_551_737_776_7, 10_260.932_208_618_978, 45_507.789_335_026_73];
    let c = [
        0.398_941_512_088_134_67, 8.883_149_794_388_376, 93.506_656_132_177_86, 597.270_276_394_800_3, 2_494.537_585_290_372_7, 6_848.190_450_536_282, 11_602.651_437_647_35, 9_842.714_838_383_978,
        1.076_557_677_372_019_2e-8,
    ];
    let d = [22.266_688_044_328_116, 235.387_901_782_625, 1_519.377_599_407_554_8, 6_485.558_298_266_761, 18_615.571_640_885_098, 34_900.952_721_145_98, 38_912.003_286_093_27, 19_685.429_676_859_99];
    let p = [0.215_898_534_057_957, 0.127_401_161_160_247_36, 0.022_235_277_870_649_807, 0.001_421_619_193_227_893_5, 2.911_287_495_116_879e-5, 0.023_073_441_764_940_173];
    let q = [1.284_260_096_144_911_2, 0.468_238_212_480_865_1, 0.065_988_137_868_928_55, 0.003_782_396_332_027_582_4, 7.297_515_550_839_662e-5];
    if x.is_nan() {
        return (f64::NAN, f64::NAN);
    }
    let y = x.abs();
    let eps = f64::EPSILON * 0.5;
    if y <= 0.674_489_75 {
        let (mut xnum, mut xden) = (0.0, 0.0);
        if y > eps {
            let xsq = x * x;
            xnum = a[4] * xsq;
            xden = xsq;
            for i in 0..3 {
                xnum = (xnum + a[i]) * xsq;
                xden = (xden + b[i]) * xsq;
            }
        }
        let temp = x * (xnum + a[3]) / (xden + b[3]);
        return ((0.5 + temp).ln(), (0.5 - temp).ln());
    }
    // the upper tail of |x| (small), then swap for x > 0
    let (lsmall, lbig) = if y <= SQRT_32 {
        let mut xnum = c[8] * y;
        let mut xden = y;
        for i in 0..7 {
            xnum = (xnum + c[i]) * y;
            xden = (xden + d[i]) * y;
        }
        let temp = (xnum + c[7]) / (xden + d[7]);
        let xsq = (y * 16.0).trunc() / 16.0;
        let del = (y - xsq) * (y + xsq);
        let l = -xsq * xsq * 0.5 - del * 0.5 + temp.ln();
        (l, (-(l.exp())).ln_1p())
    } else {
        let xsq = 1.0 / (x * x);
        let mut xnum = p[5] * xsq;
        let mut xden = xsq;
        for i in 0..4 {
            xnum = (xnum + p[i]) * xsq;
            xden = (xden + q[i]) * xsq;
        }
        let mut temp = xsq * (xnum + p[4]) / (xden + q[4]);
        temp = (ONE_SQRT_2PI - temp) / y;
        let xs = (x * 16.0).trunc() / 16.0;
        let del = (x - xs) * (x + xs);
        let l = -xs * xs * 0.5 - del * 0.5 + temp.ln();
        (l, (-(l.exp())).ln_1p())
    };
    if x > 0.0 {
        (lbig, lsmall)
    } else {
        (lsmall, lbig)
    }
}

/// log Phi(x)
pub fn log_pnorm(x: f64) -> f64 {
    log_pnorm_both(x).0
}

/// Phi(x)
pub fn pnorm(x: f64) -> f64 {
    log_pnorm(x).exp()
}

/// Two-sided normal p-value for a z statistic
pub fn p_two(z: f64) -> f64 {
    2.0 * pnorm(-z.abs())
}

/// log Gamma(x) for x > 0 (Lanczos, g = 7, 9 terms; exact sums for small integers)
pub fn ln_gamma(x: f64) -> f64 {
    if x == x.floor() && x >= 1.0 && x <= 171.0 {
        let mut s = 0.0;
        let mut k = 2.0;
        while k < x {
            s += f64::ln(k);
            k += 1.0;
        }
        return s;
    }
    const G: f64 = 7.0;
    const C: [f64; 9] = [
        0.999_999_999_999_809_9, 676.520_368_121_885_1, -1_259.139_216_722_402_8, 771.323_428_777_653_1, -176.615_029_162_140_6, 12.507_343_278_686_905, -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6, 1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        let pi = std::f64::consts::PI;
        return (pi / (pi * x).sin()).abs().ln() - ln_gamma(1.0 - x);
    }
    let x = x - 1.0;
    let mut a = C[0];
    let t = x + G + 0.5;
    for (i, &ci) in C.iter().enumerate().skip(1) {
        a += ci / (x + i as f64);
    }
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
}

/// Gauss-Hermite nodes and weights for the weight function exp(-x^2) (Golub-Welsch), nodes
/// increasing.
pub fn gauss_hermite(n: usize) -> (Vec<f64>, Vec<f64>) {
    if n == 1 {
        return (vec![0.0], vec![std::f64::consts::PI.sqrt()]);
    }
    let mut j = vec![0.0; n * n];
    for i in 0..n - 1 {
        let b = ((i + 1) as f64 / 2.0).sqrt();
        j[i + (i + 1) * n] = b;
        j[(i + 1) + i * n] = b;
    }
    let (ev, vec) = crate::la::sym_eigen(&j, n);
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&a, &b| ev[a].partial_cmp(&ev[b]).unwrap());
    let x: Vec<f64> = idx.iter().map(|&k| ev[k]).collect();
    let w: Vec<f64> = idx.iter().map(|&k| std::f64::consts::PI.sqrt() * vec[k * n] * vec[k * n]).collect();
    (x, w)
}

/// Normal quantile (Wichura's AS 241, about 16 digits)
pub fn qnorm(p: f64) -> f64 {
    if p <= 0.0 {
        return f64::NEG_INFINITY;
    }
    if p >= 1.0 {
        return f64::INFINITY;
    }
    let q = p - 0.5;
    if q.abs() <= 0.425 {
        let r = 0.180625 - q * q;
        return q * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r + 133.14166789178437745) * r
            + 3.387132872796366608)
            / (((((((r * 5226.495278852545925 + 28729.085735721942674) * r + 39307.89580009271061) * r + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r + 42.313330701600911252) * r + 1.0);
    }
    let mut r = if q < 0.0 { p } else { 1.0 - p };
    r = (-r.ln()).sqrt();
    let val = if r <= 5.0 {
        let r = r - 1.6;
        (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r + 0.24178072517745061177) * r + 1.27045825245236838258) * r + 3.64784832476320460504) * r + 5.7694972214606914055) * r + 4.6303378461565452959) * r
            + 1.42343711074968357734)
            / (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r + 0.0151986665636164571966) * r + 0.14810397642748007459) * r + 0.68976733498510000455) * r + 1.6763848301838038494) * r + 2.05319162663775882187) * r + 1.0)
    } else {
        let r = r - 5.0;
        (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r + 0.0012426609473880784386) * r + 0.026532189526576123093) * r + 0.29656057182850489123) * r + 1.7848265399172913358) * r + 5.4637849111641143699) * r
            + 6.6579046435011037772)
            / (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r + 1.8463183175100546818e-5) * r + 7.868691311456132591e-4) * r + 0.0148753612908506148525) * r + 0.13692988092273580531) * r + 0.59983220655588793769) * r + 1.0)
    };
    if q < 0.0 {
        -val
    } else {
        val
    }
}

/// CDF of a link's distribution (0 logit, 1 probit, 2 complementary log-log, 3 log-log)
pub fn link_cdf(link: i32, x: f64) -> f64 {
    match link {
        1 => pnorm(x),
        2 => -(-(x.exp())).exp_m1(),
        3 => (-(-x).exp()).exp(),
        _ => 1.0 / (1.0 + (-x).exp()),
    }
}

/// inverse of link_cdf
pub fn link_inv(link: i32, p: f64) -> f64 {
    let p = p.clamp(1e-15, 1.0 - 1e-15);
    match link {
        1 => qnorm(p),
        2 => (-(-p).ln_1p()).ln(),
        3 => -(-p.ln()).ln(),
        _ => (p / (1.0 - p)).ln(),
    }
}
