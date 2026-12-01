//! The data a model uses (records with missing values dropped, as SuperMix drops them) and the
//! "channels" the categorical engines work with (see fam.rs). Ports of smx_design and .channels.

use crate::data::Dataset;
use crate::spec::Spec;

#[derive(Clone, Debug, Default)]
pub struct Design {
    pub n_all: usize,
    /// rows of the data that were kept
    pub rows: Vec<usize>,
    pub y: Vec<f64>,
    pub x: Vec<Vec<f64>>,
    pub xnames: Vec<String>,
    pub z1: Vec<Vec<f64>>,
    pub z1names: Vec<String>,
    pub z2: Vec<Vec<f64>>,
    pub z2names: Vec<String>,
    pub z3: Vec<Vec<f64>>,
    pub z3names: Vec<String>,
    pub id2: Vec<f64>,
    pub id3: Option<Vec<f64>>,
    pub off: Vec<f64>,
    pub nt: Vec<f64>,
    pub cens: Option<Vec<f64>>,
    pub w1: Vec<f64>,
    pub w2v: Option<Vec<f64>>,
    pub w3v: Option<Vec<f64>>,
    pub time: Option<Vec<f64>>,
    pub crosstab: Option<Vec<f64>>,
}

impl Design {
    pub fn n(&self) -> usize {
        self.y.len()
    }
}

fn is_int(n: &str) -> bool {
    n.eq_ignore_ascii_case("intercept") || n.eq_ignore_ascii_case("intcept")
}

/// a variable of the data; "intercept" is a column of ones when the data has none
pub fn var(data: &Dataset, name: &str) -> Result<Vec<f64>, String> {
    if let Some(c) = data.col(name) {
        return Ok(c.to_vec());
    }
    if is_int(name) {
        return Ok(vec![1.0; data.nrow()]);
    }
    Err(format!("the variable {name} is not in the data"))
}

pub fn design(spec: &Spec, data: &Dataset) -> Result<Design, String> {
    let mut used: Vec<String> = Vec::new();
    for v in [&spec.level3id, &spec.level2id, &spec.dependent, &spec.predictors, &spec.l1random, &spec.l2random, &spec.l3random, &spec.offset, &spec.ntrials, &spec.censor, &spec.weight1, &spec.weight2, &spec.weight3, &spec.timevar] {
        for n in v {
            if !used.contains(n) {
                used.push(n.clone());
            }
        }
    }
    if spec.dependent.is_empty() {
        return Err("no dependent variable has been chosen".into());
    }
    let n0 = data.nrow();
    let cols: Vec<Vec<f64>> = used.iter().map(|v| var(data, v)).collect::<Result<_, _>>()?;
    let mut keep = vec![true; n0];
    for c in &cols {
        for i in 0..n0 {
            if c[i].is_nan() || spec.global_miss == Some(c[i]) {
                keep[i] = false;
            }
        }
    }
    let dep = var(data, &spec.dependent[0])?;
    if let Some(m) = spec.dependent_miss {
        for i in 0..n0 {
            if dep[i] == m {
                keep[i] = false;
            }
        }
    }
    let rows: Vec<usize> = (0..n0).filter(|i| keep[*i]).collect();
    if rows.is_empty() {
        return Err("no records are left after dropping missing values".into());
    }
    let get = |v: &str| -> Vec<f64> {
        let k = used.iter().position(|u| u == v).unwrap();
        rows.iter().map(|&i| cols[k][i]).collect()
    };
    let mat = |vs: &[String]| -> Vec<Vec<f64>> { vs.iter().map(|v| get(v)).collect() };
    let n = rows.len();
    let w1 = if let Some(w) = spec.weight1.first() {
        let w = get(w);
        let s: f64 = w.iter().sum();
        w.iter().map(|x| x * n as f64 / s).collect()
    } else {
        vec![1.0; n]
    };
    Ok(Design {
        n_all: n0,
        y: get(&spec.dependent[0]),
        x: mat(&spec.predictors),
        xnames: spec.predictors.clone(),
        z1: mat(&spec.l1random),
        z1names: spec.l1random.clone(),
        z2: mat(&spec.l2random),
        z2names: spec.l2random.clone(),
        z3: mat(&spec.l3random),
        z3names: spec.l3random.clone(),
        id2: if let Some(v) = spec.level2id.first() { get(v) } else { (1..=n).map(|i| i as f64).collect() },
        id3: spec.level3id.first().map(|v| get(v)),
        off: if let Some(v) = spec.offset.first() { get(v).iter().map(|x| x.ln()).collect() } else { vec![0.0; n] },
        nt: if let Some(v) = spec.ntrials.first() { get(v) } else { vec![1.0; n] },
        cens: spec.censor.first().map(|v| get(v)),
        w1,
        w2v: spec.weight2.first().map(|v| get(v)),
        w3v: spec.weight3.first().map(|v| get(v)),
        time: spec.timevar.first().map(|v| get(v)),
        crosstab: spec.crosstab.first().and_then(|v| var(data, v).ok()).map(|c| rows.iter().map(|&i| c[i]).collect()),
        rows,
    })
}

/// consecutive runs of equal ids, numbered from 0 (SuperMix treats each run as one unit)
pub fn runs(id: &[f64]) -> Vec<usize> {
    let mut out = Vec::with_capacity(id.len());
    let mut k = 0usize;
    for i in 0..id.len() {
        if i > 0 && id[i] != id[i - 1] {
            k += 1;
        }
        out.push(k);
    }
    out
}

/// runs of pairs (a, b)
pub fn runs2(a: &[f64], b: &[f64]) -> Vec<usize> {
    let mut out = Vec::with_capacity(a.len());
    let mut k = 0usize;
    for i in 0..a.len() {
        if i > 0 && (a[i] != a[i - 1] || b[i] != b[i - 1]) {
            k += 1;
        }
        out.push(k);
    }
    out
}

/// start of every run and the end (length J+1)
pub fn run_ptr(run: &[usize]) -> Vec<i32> {
    let j = run.last().map(|x| x + 1).unwrap_or(0);
    let mut cnt = vec![0i32; j];
    for r in run {
        cnt[*r] += 1;
    }
    let mut p = vec![0i32; j + 1];
    for k in 0..j {
        p[k + 1] = p[k] + cnt[k];
    }
    p
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Fam {
    Binary,
    Ordinal,
    Poisson,
    NegBin,
    Nominal,
}

impl Fam {
    pub fn of(spec: &Spec) -> Result<Fam, String> {
        Ok(match spec.model.as_str() {
            "binary" => Fam::Binary,
            "ordinal" => Fam::Ordinal,
            "nominal" => Fam::Nominal,
            "count" => {
                if spec.distribution.as_deref().map(|d| d.eq_ignore_ascii_case("nbin")).unwrap_or(false) && spec.dispersion.unwrap_or(1.0) > 0.0 {
                    Fam::NegBin
                } else {
                    Fam::Poisson
                }
            }
            m => return Err(format!("model type not handled by the categorical engine: {m}")),
        })
    }
    pub fn name(&self) -> &'static str {
        match self {
            Fam::Binary => "binary",
            Fam::Ordinal => "ordinal",
            Fam::Poisson => "poisson",
            Fam::NegBin => "nbin",
            Fam::Nominal => "nominal",
        }
    }
    pub fn family(&self, link: i32, alpha: f64) -> crate::fam::Family {
        use crate::fam::{Family, Link};
        match self {
            Fam::Binary => Family::Binary(Link::from_code(link)),
            Fam::Ordinal => Family::Ordinal(Link::from_code(link)),
            Fam::Poisson => Family::Poisson,
            Fam::NegBin => Family::NegBin(alpha),
            Fam::Nominal => Family::Nominal,
        }
    }
}

pub fn link_code(spec: &Spec) -> i32 {
    match spec.link.as_deref().unwrap_or("logistic").to_lowercase().as_str() {
        "probit" => 1,
        "comp_log-log" | "cloglog" => 2,
        "log-log" | "loglog" => 3,
        _ => 0,
    }
}

#[derive(Clone, Debug, Default)]
pub struct Channels {
    pub nch: usize,
    pub nf: usize,
    pub c0: Vec<f64>,
    pub jf: Vec<f64>,
    pub jv: Vec<f64>,
    pub y: Vec<f64>,
    pub kind: Vec<i32>,
    pub fnames: Vec<String>,
    pub nthr: usize,
    pub cats: Vec<f64>,
    pub sgn: f64,
    pub refcat: usize,
    pub others: Vec<usize>,
    pub qmult: usize,
    pub q: usize,
}

fn cats_of(spec: &Spec, y: &[f64]) -> Vec<f64> {
    if !spec.categories.is_empty() {
        return spec.categories.clone();
    }
    let mut c: Vec<f64> = y.to_vec();
    c.sort_by(|a, b| a.partial_cmp(b).unwrap());
    c.dedup();
    c
}

/// channels for the fixed part X and random part `z` (the level-2 or level-3 effects)
pub fn channels(fam: Fam, ds: &Design, z: &[Vec<f64>], spec: &Spec) -> Result<Channels, String> {
    let n = ds.n();
    let p = ds.x.len();
    let q = z.len();
    match fam {
        Fam::Binary | Fam::Poisson | Fam::NegBin => {
            let mut jf = vec![0.0; n * p];
            let mut jv = vec![0.0; n * q];
            for i in 0..n {
                for f in 0..p {
                    jf[i * p + f] = ds.x[f][i];
                }
                for r in 0..q {
                    jv[i * q + r] = z[r][i];
                }
            }
            let mut y = ds.y.clone();
            let mut cats = vec![];
            if fam == Fam::Binary && spec.ntrials.is_empty() {
                cats = cats_of(spec, &ds.y);
                let mx = cats.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                y = y.iter().map(|v| if *v == mx { 1.0 } else { 0.0 }).collect();
            }
            Ok(Channels { nch: 1, nf: p, c0: ds.off.clone(), jf, jv, y, kind: vec![0; n], fnames: ds.xnames.clone(), nthr: 0, cats, sgn: 1.0, refcat: 0, others: vec![], qmult: 1, q })
        }
        Fam::Ordinal => {
            let cats = cats_of(spec, &ds.y);
            let c = cats.len();
            let yc: Vec<usize> = ds.y.iter().map(|v| cats.iter().position(|x| x == v).map(|k| k + 1)).collect::<Option<Vec<_>>>().ok_or("the dependent variable has values not among the categories")?;
            let hasc = ds.cens.is_some();
            let nthr = if hasc { c } else { c - 1 };
            let k = spec.interactions.unwrap_or(0).max(0) as usize;
            let sgn = if spec.opt("modelterms").map(|m| m.eq_ignore_ascii_case("add")).unwrap_or(false) { 1.0 } else { -1.0 };
            let nf = nthr + p + k * (nthr.saturating_sub(1));
            let mut fnames: Vec<String> = (1..=nthr).map(|i| format!("Threshold{i}")).collect();
            fnames.extend(ds.xnames.iter().cloned());
            if k > 0 {
                for cc in 2..=nthr {
                    for v in ds.xnames.iter().take(k) {
                        fnames.push(format!("{v}*Thresh{cc}"));
                    }
                }
            }
            let nch = 2;
            let mut jf = vec![0.0; n * nch * nf];
            let mut jv = vec![0.0; n * nch * q];
            let mut kind = vec![0i32; n];
            let arg = |i: usize, cc: usize, slot: usize, jf: &mut Vec<f64>, jv: &mut Vec<f64>| {
                let row = i * nch + slot;
                jf[row * nf + cc - 1] = 1.0;
                for f in 0..p {
                    jf[row * nf + nthr + f] = sgn * ds.x[f][i];
                }
                if k > 0 && cc >= 2 {
                    for f in 0..k {
                        jf[row * nf + nthr + p + (cc - 2) * k + f] = sgn * ds.x[f][i];
                    }
                }
                for r in 0..q {
                    jv[row * q + r] = sgn * z[r][i];
                }
            };
            for i in 0..n {
                let cc = yc[i];
                let ev = !hasc || ds.cens.as_ref().unwrap()[i] == 1.0;
                if !ev {
                    kind[i] = 2;
                    arg(i, cc, 1, &mut jf, &mut jv);
                } else if cc == 1 {
                    kind[i] = 0;
                    arg(i, 1, 0, &mut jf, &mut jv);
                } else if cc == c && !hasc {
                    kind[i] = 2;
                    arg(i, c - 1, 1, &mut jf, &mut jv);
                } else {
                    kind[i] = 1;
                    arg(i, cc, 0, &mut jf, &mut jv);
                    arg(i, cc - 1, 1, &mut jf, &mut jv);
                }
            }
            let mut c0 = vec![0.0; n * nch];
            for i in 0..n {
                for s in 0..nch {
                    c0[i * nch + s] = sgn * ds.off[i];
                }
            }
            Ok(Channels { nch, nf, c0, jf, jv, y: yc.iter().map(|v| *v as f64).collect(), kind, fnames, nthr, cats, sgn, refcat: 0, others: vec![], qmult: 1, q })
        }
        Fam::Nominal => {
            let cats = cats_of(spec, &ds.y);
            let c = cats.len();
            let last = spec.opt("refcat").map(|m| m.eq_ignore_ascii_case("last")).unwrap_or(false);
            let refc = if last { c } else { 1 };
            let others: Vec<usize> = (1..=c).filter(|k| *k != refc).collect();
            let y: Vec<f64> = ds
                .y
                .iter()
                .map(|v| {
                    let yc = cats.iter().position(|x| x == v).map(|k| k + 1).unwrap_or(0);
                    others.iter().position(|o| *o == yc).map(|k| (k + 1) as f64).unwrap_or(0.0)
                })
                .collect();
            let nch = c - 1;
            let nf = p * nch;
            let qq = q * nch;
            let mut jf = vec![0.0; n * nch * nf];
            let mut jv = vec![0.0; n * nch * qq];
            for i in 0..n {
                for cc in 0..nch {
                    let row = i * nch + cc;
                    for f in 0..p {
                        jf[row * nf + cc * p + f] = ds.x[f][i];
                    }
                    for r in 0..q {
                        jv[row * qq + cc * q + r] = z[r][i];
                    }
                }
            }
            let mut fnames = Vec::new();
            for o in &others {
                for v in &ds.xnames {
                    fnames.push(format!("{v}_{}", crate::data::fmtnum(cats[o - 1])));
                }
            }
            Ok(Channels { nch, nf, c0: vec![0.0; n * nch], jf, jv, y, kind: vec![0; n], fnames, nthr: 0, cats, sgn: 1.0, refcat: refc, others, qmult: nch, q: qq })
        }
    }
}
