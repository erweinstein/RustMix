//! Model specifications: SuperMix's syntax (.inp) files and model-setup (.mum) files. Field names
//! follow the syntax commands (as in the R package's `smx_spec`).

use crate::data::{fmtnum, Dataset};

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Transform {
    pub name: String,
    pub fix: Vec<f64>,
    pub cov1: Vec<f64>,
    pub cov2: Vec<f64>,
    pub cov3: Vec<f64>,
    pub thresh: Vec<f64>,
    pub fixbythresh: Vec<f64>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Spec {
    /// continuous, ordinal, nominal, count or binary
    pub model: String,
    /// reproduce SuperMix 2.1 where its own rule is wrong (not part of SuperMix's syntax, so never
    /// written to .inp or .mum files): at present, its non-adaptive quadrature for count models
    pub compat: bool,
    /// the Options command, keys in lower case, in order
    pub options: Vec<(String, String)>,
    pub link: Option<String>,
    pub distribution: Option<String>,
    pub scale: Option<String>,
    pub dispersion: Option<f64>,
    pub thrandom2: Option<bool>,
    pub thrandom3: Option<bool>,
    pub varnames: Vec<String>,
    pub title1: Option<String>,
    pub title2: Option<String>,
    pub datafile: String,
    pub level2id: Vec<String>,
    pub level3id: Vec<String>,
    pub dependent: Vec<String>,
    pub categories: Vec<f64>,
    pub crosstab: Vec<String>,
    pub meanstable: Vec<String>,
    pub dependent_miss: Option<f64>,
    pub global_miss: Option<f64>,
    pub predictors: Vec<String>,
    pub l1random: Vec<String>,
    pub l2random: Vec<String>,
    pub l3random: Vec<String>,
    pub fixpattype: Option<String>,
    pub fixpat: Vec<f64>,
    pub cov1pattype: Option<String>,
    pub cov2pattype: Option<String>,
    pub cov3pattype: Option<String>,
    pub cov1pat: Vec<f64>,
    pub cov2pat: Vec<f64>,
    pub cov3pat: Vec<f64>,
    pub fixstart: Vec<f64>,
    pub errstart: Vec<f64>,
    pub cov1start: Vec<f64>,
    pub cov2start: Vec<f64>,
    pub cov3start: Vec<f64>,
    pub thresholdstart: Vec<f64>,
    pub autostart: Vec<f64>,
    pub autocor: Option<String>,
    pub errorform: Option<String>,
    pub autoterms: Option<usize>,
    pub timevar: Vec<String>,
    pub offset: Vec<String>,
    pub ntrials: Vec<String>,
    pub censor: Vec<String>,
    pub interactions: Option<i32>,
    pub weight1: Vec<String>,
    pub weight2: Vec<String>,
    pub weight3: Vec<String>,
    pub weighting: Option<String>,
    pub transforms: Vec<Transform>,
    pub unknown: Vec<String>,
}

impl Spec {
    pub fn opt(&self, k: &str) -> Option<&str> {
        self.options.iter().find(|(a, _)| a == k).map(|(_, v)| v.as_str())
    }
    pub fn set_opt(&mut self, k: &str, v: &str) {
        if let Some(x) = self.options.iter_mut().find(|(a, _)| a == k) {
            x.1 = v.to_string();
        } else {
            self.options.push((k.to_string(), v.to_string()));
        }
    }
    pub fn opt_f64(&self, k: &str, d: f64) -> f64 {
        self.opt(k).and_then(|v| v.parse().ok()).unwrap_or(d)
    }
    pub fn opt_usize(&self, k: &str, d: usize) -> usize {
        self.opt(k).and_then(|v| v.parse::<f64>().ok()).map(|v| v as usize).unwrap_or(d)
    }
    pub fn levels(&self) -> usize {
        if !self.level3id.is_empty() {
            3
        } else {
            2
        }
    }
}

// ------------------------------------------------------------------------------------------
// .inp

/// Split a syntax file into commands: they end with ';', text in single quotes is kept whole.
fn commands(txt: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut q = false;
    for c in txt.chars() {
        if c == '\r' {
            continue;
        }
        if c == '\'' {
            q = !q;
        }
        if c == ';' && !q {
            out.push(std::mem::take(&mut cur));
        } else {
            cur.push(c);
        }
    }
    if !cur.trim().is_empty() {
        out.push(cur);
    }
    out.into_iter().map(|s| s.split_whitespace().collect::<Vec<_>>().join(" ")).filter(|s| !s.is_empty()).collect()
}

/// Words of a value; quoted names stay whole and lose their quotes.
fn words(v: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut q = false;
    let mut had = false;
    for c in v.chars() {
        if c == '\'' {
            q = !q;
            had = true;
            continue;
        }
        if c.is_whitespace() && !q {
            if !cur.is_empty() || had {
                out.push(std::mem::take(&mut cur));
            }
            had = false;
        } else {
            cur.push(c);
        }
    }
    if !cur.is_empty() || had {
        out.push(cur);
    }
    out
}

fn nums(v: &str) -> Vec<f64> {
    words(v).iter().map(|w| w.parse().unwrap_or(f64::NAN)).collect()
}

/// Read a SuperMix syntax (.inp) file.
pub fn read_inp(text: &str) -> Spec {
    let mut s = Spec::default();
    let mut cur_tr: Option<Transform> = None;
    for cm in commands(text) {
        let lower = cm.to_lowercase();
        if lower.starts_with("options") && lower[7..].trim_start().chars().next().map(|c| c == '=' || c.is_alphabetic()).unwrap_or(true) {
            let rest = cm[7..].trim_start().trim_start_matches('=');
            // key = value pairs (spaces around '=' allowed)
            let norm = rest.replace(" =", "=").replace("= ", "=");
            for p in norm.split_whitespace() {
                if let Some((k, v)) = p.split_once('=') {
                    s.options.push((k.trim().to_lowercase(), v.trim().to_string()));
                }
            }
            continue;
        }
        let (k, v) = match cm.split_once('=') {
            Some((k, v)) => (k.trim().to_lowercase(), v.trim().to_string()),
            None => (cm.trim().to_lowercase(), String::new()),
        };
        match k.as_str() {
            "model" => s.model = v.to_lowercase(),
            "link" => s.link = Some(v.to_lowercase()),
            "distribution" => s.distribution = Some(v.to_lowercase()),
            "scale" => s.scale = Some(v.to_lowercase()),
            "dispersion" => s.dispersion = v.parse().ok(),
            "varnames" => s.varnames = words(&v),
            "title1" => s.title1 = Some(v),
            "title2" => s.title2 = Some(v),
            "datafile" => s.datafile = v,
            "level2id" => s.level2id = words(&v),
            "level3id" => s.level3id = words(&v),
            "dependent" => s.dependent = words(&v),
            "categories" => s.categories = nums(&v),
            "crosstab" => s.crosstab = words(&v),
            "meanstable" => s.meanstable = words(&v),
            "dependent_miss" => s.dependent_miss = v.parse().ok(),
            "global_miss" => s.global_miss = v.parse().ok(),
            "predictors" => s.predictors = words(&v),
            "l1random" => s.l1random = words(&v),
            "l2random" => s.l2random = words(&v),
            "l3random" => s.l3random = words(&v),
            "thrandom2" => s.thrandom2 = Some(v.eq_ignore_ascii_case("yes")),
            "thrandom3" => s.thrandom3 = Some(v.eq_ignore_ascii_case("yes")),
            "fixpattype" => s.fixpattype = Some(v.to_lowercase()),
            "fixpat" => s.fixpat = nums(&v),
            "cov1pattype" => s.cov1pattype = Some(v.to_lowercase()),
            "cov2pattype" => s.cov2pattype = Some(v.to_lowercase()),
            "cov3pattype" => s.cov3pattype = Some(v.to_lowercase()),
            "cov1pat" => s.cov1pat = nums(&v),
            "cov2pat" => s.cov2pat = nums(&v),
            "cov3pat" => s.cov3pat = nums(&v),
            "fixstart" => s.fixstart = nums(&v),
            "errstart" => s.errstart = nums(&v),
            "cov1start" => s.cov1start = nums(&v),
            "cov2start" => s.cov2start = nums(&v),
            "cov3start" => s.cov3start = nums(&v),
            "thresholdstart" => s.thresholdstart = nums(&v),
            "autostart" => s.autostart = nums(&v),
            "autocor" => s.autocor = Some(v.to_lowercase()),
            "errorform" => s.errorform = Some(v.to_lowercase()),
            "timevar" => s.timevar = words(&v),
            "offset" => s.offset = words(&v),
            "ntrials" => s.ntrials = words(&v),
            "censor" => s.censor = words(&v),
            "interactions" => s.interactions = v.trim().parse().ok(),
            "weight1" => s.weight1 = words(&v),
            "weight2" => s.weight2 = words(&v),
            "weight3" => s.weight3 = words(&v),
            "weighting" => s.weighting = Some(v),
            "transformnames" => {}
            "transf_start" => cur_tr = Some(Transform { name: v, ..Default::default() }),
            "fixtransf" => {
                if let Some(t) = cur_tr.as_mut() {
                    t.fix = nums(&v)
                }
            }
            "cov1transf" => {
                if let Some(t) = cur_tr.as_mut() {
                    t.cov1 = nums(&v)
                }
            }
            "cov2transf" => {
                if let Some(t) = cur_tr.as_mut() {
                    t.cov2 = nums(&v)
                }
            }
            "cov3transf" => {
                if let Some(t) = cur_tr.as_mut() {
                    t.cov3 = nums(&v)
                }
            }
            "threshtransf" => {
                if let Some(t) = cur_tr.as_mut() {
                    t.thresh = nums(&v)
                }
            }
            "fixbythresh" => {
                if let Some(t) = cur_tr.as_mut() {
                    t.fixbythresh = nums(&v)
                }
            }
            "transf_end" => {
                if let Some(t) = cur_tr.take() {
                    s.transforms.push(t)
                }
            }
            _ => s.unknown.push(cm.clone()),
        }
    }
    if s.model == "ordered" {
        s.model = "ordinal".into();
    }
    s
}

fn q(x: &str) -> String {
    let simple = x.chars().next().map(|c| c.is_ascii_alphabetic() || c == '_').unwrap_or(false) && x.chars().all(|c| c.is_ascii_alphanumeric() || c == '_');
    if simple {
        x.to_string()
    } else {
        format!("'{x}'")
    }
}

fn wrap_words(head: &str, ws: &[String]) -> Vec<String> {
    let mut lines = Vec::new();
    let mut cur = head.to_string();
    for w in ws {
        if cur.len() + 1 + w.len() > 119 && cur.len() > head.len() {
            lines.push(cur);
            cur = format!("    {w}");
        } else if cur == head {
            cur = format!("{cur} {w}");
        } else {
            cur = format!("{cur} {w}");
        }
    }
    lines.push(cur);
    lines
}

fn opt_name(k: &str) -> String {
    match k {
        "output" => "Output",
        "converge" => "Converge",
        "maxiter" => "Maxiter",
        "bayes" => "Bayes",
        "method" => "Method",
        "nquadpts" => "NQuadPTS",
        "modelterms" => "ModelTerms",
        "refcat" => "RefCat",
        "acm" => "ACM",
        "summary" => "Summary",
        "deviance" => "Deviance",
        "nfree" => "NFree",
        _ => return k.to_string(),
    }
    .to_string()
}

fn joinf(v: &[f64]) -> String {
    v.iter().map(|x| fmtnum(*x)).collect::<Vec<_>>().join(" ")
}

pub fn model_keyword(m: &str) -> &'static str {
    match m {
        "continuous" => "Continuous",
        "ordinal" => "Ordinal",
        "nominal" => "Nominal",
        "count" => "Count",
        _ => "Binary",
    }
}

/// Write a specification as a SuperMix syntax file, in the order and spelling of SuperMix's
/// model-setup window (CR-LF line ends).
pub fn write_inp(s: &Spec) -> String {
    let mut l: Vec<String> = Vec::new();
    l.push(format!("Model={};", model_keyword(&s.model)));
    let opt: Vec<String> = s.options.iter().map(|(k, v)| format!("{}={}", opt_name(k), v)).collect();
    l.push(format!("Options {};", opt.join(" ")));
    if let Some(v) = &s.link {
        l.push(format!("Link={v};"));
    }
    if let Some(v) = &s.distribution {
        l.push(format!("Distribution={v};"));
    }
    if let Some(v) = s.dispersion {
        l.push(format!("Dispersion={};", fmtnum(v)));
    }
    if let Some(v) = &s.scale {
        l.push(format!("Scale={v};"));
    }
    if let Some(v) = s.thrandom2 {
        l.push(format!("ThRandom2={};", if v { "yes" } else { "no" }));
    }
    if let Some(v) = s.thrandom3 {
        l.push(format!("ThRandom3={};", if v { "yes" } else { "no" }));
    }
    let vn: Vec<String> = s.varnames.iter().map(|x| q(x)).collect();
    let mut w = wrap_words("Varnames= ", &vn);
    if let Some(x) = w.last_mut() {
        x.push(';');
    }
    l.extend(w);
    if let Some(v) = &s.title1 {
        l.push(format!("Title1={};", v.replace(';', ",")));
    }
    if let Some(v) = &s.title2 {
        l.push(format!("Title2={};", v.replace(';', ",")));
    }
    l.push(format!("DataFile={};", s.datafile));
    let w1 = |l: &mut Vec<String>, k: &str, v: &[String]| {
        if !v.is_empty() {
            l.push(format!("{k}= {};", v.iter().map(|x| q(x)).collect::<Vec<_>>().join(" ")));
        }
    };
    w1(&mut l, "Level2ID", &s.level2id);
    w1(&mut l, "Level3ID", &s.level3id);
    w1(&mut l, "Dependent", &s.dependent);
    if !s.categories.is_empty() {
        l.push(format!("Categories= {};", joinf(&s.categories)));
    }
    w1(&mut l, "Crosstab", &s.crosstab);
    w1(&mut l, "MeansTable", &s.meanstable);
    if let Some(v) = s.dependent_miss {
        l.push(format!("Dependent_Miss={};", fmtnum(v)));
    }
    if let Some(v) = s.global_miss {
        l.push(format!("Global_Miss={};", fmtnum(v)));
    }
    if !s.predictors.is_empty() {
        let pv: Vec<String> = s.predictors.iter().map(|x| q(x)).collect();
        let mut p = wrap_words("Predictors=", &pv);
        if let Some(x) = p.last_mut() {
            x.push(';');
        }
        l.extend(p);
    }
    w1(&mut l, "L1Random", &s.l1random);
    w1(&mut l, "L2Random", &s.l2random);
    w1(&mut l, "L3Random", &s.l3random);
    w1(&mut l, "Weight1", &s.weight1);
    w1(&mut l, "Weight2", &s.weight2);
    w1(&mut l, "Weight3", &s.weight3);
    w1(&mut l, "Censor", &s.censor);
    w1(&mut l, "NTrials", &s.ntrials);
    if let Some(v) = s.interactions {
        l.push(format!("Interactions= {v};"));
    }
    for (k, v) in [("FixStart", &s.fixstart), ("ErrStart", &s.errstart), ("Cov2Start", &s.cov2start), ("Cov3Start", &s.cov3start), ("ThresholdStart", &s.thresholdstart)] {
        if !v.is_empty() {
            l.push(format!("{k}= {};", joinf(v)));
        }
    }
    let pt = |x: &str| -> String {
        match x {
            "free" => "Free",
            "correlated" => "Correlated",
            "independent" => "Independent",
            "unidimensional" => "Unidimensional",
            "user-defined" => "User-Defined",
            o => return o.to_string(),
        }
        .to_string()
    };
    l.push(format!("FixPatType={};", pt(s.fixpattype.as_deref().unwrap_or("free"))));
    if !s.fixpat.is_empty() {
        l.push(format!("FixPat= {};", joinf(&s.fixpat)));
    }
    if !s.l1random.is_empty() {
        if let Some(v) = &s.cov1pattype {
            l.push(format!("Cov1PatType={};", pt(v)));
        }
    }
    if !s.l2random.is_empty() {
        l.push(format!("Cov2PatType={};", pt(s.cov2pattype.as_deref().unwrap_or("correlated"))));
    }
    if !s.cov2pat.is_empty() {
        l.push(format!("Cov2Pat= {};", joinf(&s.cov2pat)));
    }
    if !s.l3random.is_empty() {
        l.push(format!("Cov3PatType={};", pt(s.cov3pattype.as_deref().unwrap_or("correlated"))));
    }
    if !s.cov3pat.is_empty() {
        l.push(format!("Cov3Pat= {};", joinf(&s.cov3pat)));
    }
    w1(&mut l, "Offset", &s.offset);
    if let Some(v) = &s.autocor {
        let k = match v.as_str() {
            "none" => "None",
            "fixed" => "Fixed",
            "all" => "All",
            o => o,
        };
        l.push(format!("AutoCor={k};"));
    }
    if let Some(v) = &s.errorform {
        l.push(format!("ErrorForm={};", v.to_uppercase()));
    }
    w1(&mut l, "TimeVar", &s.timevar);
    if !s.autostart.is_empty() {
        l.push(format!("AutoStart= {};", joinf(&s.autostart)));
    }
    if !s.transforms.is_empty() {
        l.push(format!("TransformNames= {};", s.transforms.iter().map(|t| t.name.clone()).collect::<Vec<_>>().join(" ")));
        for t in &s.transforms {
            l.push(format!("Transf_Start= {};", t.name));
            for (k, v) in [("FixTransf", &t.fix), ("Cov2Transf", &t.cov2), ("Cov3Transf", &t.cov3), ("ThreshTransf", &t.thresh), ("FixbyThresh", &t.fixbythresh)] {
                if !v.is_empty() {
                    l.push(format!("{k}= {};", joinf(v)));
                }
            }
            l.push(format!("Transf_End= {};", t.name));
        }
    }
    l.join("\r\n") + "\r\n"
}

// ------------------------------------------------------------------------------------------
// .mum (INI)

pub type Ini = Vec<(String, Vec<(String, String)>)>;

pub fn read_ini(text: &str) -> Ini {
    let mut out: Ini = Vec::new();
    for ln in text.lines() {
        let ln = ln.trim_end_matches('\r');
        let t = ln.trim();
        if t.starts_with('[') && t.ends_with(']') {
            out.push((t[1..t.len() - 1].to_string(), Vec::new()));
            continue;
        }
        if let Some((k, v)) = ln.split_once('=') {
            if out.is_empty() {
                out.push((String::new(), Vec::new()));
            }
            out.last_mut().unwrap().1.push((k.to_string(), v.to_string()));
        }
    }
    out
}

fn ini_get<'a>(m: &'a Ini, sec: &str, key: &str) -> Option<&'a str> {
    m.iter().find(|(s, _)| s == sec).and_then(|(_, kv)| kv.iter().find(|(k, _)| k == key).map(|(_, v)| v.as_str()))
}

fn ints(v: &str) -> Vec<i64> {
    v.split(',').map(|w| w.trim()).filter(|w| !w.is_empty()).filter_map(|w| w.parse().ok()).collect()
}
fn nums_blank0(v: &str) -> Vec<f64> {
    v.split(',').map(|w| w.trim()).map(|w| if w.is_empty() { 0.0 } else { w.parse().unwrap_or(0.0) }).collect()
}

/// The data file named in a .mum file's [Main] section (a Windows path).
pub fn mum_datafile(text: &str) -> String {
    let m = read_ini(text);
    ini_get(&m, "Main", "DataFile").unwrap_or("").to_string()
}

/// Read a SuperMix model-setup (.mum) file; column numbers refer to `data` (the spreadsheet the
/// setup names). `stem` names the syntax file's data file (stem.dat), as the setup window does.
pub fn read_mum(text: &str, data: &Dataset, stem: &str) -> Spec {
    let m = read_ini(text);
    let g = |sec: &str, key: &str| ini_get(&m, sec, key);
    let gi = |sec: &str, key: &str, d: i64| -> i64 { g(sec, key).and_then(|v| v.trim().parse().ok()).unwrap_or(d) };
    let nm = &data.names;
    let col = |i: i64| -> Vec<String> {
        if i >= 1 && (i as usize) <= nm.len() {
            vec![nm[i as usize - 1].clone()]
        } else {
            vec![]
        }
    };
    let mt = g("Main", "ModelType").unwrap_or("continuous").to_lowercase();
    let model = if mt == "ordered" { "ordinal".to_string() } else { mt };
    let mut s = Spec { model: model.clone(), ..Default::default() };
    let cfg = "Configuration";
    let adv = "Advanced";
    s.set_opt("output", if gi(cfg, "OutputType", 0) == 1 { "detailed" } else { "standard" });
    s.set_opt("converge", g(cfg, "ConvCritera").unwrap_or("0.0001"));
    s.set_opt("maxiter", g(cfg, "EMiterations").unwrap_or("100"));
    s.set_opt("bayes", if gi(cfg, "WriteBayes", 0) == 1 { "Cov_Means" } else { "No" });
    if model == "ordinal" {
        s.set_opt("modelterms", if gi(adv, "ModelTerms", 0) == 1 { "add" } else { "subtract" });
    }
    if model != "continuous" {
        s.set_opt(
            "method",
            match gi(cfg, "OptMeth", 1) {
                0 => "MAP",
                2 => "NADAP",
                _ => "ADAP",
            },
        );
        s.set_opt("nquadpts", g(cfg, "NumQuad").unwrap_or("10"));
    }
    if model == "nominal" {
        s.set_opt("refcat", if gi(adv, "RefCat", 0) == 1 { "last" } else { "first" });
    }
    let links = ["probit", "logistic", "comp_log-log", "log-log"];
    let fm = gi(cfg, "FuncModel", 1).clamp(0, 3) as usize;
    s.link = Some(
        match model.as_str() {
            "continuous" => {
                if gi(adv, "DistModelCont", 0) == 0 {
                    "identity"
                } else {
                    "log"
                }
            }
            "count" => "log",
            "nominal" => "logistic",
            _ => links[fm],
        }
        .to_string(),
    );
    if model == "continuous" {
        s.distribution = Some(["nor", "gam", "invg"][gi(adv, "DistModelCont", 0).clamp(0, 2) as usize].to_string());
    }
    if model == "count" {
        let nb = gi(adv, "DistModelCount", 0) == 1;
        s.distribution = Some(if nb { "nbin" } else { "Poi" }.to_string());
        if nb {
            s.dispersion = Some(g(adv, "Dispersion").and_then(|v| v.parse().ok()).unwrap_or(1.0));
        } else {
            s.scale = Some(["none", "deviance", "pearson"][gi(adv, "EstScaleCount", 0).clamp(0, 2) as usize].to_string());
        }
    }
    if model == "binary" {
        let bin = gi(adv, "DistModelBinary", 0) == 1;
        s.distribution = Some(if bin { "bin" } else { "ber" }.to_string());
        if bin {
            s.scale = Some(["none", "deviance", "pearson"][gi(adv, "EstScaleBinary", 0).clamp(0, 2) as usize].to_string());
            s.ntrials = col(gi(adv, "NumTrials", -1));
        }
    }
    if model == "ordinal" {
        s.thrandom2 = Some(gi(adv, "RandomThresh2", 0) == 1);
        if gi(cfg, "Level3ID", -1) >= 1 {
            s.thrandom3 = Some(gi(adv, "RandomThresh3", 0) == 1);
        }
    }
    s.varnames = nm.clone();
    s.varnames.push("intercept".into());
    s.title1 = g(cfg, "Title1").map(|x| x.to_string());
    s.title2 = g(cfg, "Title2").map(|x| x.to_string());
    s.datafile = format!("{stem}.dat");
    s.level2id = col(gi(cfg, "Level2ID", -1));
    s.level3id = col(gi(cfg, "Level3ID", -1));
    s.dependent = col(gi(cfg, "DepVar", -1));
    let miss = gi("MissingValues", "Missing", 0) == 1;
    let dmiss = if miss { g("MissingValues", "DepVar").and_then(|v| v.parse().ok()) } else { None };
    let gmiss = if miss { g("MissingValues", "Global").and_then(|v| v.parse().ok()) } else { None };
    let v = "Variables";
    if ["ordinal", "nominal", "binary"].contains(&model.as_str()) {
        if let Some(y) = s.dependent.first().and_then(|d| data.col(d)) {
            let mut c: Vec<f64> = y.iter().copied().filter(|x| !x.is_nan() && Some(*x) != dmiss && Some(*x) != gmiss).collect();
            c.sort_by(|a, b| a.partial_cmp(b).unwrap());
            c.dedup();
            s.categories = c;
        }
        if gi(v, "GenerateCrossTab", 0) == 1 {
            s.crosstab = col(gi(v, "CrossTabCol", -1));
        }
    }
    if ["continuous", "count"].contains(&model.as_str()) && gi(v, "GenerateMeans", 0) == 1 {
        s.meanstable = col(gi(v, "MeansCol", -1));
    }
    if miss {
        s.dependent_miss = dmiss;
        s.global_miss = gmiss;
    }
    let fx: Vec<String> = ints(g(v, "Fixed").unwrap_or("")).into_iter().flat_map(col).collect();
    if gi(v, "FixedInt", 1) == 1 && model != "ordinal" {
        s.predictors.push("intercept".into());
    }
    s.predictors.extend(fx);
    if model == "continuous" {
        s.l1random = vec!["intercept".into()];
    }
    let r2: Vec<String> = ints(g(v, "Random2").unwrap_or("")).into_iter().flat_map(col).collect();
    let r3: Vec<String> = ints(g(v, "Random3").unwrap_or("")).into_iter().flat_map(col).collect();
    if gi(v, "Rand2Int", 1) == 1 {
        s.l2random.push("intercept".into());
    }
    s.l2random.extend(r2);
    if !s.level3id.is_empty() {
        if gi(v, "Rand3Int", 1) == 1 {
            s.l3random.push("intercept".into());
        }
        s.l3random.extend(r3);
    }
    for k in 1..=3 {
        let w = col(gi(cfg, &format!("WeightCol{k}"), -1));
        match k {
            1 => s.weight1 = w,
            2 => s.weight2 = w,
            _ => s.weight3 = w,
        }
    }
    if model == "ordinal" && gi(adv, "RightCensor", 0) == 1 {
        s.censor = col(gi(adv, "CensorCol", -1));
    }
    if model == "ordinal" && gi(adv, "ExpVarInter", 0) > 0 && gi(adv, "ExpVarExts", 0) == 1 {
        s.interactions = Some(gi(adv, "ExpVarInter", 0) as i32);
    }
    if gi("StartingValues", "Starting", 0) == 1 {
        let sv = "StartingValues";
        s.fixstart = nums_blank0(g(sv, "StartFixed").unwrap_or(""));
        if model == "continuous" {
            s.errstart = vec![g(sv, "ErrorVariance").and_then(|x| x.parse().ok()).unwrap_or(1.0)];
        }
        s.cov2start = nums_blank0(g(sv, "StartCov2").unwrap_or(""));
        if !s.level3id.is_empty() {
            s.cov3start = nums_blank0(g(sv, "StartCov3").unwrap_or(""));
        }
        if model == "ordinal" {
            let t = nums_blank0(g(sv, "StartThresh").unwrap_or(""));
            s.thresholdstart = t.into_iter().take(s.categories.len().saturating_sub(1)).collect();
        }
    }
    let pat = "Patterns";
    let pts = ["correlated", "independent", "unidimensional", "user-defined"];
    if gi(pat, "ExpVar", 0) == 1 {
        s.fixpattype = Some("user-defined".into());
        s.fixpat = nums_blank0(g(pat, "FixPat").unwrap_or(""));
    } else {
        s.fixpattype = Some("free".into());
    }
    s.cov2pattype = Some(pts[gi(pat, "Random2", 0).clamp(0, 3) as usize].to_string());
    if s.cov2pattype.as_deref() == Some("user-defined") {
        s.cov2pat = nums_blank0(g(pat, "Cov2Pat").unwrap_or(""));
    }
    if !s.level3id.is_empty() {
        s.cov3pattype = Some(pts[gi(pat, "Random3", 0).clamp(0, 3) as usize].to_string());
        if s.cov3pattype.as_deref() == Some("user-defined") {
            s.cov3pat = nums_blank0(g(pat, "Cov3Pat").unwrap_or(""));
        }
    }
    if model == "count" && gi(adv, "TimeOffset", 0) == 1 {
        s.offset = col(gi(adv, "OffsetCol", -1));
    }
    if model == "continuous" {
        let ac = ["none", "fixed", "all"][gi(cfg, "AutoCor", 0).clamp(0, 2) as usize];
        s.autocor = Some(ac.to_string());
        if ac != "none" {
            let ef = ["ar1", "nsar1", "ma1", "arma11", "general"][gi(cfg, "ErrorForm", 0).clamp(0, 4) as usize];
            s.errorform = Some(ef.to_string());
            s.timevar = col(gi(v, "TimeCol", -1));
            let na = gi(cfg, "AutoTerms", 1).max(1) as usize;
            s.autoterms = Some(na);
            let st = nums_blank0(g("StartingValues", "StartAuto").unwrap_or(""));
            if st.iter().any(|x| *x != 0.0) {
                let k = if ef == "arma11" { 2 } else { na };
                s.autostart = st.into_iter().take(k).collect();
            }
        }
    }
    // linear transforms: each table is "transforms, 1, rows, 3, cells", the cells column by column
    // (one column per transform, `rows` cells each; blank cells are 0). The grid can have more rows
    // than the model has parameters; SuperMix's setup window then reads the columns with the
    // model's count instead of the grid's, which shifts every column after the first (the Primer's
    // suspend1, whose censored model has 4 thresholds but whose syntax file gets 3 per transform).
    // rustmix reads the grid as it was filled in.
    let ntr = gi("Transforms", "Number", 0).max(0) as usize;
    if ntr > 0 {
        let cells = |key: &str, n: usize| -> Vec<Vec<f64>> {
            let w: Vec<f64> = g("Transforms", key).unwrap_or("").split(',').map(|x| x.trim().parse::<f64>().unwrap_or(0.0)).collect();
            let rows = w.get(2).map(|r| *r as usize).unwrap_or(n).max(1);
            let c = if w.len() > 4 { &w[4..] } else { &[][..] };
            (0..ntr).map(|j| (0..n).map(|i| if i < rows { c.get(j * rows + i).copied().unwrap_or(0.0) } else { 0.0 }).collect()).collect()
        };
        let p = s.predictors.len();
        let q2 = s.l2random.len();
        let q3 = s.l3random.len();
        let nthr = if s.model == "ordinal" { s.categories.len().saturating_sub(1) + if s.censor.is_empty() { 0 } else { 1 } } else { 0 };
        let k = s.interactions.unwrap_or(0).max(0) as usize;
        let fx = cells("ExpVar", p);
        let c2 = cells("Random2", q2 * (q2 + 1) / 2);
        let c3 = cells("Random3", q3 * (q3 + 1) / 2);
        let th = cells("Thresholds", nthr);
        let fi = cells("Interactions", k * nthr.saturating_sub(1));
        for j in 0..ntr {
            s.transforms.push(Transform {
                name: g("Transforms", &format!("Name{}", j + 1)).map(|x| x.trim().to_string()).unwrap_or(format!("Transform{}", j + 1)),
                fix: fx[j].clone(),
                cov2: if q2 > 0 { c2[j].clone() } else { vec![] },
                cov3: if q3 > 0 && !s.level3id.is_empty() { c3[j].clone() } else { vec![] },
                thresh: if nthr > 0 { th[j].clone() } else { vec![] },
                fixbythresh: if k > 0 && nthr > 1 { fi[j].clone() } else { vec![] },
                ..Default::default()
            });
        }
    }
    s
}

/// Write a model-setup (.mum) file for `s`, with columns numbered in `data` (whose spreadsheet is
/// `datafile`), in SuperMix's INI layout.
pub fn write_mum(s: &Spec, data: &Dataset, datafile: &str) -> String {
    let idx = |v: &[String]| -> i64 { v.first().and_then(|n| data.names.iter().position(|x| x == n)).map(|i| i as i64 + 1).unwrap_or(-1) };
    let list = |v: &[String]| -> String { v.iter().filter(|n| n.as_str() != "intercept").filter_map(|n| data.names.iter().position(|x| x == n)).map(|i| (i + 1).to_string()).collect::<Vec<_>>().join(", ") };
    let model = s.model.as_str();
    let mt = if model == "ordinal" { "ordered" } else { model };
    let dvt = match model {
        "continuous" => 0,
        "ordinal" => 1,
        "nominal" => 2,
        "count" => 3,
        _ => 4,
    };
    let fm = match s.link.as_deref().unwrap_or("logistic") {
        "probit" => 0,
        "comp_log-log" | "cloglog" => 2,
        "log-log" | "loglog" => 3,
        _ => 1,
    };
    let om = match s.opt("method").unwrap_or("ADAP").to_uppercase().as_str() {
        "MAP" => 0,
        "NADAP" => 2,
        _ => 1,
    };
    let ptc = |t: Option<&str>| match t.unwrap_or("correlated") {
        "independent" => 1,
        "unidimensional" => 2,
        "user-defined" => 3,
        _ => 0,
    };
    let jf = |v: &[f64]| v.iter().map(|x| fmtnum(*x)).collect::<Vec<_>>().join(", ");
    let ef = ["ar1", "nsar1", "ma1", "arma11", "general"].iter().position(|x| Some(*x) == s.errorform.as_deref()).unwrap_or(0);
    let ac = match s.autocor.as_deref() {
        Some("fixed") => 1,
        Some("all") => 2,
        _ => 0,
    };
    let miss = s.dependent_miss.is_some() || s.global_miss.is_some();
    let sec = |o: &mut String, n: &str| {
        *o += &format!("[{n}]\r\n");
    };
    let mut lines: Vec<(String, String)> = Vec::new();
    macro_rules! kv {
        ($k:expr, $v:expr) => {
            lines.push(($k.to_string(), $v.to_string()))
        };
    }
    let mut out = String::new();
    sec(&mut out, "Main");
    kv!("Type", "Mixed Up Model Settings");
    kv!("DataFile", datafile);
    kv!("Version", "0.3");
    kv!("ModelType", mt);
    kv!("Region", "American");
    let flush = |out: &mut String, lines: &mut Vec<(String, String)>| {
        for (k, v) in lines.drain(..) {
            *out += &format!("{k}={v}\r\n");
        }
    };
    flush(&mut out, &mut lines);
    sec(&mut out, "Configuration");
    kv!("Title1", s.title1.clone().unwrap_or_default());
    kv!("Title2", s.title2.clone().unwrap_or_default());
    kv!("Level2ID", idx(&s.level2id));
    kv!("Level3ID", idx(&s.level3id));
    kv!("DepVarType", dvt);
    kv!("DepVar", idx(&s.dependent));
    kv!("DepVarCatNum", s.categories.len());
    kv!("DepVarCats", s.categories.iter().skip(1).map(|x| fmtnum(*x)).collect::<Vec<_>>().join(", "));
    kv!("WriteBayes", if s.opt("bayes").map(|b| b.to_lowercase().starts_with("cov")).unwrap_or(false) { 1 } else { 0 });
    kv!("ConvCritera", s.opt("converge").unwrap_or("0.0001"));
    kv!("EMiterations", s.opt("maxiter").unwrap_or("100"));
    kv!("RepVarTerms", 1);
    kv!("AutoCor", ac);
    kv!("ErrorForm", ef);
    kv!("AutoTerms", s.autoterms.unwrap_or(if ac > 0 { 1 } else { 0 }));
    kv!("OutputType", if s.opt("output") == Some("detailed") { 1 } else { 0 });
    kv!("UnitWeight", 0);
    kv!("WeightCol1", idx(&s.weight1));
    kv!("WeightCol2", idx(&s.weight2));
    kv!("WeightCol3", idx(&s.weight3));
    kv!("FuncModel", fm);
    kv!("OptMeth", om);
    kv!("NumQuad", s.opt("nquadpts").unwrap_or("10"));
    kv!("Quadrature", 0);
    kv!("Prior", 0);
    flush(&mut out, &mut lines);
    sec(&mut out, "Variables");
    let fx: Vec<String> = s.predictors.iter().filter(|p| p.as_str() != "intercept").cloned().collect();
    kv!("FixedNum", fx.len());
    kv!("FixedInt", if s.predictors.iter().any(|p| p == "intercept") || model == "ordinal" { 1 } else { 0 });
    kv!("Fixed", list(&fx));
    kv!("Random2Num", s.l2random.len());
    kv!("Rand2Int", if s.l2random.iter().any(|p| p == "intercept") { 1 } else { 0 });
    kv!("Random2", list(&s.l2random));
    kv!("Random3Num", s.l3random.len());
    kv!("Rand3Int", if s.l3random.iter().any(|p| p == "intercept") || s.l3random.is_empty() { 1 } else { 0 });
    kv!("Random3", list(&s.l3random));
    kv!("GenerateMeans", if s.meanstable.is_empty() { 0 } else { 1 });
    kv!("MeansCol", idx(&s.meanstable));
    kv!("TimeCol", idx(&s.timevar));
    kv!("GenerateCrossTab", if s.crosstab.is_empty() { 0 } else { 1 });
    kv!("CrossTabCol", idx(&s.crosstab));
    flush(&mut out, &mut lines);
    sec(&mut out, "StartingValues");
    let user = !s.fixstart.is_empty() || !s.cov2start.is_empty() || !s.cov3start.is_empty() || !s.thresholdstart.is_empty() || !s.errstart.is_empty();
    kv!("Starting", if user { 1 } else { 0 });
    kv!("ErrorVariance", s.errstart.first().map(|x| fmtnum(*x)).unwrap_or("1".into()));
    kv!("StartFixed", jf(&s.fixstart));
    kv!("StartCov2", jf(&s.cov2start));
    kv!("StartCov3", jf(&s.cov3start));
    kv!("StartThresh", jf(&s.thresholdstart));
    kv!("StartAuto", jf(&s.autostart));
    flush(&mut out, &mut lines);
    sec(&mut out, "MissingValues");
    kv!("Missing", if miss { 1 } else { 0 });
    kv!("DepVar", fmtnum(s.dependent_miss.or(s.global_miss).unwrap_or(-9.0)));
    kv!("Global", fmtnum(s.global_miss.unwrap_or(-9.0)));
    flush(&mut out, &mut lines);
    sec(&mut out, "Patterns");
    let ud = s.fixpattype.as_deref() == Some("user-defined");
    kv!("ExpVar", if ud { 1 } else { 0 });
    kv!("Random2", ptc(s.cov2pattype.as_deref()));
    kv!("Random3", ptc(s.cov3pattype.as_deref()));
    kv!("FixPat", jf(&s.fixpat));
    kv!("Cov2Pat", jf(&s.cov2pat));
    kv!("Cov3Pat", jf(&s.cov3pat));
    flush(&mut out, &mut lines);
    sec(&mut out, "Advanced");
    kv!("ExpVarIncInt", 0);
    kv!("ExpVarInter", s.interactions.unwrap_or(0));
    kv!("ExpVarExts", if s.interactions.is_some() { 1 } else { 0 });
    kv!("RightCensor", if s.censor.is_empty() { 0 } else { 1 });
    kv!("CensorCol", idx(&s.censor));
    kv!("ModelTerms", if s.opt("modelterms") == Some("add") { 1 } else { 0 });
    kv!("TimeOffset", if s.offset.is_empty() { 0 } else { 1 });
    kv!("OffsetCol", idx(&s.offset));
    kv!("DistModelCont", match s.distribution.as_deref() { Some("gam") => 1, Some("invg") => 2, _ => 0 });
    kv!("EstScaleCont", 0);
    kv!("RandomThresh2", if s.thrandom2 == Some(true) { 1 } else { 0 });
    kv!("RandomThresh3", if s.thrandom3 == Some(true) { 1 } else { 0 });
    kv!("RefCat", if s.opt("refcat") == Some("last") { 1 } else { 0 });
    kv!("DistModelCount", if s.distribution.as_deref() == Some("nbin") { 1 } else { 0 });
    kv!("EstScaleCount", match s.scale.as_deref() { Some("deviance") if model == "count" => 1, Some("pearson") if model == "count" => 2, _ => 0 });
    kv!("Dispersion", fmtnum(s.dispersion.unwrap_or(1.0)));
    kv!("DistModelBinary", if s.distribution.as_deref() == Some("bin") { 1 } else { 0 });
    kv!("EstScaleBinary", match s.scale.as_deref() { Some("deviance") if model == "binary" => 1, Some("pearson") if model == "binary" => 2, _ => 0 });
    kv!("NumTrials", idx(&s.ntrials));
    flush(&mut out, &mut lines);
    sec(&mut out, "Transforms");
    kv!("Number", s.transforms.len());
    if !s.transforms.is_empty() {
        let nt = s.transforms.len();
        for (j, t) in s.transforms.iter().enumerate() {
            kv!(&format!("Name{}", j + 1), t.name.clone());
        }
        let table = |get: &dyn Fn(&Transform) -> &Vec<f64>| -> (usize, String) {
            let rows = s.transforms.iter().map(|t| get(t).len()).max().unwrap_or(0).max(1);
            let mut c = vec![nt.to_string(), "1".into(), rows.to_string(), "3".into()];
            for t in &s.transforms {
                for i in 0..rows {
                    c.push(get(t).get(i).map(|v| if *v == 0.0 { String::new() } else { fmtnum(*v) }).unwrap_or_default());
                }
            }
            (rows * nt, c.join(", "))
        };
        for (key, get) in [("ExpVar", (|t: &Transform| &t.fix) as fn(&Transform) -> &Vec<f64>), ("Random2", |t: &Transform| &t.cov2), ("Random3", |t: &Transform| &t.cov3), ("Thresholds", |t: &Transform| &t.thresh), ("Interactions", |t: &Transform| &t.fixbythresh)] {
            let (n, v) = table(&get);
            kv!(&format!("Num{key}"), n);
            kv!(key, v);
        }
    }
    flush(&mut out, &mut lines);
    out
}
