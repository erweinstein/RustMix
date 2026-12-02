//! RustMix: SuperMix's mixed-effects models for continuous, binary, ordinal, nominal and count
//! outcomes, with SuperMix's workflow: open a spreadsheet, set the model up (Configuration,
//! Variables, Starting values, Patterns, Advanced), run it, read the output and save the setup,
//! syntax, data and results files. The interface is Rust (Dioxus, compiled to WebAssembly) and
//! every computation is done by `rustmix-core` in the browser.

use dioxus::prelude::*;
use rustmix_core::data::{self, fmtnum, Dataset};
use rustmix_core::fit::{self, Fit};
use rustmix_core::spec::{self, Spec};
use rustmix_core::{report, results};
use std::rc::Rc;

mod graphs;

const CSS: Asset = asset!("/assets/main.css");

/// SuperMix's own example files (SSI's public examples), built in
struct Example {
    group: &'static str,
    mum: &'static str,
    mum_text: &'static [u8],
    data: &'static str,
    data_bytes: &'static [u8],
}

macro_rules! ex {
    ($g:expr, $dir:expr, $mum:expr, $dat:expr) => {
        Example { group: $g, mum: $mum, mum_text: include_bytes!(concat!("../../examples/", $dir, "/", $mum)), data: $dat, data_bytes: include_bytes!(concat!("../../examples/", $dir, "/", $dat)) }
    };
}

const SCHIZ: &[u8] = include_bytes!("../../examples/manual/Ordinal/SCHIZX.ss3");
const REISBY: &[u8] = include_bytes!("../../examples/manual/Continuous/REISBY.ss3");
const TVSFP: &[u8] = include_bytes!("../../examples/manual/Continuous/TVSFP.ss3");
const TVSFPORS: &[u8] = include_bytes!("../../examples/manual/Binary/tvsfpors.ss3");
const ASPART: &[u8] = include_bytes!("../../examples/manual/Count/aspart.ss3");

fn examples() -> Vec<Example> {
    let e = |g, dir: &'static str, mum: &'static str, mt: &'static [u8], d: &'static str, db: &'static [u8]| {
        let _ = dir;
        Example { group: g, mum, mum_text: mt, data: d, data_bytes: db }
    };
    vec![
        e("Continuous", "manual/Continuous", "REISBY1.mum", include_bytes!("../../examples/manual/Continuous/REISBY1.mum"), "REISBY.ss3", REISBY),
        e("Continuous", "manual/Continuous", "REISBY2.mum", include_bytes!("../../examples/manual/Continuous/REISBY2.mum"), "REISBY.ss3", REISBY),
        e("Continuous", "manual/Continuous", "REISBY3.mum", include_bytes!("../../examples/manual/Continuous/REISBY3.mum"), "REISBY.ss3", REISBY),
        e("Continuous", "manual/Continuous", "REISBY4.mum", include_bytes!("../../examples/manual/Continuous/REISBY4.mum"), "REISBY.ss3", REISBY),
        e("Continuous", "manual/Continuous", "REISBY_AR2.mum", include_bytes!("../../examples/manual/Continuous/REISBY_AR2.mum"), "REISBY.ss3", REISBY),
        e("Continuous", "manual/Continuous", "TVSFP1.mum", include_bytes!("../../examples/manual/Continuous/TVSFP1.mum"), "TVSFP.ss3", TVSFP),
        e("Continuous", "manual/Continuous", "TVSFP3.mum", include_bytes!("../../examples/manual/Continuous/TVSFP3.mum"), "TVSFP.ss3", TVSFP),
        e("Continuous", "manual/Continuous", "TVSFP4.mum", include_bytes!("../../examples/manual/Continuous/TVSFP4.mum"), "TVSFP.ss3", TVSFP),
        e("Binary", "manual/Binary", "TVBC.mum", include_bytes!("../../examples/manual/Binary/TVBC.mum"), "tvsfpors.ss3", TVSFPORS),
        e("Binary", "manual/Binary", "TVBS.mum", include_bytes!("../../examples/manual/Binary/TVBS.mum"), "tvsfpors.ss3", TVSFPORS),
        e("Binary", "manual/Binary", "TVBCS.mum", include_bytes!("../../examples/manual/Binary/TVBCS.mum"), "tvsfpors.ss3", TVSFPORS),
        e("Ordinal", "manual/Ordinal", "SCHIZX1.mum", include_bytes!("../../examples/manual/Ordinal/SCHIZX1.mum"), "SCHIZX.ss3", SCHIZ),
        e("Ordinal", "manual/Ordinal", "SCHIZX2.mum", include_bytes!("../../examples/manual/Ordinal/SCHIZX2.mum"), "SCHIZX.ss3", SCHIZ),
        e("Ordinal", "manual/Ordinal", "TVOS.mum", include_bytes!("../../examples/manual/Ordinal/TVOS.mum"), "tvsfpors.ss3", TVSFPORS),
        ex!("Nominal", "primer/Nominal", "sdhouse.mum", "SDHOUSE.ss3"),
        e("Count", "manual/Count", "aspart1.mum", include_bytes!("../../examples/manual/Count/aspart1.mum"), "aspart.ss3", ASPART),
        e("Count", "manual/Count", "aspart2.mum", include_bytes!("../../examples/manual/Count/aspart2.mum"), "aspart.ss3", ASPART),
        ex!("Count", "manual/Count", "nesarc_poi2.mum", "nesarc_poi.ss3"),
        ex!("Introduction", "manual/Introduction", "VONESH.MUM", "vonesh.ss3"),
    ]
}

fn main() {
    dioxus::launch(App);
}

// ---------------------------------------------------------------------------------------------
// state

#[derive(Clone, Copy, PartialEq)]
struct S {
    data: Signal<Option<Rc<Dataset>>>,
    dname: Signal<String>,
    spec: Signal<Spec>,
    stem: Signal<String>,
    fit: Signal<Option<Rc<Fit>>>,
    out: Signal<String>,
    files: Signal<Vec<(String, String)>>,
    shown_file: Signal<usize>,
    view: Signal<u8>,
    tab: Signal<u8>,
    page: Signal<usize>,
    status: Signal<String>,
    busy: Signal<bool>,
    dialog: Signal<u8>,
    pending: Signal<Option<Spec>>,
    graph: Signal<graphs::G>,
}

const MODELS: [(&str, &str); 5] = [("continuous", "Continuous"), ("binary", "Binary"), ("ordinal", "Ordinal"), ("nominal", "Nominal"), ("count", "Count")];
const TABS: [&str; 6] = ["Configuration", "Variables", "Starting Values", "Patterns", "Advanced", "Linear Transforms"];
const ROWS: usize = 100;

fn say(mut s: S, m: impl Into<String>) {
    s.status.set(m.into());
}

/// a fresh model setup for a data set: continuous, SuperMix's defaults
fn new_spec(d: &Dataset) -> Spec {
    let mut sp = Spec { model: "continuous".into(), ..Default::default() };
    for (k, v) in [("output", "standard"), ("converge", "0.0001"), ("maxiter", "100"), ("bayes", "No")] {
        sp.set_opt(k, v);
    }
    sp.varnames = d.names.clone();
    sp.varnames.push("intercept".into());
    sp.predictors = vec!["intercept".into()];
    sp.l2random = vec!["intercept".into()];
    sp.fixpattype = Some("free".into());
    sp.cov2pattype = Some("correlated".into());
    sp
}

/// the settings that follow from the model type and the data (as SuperMix's setup window fills
/// them in when it writes the syntax file)
fn normalize(sp: &mut Spec, d: &Dataset, stem: &str) {
    let m = sp.model.clone();
    sp.varnames = d.names.clone();
    if !sp.varnames.iter().any(|v| v.eq_ignore_ascii_case("intercept")) {
        sp.varnames.push("intercept".into());
    }
    sp.datafile = format!("{stem}.dat");
    let mut opts: Vec<(String, String)> = Vec::new();
    let get = |k: &str, dflt: &str| sp.opt(k).unwrap_or(dflt).to_string();
    opts.push(("output".into(), get("output", "standard")));
    opts.push(("converge".into(), get("converge", "0.0001")));
    opts.push(("maxiter".into(), get("maxiter", "100")));
    opts.push(("bayes".into(), get("bayes", "No")));
    if m == "ordinal" {
        opts.push(("modelterms".into(), get("modelterms", "subtract")));
    }
    if m != "continuous" {
        opts.push(("method".into(), get("method", "ADAP")));
        opts.push(("nquadpts".into(), get("nquadpts", "10")));
    }
    if m == "nominal" {
        opts.push(("refcat".into(), get("refcat", "first")));
    }
    sp.options = opts;
    match m.as_str() {
        "continuous" => {
            sp.link = Some("identity".into());
            sp.distribution = Some("nor".into());
            if sp.l1random.is_empty() {
                sp.l1random = vec!["intercept".into()];
            }
            sp.scale = None;
            sp.dispersion = None;
        }
        "count" => {
            sp.link = Some("log".into());
            let nb = sp.distribution.as_deref() == Some("nbin");
            sp.distribution = Some(if nb { "nbin" } else { "Poi" }.into());
            if nb {
                sp.dispersion = Some(sp.dispersion.unwrap_or(1.0));
                sp.scale = None;
            } else {
                sp.dispersion = None;
                sp.scale = Some(sp.scale.clone().unwrap_or_else(|| "none".into()));
            }
            sp.l1random.clear();
        }
        "nominal" => {
            sp.link = Some("logistic".into());
            sp.distribution = None;
            sp.l1random.clear();
        }
        _ => {
            if !matches!(sp.link.as_deref(), Some("probit" | "logistic" | "comp_log-log" | "log-log")) {
                sp.link = Some("logistic".into());
            }
            if m == "binary" {
                let bin = sp.distribution.as_deref() == Some("bin");
                sp.distribution = Some(if bin { "bin" } else { "ber" }.into());
                if !bin {
                    sp.ntrials.clear();
                    sp.scale = None;
                } else {
                    sp.scale = Some(sp.scale.clone().unwrap_or_else(|| "none".into()));
                }
            } else {
                sp.distribution = None;
            }
            sp.l1random.clear();
        }
    }
    if m != "continuous" {
        sp.autocor = None;
        sp.errorform = None;
        sp.timevar.clear();
        sp.autostart.clear();
        sp.errstart.clear();
    }
    if m == "ordinal" {
        sp.predictors.retain(|p| !p.eq_ignore_ascii_case("intercept"));
        sp.thrandom2 = Some(sp.thrandom2.unwrap_or(false));
    } else {
        sp.thrandom2 = None;
        sp.thrandom3 = None;
        sp.censor.clear();
        sp.interactions = None;
        sp.thresholdstart.clear();
    }
    if m != "count" {
        sp.offset.clear();
    }
    if ["binary", "ordinal", "nominal"].contains(&m.as_str()) {
        if let Some(y) = sp.dependent.first().and_then(|n| d.col(n)) {
            let (dm, gm) = (sp.dependent_miss, sp.global_miss);
            let mut c: Vec<f64> = y.iter().copied().filter(|x| !x.is_nan() && Some(*x) != dm && Some(*x) != gm).collect();
            c.sort_by(|a, b| a.partial_cmp(b).unwrap());
            c.dedup();
            sp.categories = c;
        }
    } else {
        sp.categories.clear();
        sp.crosstab.clear();
    }
    if sp.level3id.is_empty() {
        sp.l3random.clear();
        sp.cov3pattype = None;
        sp.weight3.clear();
    } else if sp.cov3pattype.is_none() {
        sp.cov3pattype = Some("correlated".into());
    }
    if sp.fixpattype.is_none() {
        sp.fixpattype = Some("free".into());
    }
    // keep the variables in the spreadsheet's order, the intercept first
    let order = |v: &mut Vec<String>| {
        let pos = |n: &String| if n.eq_ignore_ascii_case("intercept") { -1 } else { d.names.iter().position(|x| x == n).map(|p| p as i64).unwrap_or(i64::MAX) };
        v.sort_by_key(pos);
        v.dedup();
    };
    order(&mut sp.predictors);
    order(&mut sp.l2random);
    order(&mut sp.l3random);
}

fn reset_results(mut s: S) {
    s.fit.set(None);
    s.out.set(String::new());
    s.files.set(Vec::new());
}

fn load_data(mut s: S, name: &str, d: Dataset) {
    let n = d.nrow();
    let k = d.names.len();
    s.spec.set(new_spec(&d));
    s.data.set(Some(Rc::new(d)));
    s.dname.set(name.to_string());
    s.stem.set(stem_of(name));
    s.page.set(0);
    s.view.set(0);
    reset_results(s);
    say(s, format!("{name}: {n} records, {k} variables. Model \u{2192} Setup to describe a model."));
}

fn stem_of(name: &str) -> String {
    let base = name.rsplit(['\\', '/']).next().unwrap_or(name);
    match base.rfind('.') {
        Some(i) => base[..i].to_string(),
        None => base.to_string(),
    }
}

fn open_example(mut s: S, i: usize) {
    let ex = &examples()[i];
    match data::read_any(ex.data, ex.data_bytes) {
        Ok(d) => {
            let txt = String::from_utf8_lossy(ex.mum_text).to_string();
            let stem = stem_of(ex.mum);
            let sp = spec::read_mum(&txt, &d, &stem);
            load_data(s, ex.data, d);
            s.spec.set(sp);
            s.stem.set(stem.clone());
            s.view.set(1);
            s.tab.set(0);
            say(s, format!("Opened SuperMix's example {} with its spreadsheet {}. Run \u{2192} Run the model.", ex.mum, ex.data));
        }
        Err(e) => say(s, format!("Couldn't read {}: {e}", ex.data)),
    }
}

/// files chosen together: a spreadsheet or data file, a model setup (.mum), a syntax file (.inp)
/// with its .dat
fn open_files(mut s: S, files: Vec<(String, Vec<u8>)>) {
    let lower = |n: &str| n.to_lowercase();
    let mum = files.iter().find(|(n, _)| lower(n).ends_with(".mum"));
    let inp = files.iter().find(|(n, _)| lower(n).ends_with(".inp"));
    let text = |b: &[u8]| String::from_utf8_lossy(b).to_string();
    if let Some((mn, mb)) = mum {
        let t = text(mb);
        let want = stem_of(&spec::mum_datafile(&t)).to_lowercase();
        let dfile = files.iter().find(|(n, _)| !lower(n).ends_with(".mum") && !lower(n).ends_with(".inp") && (stem_of(n).to_lowercase() == want || lower(n).ends_with(".ss3")));
        let d = match dfile {
            Some((dn, db)) => match data::read_any(dn, db) {
                Ok(d) => {
                    load_data(s, dn, d.clone());
                    Rc::new(d)
                }
                Err(e) => return say(s, format!("Couldn't read {dn}: {e}")),
            },
            None => match s.data.read().clone() {
                Some(d) => d,
                None => return say(s, format!("{mn} uses the spreadsheet {}: open it together with the .mum file (select both).", spec::mum_datafile(&t))),
            },
        };
        let stem = stem_of(mn);
        s.spec.set(spec::read_mum(&t, &d, &stem));
        s.stem.set(stem);
        s.view.set(1);
        reset_results(s);
        return say(s, format!("Opened the model setup {mn}."));
    }
    if let Some((iname, ib)) = inp {
        let sp = spec::read_inp(&text(ib));
        let want = stem_of(&sp.datafile).to_lowercase();
        let dat = files.iter().find(|(n, _)| !lower(n).ends_with(".inp") && stem_of(n).to_lowercase() == want).or_else(|| files.iter().find(|(n, _)| lower(n).ends_with(".dat")));
        match dat {
            Some((dn, db)) => match data::read_dat(&text(db), &sp.varnames) {
                Ok(d) => {
                    load_data(s, dn, d);
                    s.spec.set(sp);
                    s.stem.set(stem_of(iname));
                    s.view.set(1);
                    say(s, format!("Opened the syntax file {iname} with its data {dn}."));
                }
                Err(e) => say(s, format!("Couldn't read {dn}: {e}")),
            },
            None => {
                s.pending.set(Some(sp.clone()));
                s.stem.set(stem_of(iname));
                say(s, format!("{iname} reads its data from {}: open that file now (File \u{2192} Open).", sp.datafile));
            }
        }
        return;
    }
    if let Some((dn, db)) = files.first() {
        // a .dat file after a syntax file
        let pend = s.pending.read().clone();
        if let (Some(sp), true) = (pend, lower(dn).ends_with(".dat")) {
            match data::read_dat(&text(db), &sp.varnames) {
                Ok(d) => {
                    let stem = s.stem.read().clone();
                    load_data(s, dn, d);
                    s.spec.set(sp);
                    s.stem.set(stem);
                    s.pending.set(None);
                    s.view.set(1);
                    say(s, format!("Read {dn} with the syntax file's variable names."));
                }
                Err(e) => say(s, format!("Couldn't read {dn}: {e}")),
            }
            return;
        }
        match data::read_any(dn, db) {
            Ok(d) if !d.names.is_empty() => load_data(s, dn, d),
            Ok(_) => say(s, format!("{dn} has no variables.")),
            Err(e) => say(s, format!("Couldn't read {dn}: {e}")),
        }
    }
}

// ---------------------------------------------------------------------------------------------
// downloads

fn download_bytes(name: &str, mime: &str, b: &[u8]) {
    use base64::Engine;
    let b64 = base64::engine::general_purpose::STANDARD.encode(b);
    let js = format!(
        "const s = atob({b}); const u = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) u[i] = s.charCodeAt(i); const bl = new Blob([u], {{type: {m}}}); const a = document.createElement('a'); a.href = URL.createObjectURL(bl); a.download = {n}; document.body.appendChild(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 2000);",
        b = js_str(&b64),
        m = js_str(mime),
        n = js_str(name)
    );
    let _ = document::eval(&js);
}
fn js_str(s: &str) -> String {
    let mut o = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => o += "\\\"",
            '\\' => o += "\\\\",
            '\n' => o += "\\n",
            '\r' => o += "\\r",
            c if (c as u32) < 0x20 => o += &format!("\\u{:04x}", c as u32),
            c => o.push(c),
        }
    }
    o + "\""
}

fn prepared(s: S) -> Option<(Spec, Rc<Dataset>, String)> {
    let d = s.data.read().clone()?;
    let stem = s.stem.read().clone();
    let mut sp = s.spec.read().clone();
    normalize(&mut sp, &d, &stem);
    Some((sp, d, stem))
}

fn save_mum(s: S) {
    if let Some((sp, d, stem)) = prepared(s) {
        let dn = s.dname.read().clone();
        let dn = if dn.to_lowercase().ends_with(".ss3") { dn } else { format!("{}.ss3", stem_of(&dn)) };
        download_bytes(&format!("{stem}.mum"), "text/plain", spec::write_mum(&sp, &d, &dn).as_bytes());
        say(s, format!("Saved {stem}.mum (it names the spreadsheet {dn}; keep them in the same folder)."));
    }
}
fn save_inp(s: S) {
    if let Some((sp, _, stem)) = prepared(s) {
        download_bytes(&format!("{stem}.inp"), "text/plain", spec::write_inp(&sp).as_bytes());
    }
}
fn save_dat(s: S) {
    if let Some((sp, d, stem)) = prepared(s) {
        let miss = sp.global_miss.or(sp.dependent_miss).unwrap_or(-9.0);
        download_bytes(&format!("{stem}.dat"), "text/plain", data::write_dat(&d, &sp.varnames, miss).as_bytes());
    }
}
fn save_ss3(s: S) {
    if let Some(d) = s.data.read().clone() {
        let n = format!("{}.ss3", stem_of(&s.dname.read()));
        download_bytes(&n, "application/octet-stream", &data::write_ss3(&d));
    }
}

// ---------------------------------------------------------------------------------------------
// running

fn check_spec(sp: &Spec, d: &Dataset) -> Result<(), String> {
    if sp.dependent.is_empty() {
        return Err("Choose the dependent variable (Configuration).".into());
    }
    if sp.level2id.is_empty() {
        return Err("Choose the level-2 ID (Configuration).".into());
    }
    if sp.predictors.is_empty() && sp.model != "ordinal" {
        return Err("Choose at least one fixed effect, or the intercept (Variables).".into());
    }
    if ["binary", "ordinal", "nominal"].contains(&sp.model.as_str()) && sp.categories.len() < 2 {
        return Err("The dependent variable needs at least two categories.".into());
    }
    if sp.model == "binary" && sp.categories.len() > 2 && sp.ntrials.is_empty() {
        return Err(format!("A binary outcome has two values; {} has {}. Choose Ordinal or Nominal.", sp.dependent[0], sp.categories.len()));
    }
    if sp.model == "count" && sp.dependent.first().and_then(|n| d.col(n)).map(|y| y.iter().any(|v| !v.is_nan() && *v < 0.0 && Some(*v) != sp.dependent_miss && Some(*v) != sp.global_miss)).unwrap_or(false) {
        return Err("A count outcome can't be negative.".into());
    }
    if sp.autocor.as_deref().map(|a| a != "none").unwrap_or(false) && sp.timevar.is_empty() {
        return Err("Autocorrelated errors need the time variable (Advanced).".into());
    }
    Ok(())
}

fn run_model(mut s: S) {
    let Some((sp, d, stem)) = prepared(s) else { return say(s, "Open a spreadsheet first (File menu).") };
    if let Err(e) = check_spec(&sp, &d) {
        return say(s, e);
    }
    s.spec.set(sp.clone());
    s.busy.set(true);
    say(s, "Fitting the model\u{2026} (this tab is busy until it's done)");
    spawn(async move {
        // let the page show the message before the computation takes the thread
        let when = document::eval("await new Promise(r => setTimeout(r, 40)); return new Date().toLocaleString();").await.ok().and_then(|v| v.as_str().map(|x| x.to_string())).unwrap_or_default();
        let t0 = document::eval("return performance.now();").await.ok().and_then(|v| v.as_f64()).unwrap_or(0.0);
        match fit::fit(&sp, &d, 1) {
            Ok(f) => {
                let t1 = document::eval("return performance.now();").await.ok().and_then(|v| v.as_f64()).unwrap_or(0.0);
                let mut out = report::report(&f, &stem, &when);
                out += &history_text(&f);
                s.files.set(results::results_files(&f, &stem));
                s.shown_file.set(0);
                s.out.set(out);
                let dev = f.deviance();
                let it = f.iter;
                s.fit.set(Some(Rc::new(f)));
                s.view.set(2);
                say(s, format!("Done in {:.1} s: -2lnL = {dev:.5} after {it} iterations.", (t1 - t0) / 1000.0));
            }
            Err(e) => say(s, format!("The model couldn't be fitted: {e}")),
        }
        s.busy.set(false);
    });
}

fn history_text(f: &Fit) -> String {
    if f.history.is_empty() {
        return String::new();
    }
    let mut o = String::from("\n\n Iteration history\n -----------------\n   Iter       -2lnL before        -2lnL after    |gradient|  step halvings\n");
    for h in &f.history {
        o += &format!("  {:5}{:19.5}{:19.5}{:14.3e}{:15}\n", h[3] as usize, 2.0 * h[0], 2.0 * h[1], h[2], h[4] as usize);
    }
    for w in &f.warnings {
        o += &format!("\n Note: {w}\n");
    }
    o
}

// ---------------------------------------------------------------------------------------------
// the interface

const A11Y_JS: &str = r#"
document.documentElement.lang = 'en';
if (!window.__rmA11y) {
  window.__rmA11y = true;
  document.addEventListener('keydown', e => {
    if (e.key !== 'Escape') return;
    const b = [...document.querySelectorAll('.dialog button')].find(b => /^(Close)$/.test(b.textContent.trim()));
    if (b) { b.click(); return; }
    if (document.activeElement && document.activeElement.closest('.menubar')) document.activeElement.blur();
  });
}
"#;

fn opt_str(v: &[String]) -> String {
    v.first().cloned().unwrap_or_default()
}

#[component]
fn App() -> Element {
    let mut s = S {
        data: use_signal(|| None),
        dname: use_signal(String::new),
        spec: use_signal(Spec::default),
        stem: use_signal(|| "model".to_string()),
        fit: use_signal(|| None),
        out: use_signal(String::new),
        files: use_signal(Vec::new),
        shown_file: use_signal(|| 0),
        view: use_signal(|| 0),
        tab: use_signal(|| 0),
        page: use_signal(|| 0),
        status: use_signal(|| "Open a data file (SuperMix .ss3, Excel .xlsx or .xls, OpenDocument .ods, SPSS .sav, Stata .dta, or .csv, .txt, .dat), a model setup (.mum) with its data, or one of SuperMix's examples (File menu).".to_string()),
        busy: use_signal(|| false),
        dialog: use_signal(|| 0),
        pending: use_signal(|| None),
        graph: use_signal(graphs::G::default),
    };
    use_effect(|| {
        let _ = document::eval(A11Y_JS);
    });
    let mut menu_off = use_signal(|| false);
    let close_menus = move |_| {
        menu_off.set(true);
        let _ = document::eval("document.activeElement && document.activeElement.blur()");
    };
    let open_file = move |e: FormEvent| {
        let files = e.files();
        spawn(async move {
            let mut got = Vec::new();
            for fd in files {
                let name = fd.name();
                match fd.read_bytes().await {
                    Ok(b) => got.push((name, b.to_vec())),
                    Err(err) => say(s, format!("Couldn't read {name}: {err}")),
                }
            }
            open_files(s, got);
            let _ = document::eval("document.getElementById('openfile').value = ''");
        });
    };
    let have_data = s.data.read().is_some();
    let have_fit = s.fit.read().is_some();
    let busy = *s.busy.read();
    let view = *s.view.read();
    let exs = examples();
    let groups: Vec<&str> = {
        let mut g: Vec<&str> = exs.iter().map(|e| e.group).collect();
        g.dedup();
        g
    };
    let stem = s.stem.read().clone();
    let dname = s.dname.read().clone();
    rsx! {
        document::Link { rel: "stylesheet", href: CSS }
        document::Title { "RustMix" }
        div { class: "window",
            header { class: if menu_off() { "menubar closed" } else { "menubar" },
                onmouseleave: move |_| menu_off.set(false),
                onmouseenter: move |_| menu_off.set(false),
                onfocusin: move |_| menu_off.set(false),
                h1 { class: "sr-only", "RustMix" }
                span { class: "brand", span { class: "mark", "aria-hidden": "true" } "RustMix" }
                nav { class: "menus", role: "menubar", "aria-label": "Menus",
                    div { class: "menu", role: "none",
                        span { class: "menu-title", role: "menuitem", tabindex: "0", "aria-haspopup": "menu", "File" }
                        div { class: "menu-items", role: "menu", onclick: close_menus,
                            button { role: "menuitem", onclick: move |_| { let _ = document::eval("document.getElementById('openfile').click()"); }, "Open\u{2026} (spreadsheet, .mum or .inp with their data)" }
                            hr {}
                            button { role: "menuitem", disabled: !have_data, onclick: move |_| save_mum(s), "Save model setup (.mum)" }
                            button { role: "menuitem", disabled: !have_data, onclick: move |_| save_inp(s), "Save syntax file (.inp)" }
                            button { role: "menuitem", disabled: !have_data, onclick: move |_| save_dat(s), "Save data for the syntax file (.dat)" }
                            button { role: "menuitem", disabled: !have_data, onclick: move |_| save_ss3(s), "Save spreadsheet (.ss3)" }
                            hr {}
                            button { role: "menuitem", disabled: !have_fit, onclick: move |_| { let o = s.out.read().clone(); download_bytes(&format!("{}.out", s.stem.read()), "text/plain", o.replace('\n', "\r\n").as_bytes()); }, "Save output (.out)" }
                            button { role: "menuitem", disabled: !have_fit, onclick: move |_| { for (n, t) in s.files.read().iter() { download_bytes(n, "text/plain", t.as_bytes()); } }, "Save results files (.est, .ba2, .acm\u{2026})" }
                        }
                    }
                    div { class: "menu", role: "none",
                        span { class: "menu-title", role: "menuitem", tabindex: "0", "aria-haspopup": "menu", "Examples" }
                        div { class: "menu-items", role: "menu", onclick: close_menus,
                            for g in groups {
                                for (i , e) in exs.iter().enumerate().filter(|(_, e)| e.group == g) {
                                    button { role: "menuitem", onclick: move |_| open_example(s, i), "{e.group}: {e.mum} ({e.data})" }
                                }
                            }
                        }
                    }
                    div { class: "menu", role: "none",
                        span { class: "menu-title", role: "menuitem", tabindex: "0", "aria-haspopup": "menu", "Model" }
                        div { class: "menu-items", role: "menu", onclick: close_menus,
                            button { role: "menuitem", disabled: !have_data, onclick: move |_| s.view.set(1), "Setup" }
                            button { role: "menuitem", disabled: !have_data, onclick: move |_| { if let Some(d) = s.data.read().clone() { s.spec.set(new_spec(&d)); s.stem.set(stem_of(&s.dname.read())); reset_results(s); s.view.set(1); s.tab.set(0); } }, "New model setup" }
                        }
                    }
                    div { class: "menu", role: "none",
                        span { class: "menu-title", role: "menuitem", tabindex: "0", "aria-haspopup": "menu", "Run" }
                        div { class: "menu-items", role: "menu", onclick: close_menus,
                            button { role: "menuitem", disabled: !have_data || busy, onclick: move |_| run_model(s), "Run the model" }
                        }
                    }
                    div { class: "menu", role: "none",
                        span { class: "menu-title", role: "menuitem", tabindex: "0", "aria-haspopup": "menu", "Graphs" }
                        div { class: "menu-items", role: "menu", onclick: close_menus,
                            button { role: "menuitem", disabled: !have_data, onclick: move |_| open_graph(s, 0), "Exploratory (trends)" }
                            button { role: "menuitem", disabled: !have_data, onclick: move |_| open_graph(s, 1), "Univariate (bar, pie, histogram)" }
                            button { role: "menuitem", disabled: !have_data, onclick: move |_| open_graph(s, 2), "Bivariate (scatter, line, box plots)" }
                            button { role: "menuitem", disabled: !have_data, onclick: move |_| open_graph(s, 3), "Multivariate (scatter-plot matrix)" }
                            hr {}
                            button { role: "menuitem", disabled: !have_fit, onclick: move |_| open_graph(s, 4), "Model equations" }
                            button { role: "menuitem", disabled: !have_fit, onclick: move |_| open_graph(s, 5), "Residuals" }
                            button { role: "menuitem", disabled: !have_fit, onclick: move |_| open_graph(s, 6), "Confidence intervals of the EB estimates" }
                        }
                    }
                    div { class: "menu", role: "none",
                        span { class: "menu-title", role: "menuitem", tabindex: "0", "aria-haspopup": "menu", "Help" }
                        div { class: "menu-items", role: "menu", onclick: close_menus,
                            button { role: "menuitem", onclick: move |_| s.dialog.set(1), "How RustMix differs from SuperMix" }
                            button { role: "menuitem", onclick: move |_| s.dialog.set(2), "About RustMix" }
                        }
                    }
                }
                div { class: "spacer" }
                if busy { span { class: "busy method", "Fitting\u{2026}" } }
                button { class: "run", disabled: !have_data || busy, onclick: move |_| run_model(s), "Run" }
            }
            input { id: "openfile", r#type: "file", multiple: true, accept: ".ss3,.csv,.txt,.dat,.mum,.inp,.xlsx,.xlsm,.xls,.ods,.sav,.zsav,.dta", style: "display:none", onchange: open_file }
            main { class: "panes rm",
                nav { class: "pane side", "aria-label": "Windows",
                    h2 { "Windows" }
                    ul { class: "docs",
                        li { class: if view == 0 { "on" } else { "" },
                            button { disabled: !have_data, onclick: move |_| s.view.set(0), "Data sheet" small { if have_data { "{dname}" } else { "no data" } } } }
                        li { class: if view == 1 { "on" } else { "" },
                            button { disabled: !have_data, onclick: move |_| s.view.set(1), "Model setup" small { "{stem}.mum" } } }
                        li { class: if view == 2 { "on" } else { "" },
                            button { disabled: !have_fit, onclick: move |_| s.view.set(2), "Output" small { "{stem}.out" } } }
                        li { class: if view == 3 { "on" } else { "" },
                            button { disabled: !have_fit, onclick: move |_| s.view.set(3), "Results files" small { "{s.files.read().len()} files" } } }
                        li { class: if view == 4 { "on" } else { "" },
                            button { disabled: !have_data, onclick: move |_| s.view.set(4), "Graph" small { "Graphs menu" } } }
                    }
                    if have_data {
                        div { class: "btns",
                            button { class: "act primary", disabled: busy, onclick: move |_| run_model(s), "Run the model" }
                        }
                    }
                }
                section { class: "pane main", "aria-label": "Window",
                    match view {
                        0 => rsx! { DataSheet { s } },
                        1 => rsx! { Setup { s } },
                        2 => rsx! { Output { s } },
                        3 => rsx! { Files { s } },
                        _ => rsx! { Graphs { s } },
                    }
                }
            }
            footer { class: "statusbar",
                span { role: "status", "{s.status}" }
                span { if let Some(d) = s.data.read().as_ref() { "{d.nrow()} records \u{b7} {d.names.len()} variables" } }
            }
            if *s.dialog.read() > 0 {
                div { class: "modal-back", onclick: move |_| s.dialog.set(0),
                    div { class: "dialog wide", role: "dialog", "aria-modal": "true", onclick: move |e| e.stop_propagation(),
                        if *s.dialog.read() == 1 { Differences {} } else { About {} }
                        div { class: "buttons", button { class: "primary", onclick: move |_| s.dialog.set(0), "Close" } }
                    }
                }
            }
        }
    }
}

fn col_letters(mut k: usize) -> String {
    let mut s = String::new();
    loop {
        s.insert(0, (b'A' + (k % 26) as u8) as char);
        if k < 26 {
            break;
        }
        k = k / 26 - 1;
    }
    s
}

#[component]
fn DataSheet(s: S) -> Element {
    let mut s = s;
    let Some(d) = s.data.read().clone() else {
        return rsx! {
            div { class: "prose",
                h2 { "Start" }
                p { "Open a spreadsheet (File \u{2192} Open): SuperMix's .ss3 spreadsheets, or comma-, tab- or space-separated text with the variable names in the first row. Open a model setup (.mum) together with its spreadsheet, or a syntax file (.inp) together with its .dat file, by selecting both files." }
                p { "Or open one of SuperMix's example models from the Examples menu." }
            }
        };
    };
    let n = d.nrow();
    let pages = n.div_ceil(ROWS).max(1);
    let page = (*s.page.read()).min(pages - 1);
    let (a, b) = (page * ROWS, ((page + 1) * ROWS).min(n));
    rsx! {
        div { class: "pager",
            button { disabled: page == 0, onclick: move |_| s.page.set(0), "\u{23ee}" }
            button { disabled: page == 0, onclick: move |_| s.page.set(page.saturating_sub(1)), "Previous" }
            span { "Records {a + 1}\u{2013}{b} of {n}" }
            button { disabled: page + 1 >= pages, onclick: move |_| s.page.set(page + 1), "Next" }
            button { disabled: page + 1 >= pages, onclick: move |_| s.page.set(pages - 1), "\u{23ed}" }
        }
        table { class: "sheet",
            thead { tr {
                th { class: "rn", "" }
                for (k , nm) in d.names.iter().enumerate() { th { span { class: "letter", "{col_letters(k)}" } "{nm}" } }
            } }
            tbody {
                for i in a..b {
                    tr {
                        td { class: "rn", "{i + 1}" }
                        for k in 0..d.names.len() {
                            td { {cell(&d, k, i)} }
                        }
                    }
                }
            }
        }
    }
}

fn cell(d: &Dataset, k: usize, i: usize) -> String {
    if let Some(Some(t)) = d.text.get(k) {
        if let Some(v) = t.get(i) {
            if !v.is_empty() {
                return v.clone();
            }
        }
    }
    let v = d.cols[k][i];
    if v.is_nan() {
        String::new()
    } else {
        fmtnum(v)
    }
}

/// a drop-down of the spreadsheet's variables (with "none")
#[component]
fn VarSelect(s: S, label: String, value: String, field: u8) -> Element {
    let mut s = s;
    let names = s.data.read().as_ref().map(|d| d.names.clone()).unwrap_or_default();
    rsx! {
        label { class: "k", "{label}" }
        select { "aria-label": "{label}",
            onchange: move |e| {
                let v = e.value();
                let v: Vec<String> = if v.is_empty() { vec![] } else { vec![v] };
                let mut sp = s.spec.write();
                match field {
                    0 => sp.level2id = v,
                    1 => sp.level3id = v,
                    2 => sp.dependent = v,
                    3 => sp.weight1 = v,
                    4 => sp.weight2 = v,
                    5 => sp.weight3 = v,
                    6 => sp.offset = v,
                    7 => sp.ntrials = v,
                    8 => sp.censor = v,
                    9 => sp.timevar = v,
                    10 => sp.crosstab = v,
                    _ => sp.meanstable = v,
                }
                drop(sp);
                if let Some(d) = s.data.read().clone() { let st = s.stem.read().clone(); normalize(&mut s.spec.write(), &d, &st); }
                reset_results(s);
            },
            option { value: "", selected: value.is_empty(), "(none)" }
            for nm in names { option { value: "{nm}", selected: nm == value, "{nm}" } }
        }
    }
}

fn parse_list(t: &str) -> Vec<f64> {
    t.split([',', ' ', ';', '\t']).filter(|w| !w.trim().is_empty()).filter_map(|w| w.trim().parse().ok()).collect()
}
fn show_list(v: &[f64]) -> String {
    v.iter().map(|x| fmtnum(*x)).collect::<Vec<_>>().join(", ")
}

#[component]
fn Setup(s: S) -> Element {
    let mut s = s;
    let Some(d) = s.data.read().clone() else { return rsx! {} };
    let sp = s.spec.read().clone();
    let tab = *s.tab.read();
    let m = sp.model.clone();
    let cat = ["binary", "ordinal", "nominal", "count"].contains(&m.as_str());
    let three = !sp.level3id.is_empty();
    let mut set = move |f: Box<dyn FnOnce(&mut Spec)>| {
        f(&mut s.spec.write());
        if let Some(d) = s.data.read().clone() {
            let st = s.stem.read().clone();
            normalize(&mut s.spec.write(), &d, &st);
        }
        reset_results(s);
    };
    let o = |k: &str, d: &str| sp.opt(k).unwrap_or(d).to_string();
    rsx! {
        h2 { "Model setup \u{2014} {s.stem}.mum (spreadsheet {s.dname})" }
        div { class: "tabs", role: "tablist",
            for (k , t) in TABS.iter().enumerate() {
                button { class: if tab == k as u8 { "tab on" } else { "tab" }, role: "tab", "aria-selected": "{tab == k as u8}", onclick: move |_| s.tab.set(k as u8), "{t}" }
            }
        }
        match tab {
            0 => rsx! {
                div { class: "form",
                    label { class: "k", "Model name (file names)" }
                    input { r#type: "text", value: "{s.stem}", oninput: move |e| s.stem.set(e.value().trim().replace([' ', '/', '\\'], "_")) }
                    label { class: "k", "Title 1" }
                    input { r#type: "text", value: "{sp.title1.clone().unwrap_or_default()}", oninput: move |e| { let v = e.value(); s.spec.write().title1 = Some(v); } }
                    label { class: "k", "Title 2" }
                    input { r#type: "text", value: "{sp.title2.clone().unwrap_or_default()}", oninput: move |e| { let v = e.value(); s.spec.write().title2 = Some(v); } }
                    div { class: "sub", "Levels" }
                    VarSelect { s, label: "Level-2 ID".to_string(), value: opt_str(&sp.level2id), field: 0 }
                    VarSelect { s, label: "Level-3 ID (optional)".to_string(), value: opt_str(&sp.level3id), field: 1 }
                    div { class: "sub", "Dependent variable" }
                    label { class: "k", "Dependent variable type" }
                    select { "aria-label": "Dependent variable type",
                        onchange: move |e| { let v = e.value(); set(Box::new(move |sp: &mut Spec| sp.model = v)); },
                        for (k , lab) in MODELS { option { value: "{k}", selected: m == k, "{lab}" } }
                    }
                    VarSelect { s, label: "Dependent variable".to_string(), value: opt_str(&sp.dependent), field: 2 }
                    if ["binary", "ordinal", "nominal"].contains(&m.as_str()) {
                        label { class: "k", "Categories" }
                        span { class: "hint", style: "grid-column: 2", if sp.categories.is_empty() { "(choose the dependent variable)" } else { "{show_list(&sp.categories)}" } }
                        VarSelect { s, label: "Cross-tabulate with".to_string(), value: opt_str(&sp.crosstab), field: 10 }
                    }
                    if m == "binary" || m == "ordinal" {
                        label { class: "k", "Link function" }
                        select { "aria-label": "Link function",
                            onchange: move |e| { let v = e.value(); set(Box::new(move |sp: &mut Spec| sp.link = Some(v))); },
                            for (k , lab) in [("probit", "Probit"), ("logistic", "Logistic"), ("comp_log-log", "Complementary log-log"), ("log-log", "Log-log")] {
                                option { value: "{k}", selected: sp.link.as_deref() == Some(k), "{lab}" }
                            }
                        }
                    }
                    div { class: "sub", "Estimation" }
                    if cat {
                        label { class: "k", "Optimization method" }
                        select { "aria-label": "Optimization method",
                            onchange: move |e| { let v = e.value(); set(Box::new(move |sp: &mut Spec| sp.set_opt("method", &v))); },
                            for (k , lab) in [("ADAP", "Adaptive quadrature"), ("NADAP", "Non-adaptive quadrature"), ("MAP", "MAP, then adaptive quadrature")] {
                                option { value: "{k}", selected: o("method", "ADAP").eq_ignore_ascii_case(k), "{lab}" }
                            }
                        }
                        label { class: "k", "Number of quadrature points" }
                        input { r#type: "number", min: "1", max: "100", value: "{o(\"nquadpts\", \"10\")}", oninput: move |e| { let v = e.value(); set(Box::new(move |sp: &mut Spec| sp.set_opt("nquadpts", &v))); } }
                        if m == "count" || m == "nominal" || (m == "binary" && sp.scale.as_deref() == Some("pearson")) || (m == "ordinal" && !sp.censor.is_empty()) {
                            label { class: "k", "SuperMix's rules" }
                            label { class: "chk", title: if m == "count" { "Where SuperMix 2.1 is wrong for count models: its non-adaptive quadrature puts the points too close together and its weights don't add to 1, its population-average SE for the Poisson intercept takes the wrong derivative, for the negative binomial it repeats the unit-specific estimates, and its Pearson-based scale uses the deviance. Tick to reproduce its numbers." } else if m == "binary" { "SuperMix 2.1's Pearson-based scale estimate uses the deviance; tick to reproduce its number." } else if m == "ordinal" { "With a censor variable, SuperMix 2.1 computes the likelihood-ratio and Pearson chi-squares as for an uncensored model and reads the coefficients one place early (the first coefficient from the last threshold). Tick to reproduce its numbers." } else { "Where SuperMix 2.1 is wrong for nominal models: its population-average estimates ignore the covariances of the categories' random effects, and its standard errors misread its covariance matrix (except with the independent pattern). Tick to reproduce its numbers." },
                                input { r#type: "checkbox", checked: sp.compat, onchange: move |e| { let v = e.checked(); set(Box::new(move |sp: &mut Spec| sp.compat = v)); } }
                                if m == "count" { "Reproduce SuperMix 2.1's non-adaptive rule, population-average estimates and scale for counts" } else if m == "binary" { "Reproduce SuperMix 2.1's scale estimate" } else if m == "ordinal" { "Reproduce SuperMix 2.1's fit statistics for censored outcomes" } else { "Reproduce SuperMix 2.1's population-average estimates for nominal outcomes" } }
                        }
                    }
                    label { class: "k", "Convergence criterion" }
                    input { r#type: "text", value: "{o(\"converge\", \"0.0001\")}", oninput: move |e| { let v = e.value(); set(Box::new(move |sp: &mut Spec| sp.set_opt("converge", &v))); } }
                    label { class: "k", "Maximum number of iterations" }
                    input { r#type: "number", min: "1", value: "{o(\"maxiter\", \"100\")}", oninput: move |e| { let v = e.value(); set(Box::new(move |sp: &mut Spec| sp.set_opt("maxiter", &v))); } }
                    div { class: "sub", "Output" }
                    label { class: "k", "Output" }
                    select { "aria-label": "Output",
                        onchange: move |e| { let v = e.value(); set(Box::new(move |sp: &mut Spec| sp.set_opt("output", &v))); },
                        option { value: "standard", selected: o("output", "standard") == "standard", "Standard" }
                        option { value: "detailed", selected: o("output", "standard") == "detailed", "Detailed" }
                    }
                    label { class: "k", "Empirical Bayes estimates" }
                    label { class: "chk", input { r#type: "checkbox", checked: o("bayes", "No").to_lowercase().starts_with("cov"),
                        onchange: move |e| { let v = e.checked(); set(Box::new(move |sp: &mut Spec| sp.set_opt("bayes", if v { "Cov_Means" } else { "No" }))); } } "Write the EB means and covariances" }
                    div { class: "sub", "Weights" }
                    VarSelect { s, label: "Level-1 weight".to_string(), value: opt_str(&sp.weight1), field: 3 }
                    VarSelect { s, label: "Level-2 weight".to_string(), value: opt_str(&sp.weight2), field: 4 }
                    if three { VarSelect { s, label: "Level-3 weight".to_string(), value: opt_str(&sp.weight3), field: 5 } }
                    div { class: "sub", "Missing values" }
                    label { class: "k", "Missing-value codes" }
                    label { class: "chk", input { r#type: "checkbox", checked: sp.dependent_miss.is_some() || sp.global_miss.is_some(),
                        onchange: move |e| { let v = e.checked(); set(Box::new(move |sp: &mut Spec| if v { sp.dependent_miss = Some(-9.0); sp.global_miss = Some(-9.0); } else { sp.dependent_miss = None; sp.global_miss = None; })); } } "Records with these codes are left out" }
                    if sp.dependent_miss.is_some() || sp.global_miss.is_some() {
                        label { class: "k", "Dependent variable's code" }
                        input { r#type: "text", value: "{sp.dependent_miss.map(fmtnum).unwrap_or_default()}", onchange: move |e| { let v = e.value().trim().parse().ok(); set(Box::new(move |sp: &mut Spec| sp.dependent_miss = v)); } }
                        label { class: "k", "Code for every variable" }
                        input { r#type: "text", value: "{sp.global_miss.map(fmtnum).unwrap_or_default()}", onchange: move |e| { let v = e.value().trim().parse().ok(); set(Box::new(move |sp: &mut Spec| sp.global_miss = v)); } }
                    }
                }
            },
            1 => rsx! { Variables { s } },
            2 => rsx! { Starting { s } },
            3 => rsx! { Patterns { s } },
            4 => rsx! { Advanced { s } },
            _ => rsx! { Transforms { s } },
        }
        div { class: "runbar",
            button { class: "act primary", disabled: *s.busy.read(), onclick: move |_| run_model(s), "Run" }
            button { class: "act", onclick: move |_| save_mum(s), "Save .mum" }
            button { class: "act", onclick: move |_| save_inp(s), "Save .inp" }
            span { class: "hint", "{d.nrow()} records in {s.dname}." }
        }
        details { summary { "The syntax this setup writes ({s.stem}.inp)" }
            pre { class: "out", {let mut p = sp.clone(); normalize(&mut p, &d, &s.stem.read()); spec::write_inp(&p).replace('\r', "")} }
        }
    }
}

fn toggle_var(mut s: S, which: u8, nm: String, on: bool) {
    let Some(d) = s.data.read().clone() else { return };
    {
        let mut sp = s.spec.write();
        let v = match which {
            0 => &mut sp.predictors,
            1 => &mut sp.l2random,
            _ => &mut sp.l3random,
        };
        v.retain(|x| x != &nm);
        if on {
            v.push(nm);
        }
    }
    let st = s.stem.read().clone();
    normalize(&mut s.spec.write(), &d, &st);
    reset_results(s);
}

#[component]
fn Variables(s: S) -> Element {
    let Some(d) = s.data.read().clone() else { return rsx! {} };
    let sp = s.spec.read().clone();
    let three = !sp.level3id.is_empty();
    let ord = sp.model == "ordinal";
    let mut names = vec!["intercept".to_string()];
    names.extend(d.names.iter().filter(|n| !n.eq_ignore_ascii_case("intercept")).cloned());
    rsx! {
        p { class: "hint", "Tick the variables with fixed effects and those with random effects at levels 2 and 3. A random effect usually has a fixed effect too." if ord { " Ordinal models have thresholds instead of a fixed intercept." } }
        table { class: "vargrid",
            thead { tr { th { "Variable" } th { "Fixed" } th { "Random, level 2" } if three { th { "Random, level 3" } } } }
            tbody {
                for nm in names {
                    tr { class: if sp.predictors.contains(&nm) || sp.l2random.contains(&nm) || sp.l3random.contains(&nm) || sp.dependent.contains(&nm) { "used" } else { "" },
                        td { "{nm}" if sp.dependent.contains(&nm) { " (dependent)" } else if sp.level2id.contains(&nm) { " (level-2 ID)" } else if sp.level3id.contains(&nm) { " (level-3 ID)" } }
                        td { input { r#type: "checkbox", "aria-label": "{nm}: fixed", checked: sp.predictors.contains(&nm), disabled: ord && nm == "intercept",
                            onchange: { let nm = nm.clone(); move |e: FormEvent| toggle_var(s, 0, nm.clone(), e.checked()) } } }
                        td { input { r#type: "checkbox", "aria-label": "{nm}: random at level 2", checked: sp.l2random.contains(&nm),
                            onchange: { let nm = nm.clone(); move |e: FormEvent| toggle_var(s, 1, nm.clone(), e.checked()) } } }
                        if three { td { input { r#type: "checkbox", "aria-label": "{nm}: random at level 3", checked: sp.l3random.contains(&nm),
                            onchange: { let nm = nm.clone(); move |e: FormEvent| toggle_var(s, 2, nm.clone(), e.checked()) } } } }
                    }
                }
            }
        }
    }
}

#[component]
fn Starting(s: S) -> Element {
    let mut s = s;
    let sp = s.spec.read().clone();
    let user = !sp.fixstart.is_empty() || !sp.cov2start.is_empty() || !sp.cov3start.is_empty() || !sp.thresholdstart.is_empty() || !sp.errstart.is_empty() || !sp.autostart.is_empty();
    let mut user_sig = use_signal(|| user);
    let on = user || *user_sig.read();
    let nfix = sp.predictors.len();
    let q2 = sp.l2random.len();
    let q3 = sp.l3random.len();
    rsx! {
        p { class: "hint", "By default the starting values come from the model without random effects (and, for categorical outcomes, SuperMix's MAP procedure). Give your own as numbers separated by commas; (co)variances in the order of the lower triangle, row by row." }
        div { class: "form",
            label { class: "k", "Starting values" }
            label { class: "chk", input { r#type: "checkbox", checked: on, onchange: move |e| { let v = e.checked(); user_sig.set(v); if !v { let mut sp = s.spec.write(); sp.fixstart.clear(); sp.cov2start.clear(); sp.cov3start.clear(); sp.thresholdstart.clear(); sp.errstart.clear(); sp.autostart.clear(); } reset_results(s); } } "Use my starting values" }
            if on {
                label { class: "k", "Fixed effects ({nfix})" }
                input { r#type: "text", value: "{show_list(&sp.fixstart)}", onchange: move |e| { s.spec.write().fixstart = parse_list(&e.value()); reset_results(s); } }
                if sp.model == "ordinal" {
                    label { class: "k", "Thresholds ({sp.categories.len().saturating_sub(1)})" }
                    input { r#type: "text", value: "{show_list(&sp.thresholdstart)}", onchange: move |e| { s.spec.write().thresholdstart = parse_list(&e.value()); reset_results(s); } }
                }
                if sp.model == "continuous" {
                    label { class: "k", "Error variance" }
                    input { r#type: "text", value: "{show_list(&sp.errstart)}", onchange: move |e| { s.spec.write().errstart = parse_list(&e.value()); reset_results(s); } }
                }
                label { class: "k", "Level-2 (co)variances ({q2 * (q2 + 1) / 2})" }
                input { r#type: "text", value: "{show_list(&sp.cov2start)}", onchange: move |e| { s.spec.write().cov2start = parse_list(&e.value()); reset_results(s); } }
                if !sp.level3id.is_empty() {
                    label { class: "k", "Level-3 (co)variances ({q3 * (q3 + 1) / 2})" }
                    input { r#type: "text", value: "{show_list(&sp.cov3start)}", onchange: move |e| { s.spec.write().cov3start = parse_list(&e.value()); reset_results(s); } }
                }
                if sp.autocor.as_deref().map(|a| a != "none").unwrap_or(false) {
                    label { class: "k", "Autocorrelation terms" }
                    input { r#type: "text", value: "{show_list(&sp.autostart)}", onchange: move |e| { s.spec.write().autostart = parse_list(&e.value()); reset_results(s); } }
                }
            }
        }
    }
}

/// the rows of the Linear Transforms grid: (label, part, index in that part's list); parts are
/// 0 thresholds, 1 fixed effects, 2 threshold interactions, 3-5 level-1/2/3 (co)variances
fn transform_rows(sp: &Spec) -> Vec<(String, usize, usize)> {
    let mut r = Vec::new();
    let ord = sp.model == "ordinal";
    let nthr = if ord { sp.categories.len().saturating_sub(1) + if sp.censor.is_empty() { 0 } else { 1 } } else { 0 };
    for k in 0..nthr {
        r.push((format!("Threshold{}", k + 1), 0, k));
    }
    for (k, v) in sp.predictors.iter().enumerate() {
        r.push((v.clone(), 1, k));
    }
    let ki = if ord { sp.interactions.unwrap_or(0).max(0) as usize } else { 0 };
    let mut i = 0;
    for c in 2..=nthr {
        for v in sp.predictors.iter().take(ki) {
            r.push((format!("{v}*Thresh{c}"), 2, i));
            i += 1;
        }
    }
    let vech = |names: &[String], part: usize, lev: &str, r: &mut Vec<(String, usize, usize)>| {
        let mut i = 0;
        for a in 0..names.len() {
            for b in 0..=a {
                r.push((if a == b { format!("Var({}) {lev}", names[a]) } else { format!("Cov({},{}) {lev}", names[a], names[b]) }, part, i));
                i += 1;
            }
        }
    };
    if sp.model == "continuous" {
        let l1 = if sp.l1random.is_empty() { vec!["intercept".to_string()] } else { sp.l1random.clone() };
        vech(&l1, 3, "(1)", &mut r);
    }
    vech(&sp.l2random, 4, "(2)", &mut r);
    if !sp.level3id.is_empty() {
        vech(&sp.l3random, 5, "(3)", &mut r);
    }
    r
}

fn transform_part(t: &mut spec::Transform, part: usize) -> &mut Vec<f64> {
    match part {
        0 => &mut t.thresh,
        1 => &mut t.fix,
        2 => &mut t.fixbythresh,
        3 => &mut t.cov1,
        4 => &mut t.cov2,
        _ => &mut t.cov3,
    }
}

#[component]
fn Transforms(s: S) -> Element {
    let mut s = s;
    let sp = s.spec.read().clone();
    let rows = transform_rows(&sp);
    let nt = sp.transforms.len();
    rsx! {
        p { class: "hint", "Each column is a linear transform c\u{2081}\u{3b8}\u{2081} + c\u{2082}\u{3b8}\u{2082} + \u{2026} of the model's parameters. The output gives its estimate, standard error, z and two-sided p-value, and the same for the population-average estimates when there are any. Blank cells are 0." }
        div { class: "runbar",
            button { class: "act", onclick: move |_| { let mut w = s.spec.write(); let n = w.transforms.len() + 1; w.transforms.push(spec::Transform { name: format!("Transform{n}"), ..Default::default() }); drop(w); reset_results(s); }, "Add a transform" }
            if nt > 0 {
                button { class: "act", onclick: move |_| { s.spec.write().transforms.pop(); reset_results(s); }, "Remove the last" }
            }
        }
        if nt > 0 {
            table { class: "vargrid trgrid",
                thead { tr {
                    th { "Parameter" }
                    for j in 0..nt {
                        th { input { r#type: "text", "aria-label": "Name of transform {j + 1}", value: "{sp.transforms[j].name}",
                            onchange: move |e| { let v = e.value().trim().replace([' ', ';'], "_"); if !v.is_empty() { s.spec.write().transforms[j].name = v; reset_results(s); } } } }
                    }
                } }
                tbody {
                    for (lab , part , i) in rows {
                        tr {
                            td { "{lab}" }
                            for j in 0..nt {
                                td { input { r#type: "text", class: "num", "aria-label": "{lab}, transform {j + 1}",
                                    value: { let mut t = sp.transforms[j].clone(); let v = transform_part(&mut t, part).get(i).copied().unwrap_or(0.0); if v == 0.0 { String::new() } else { fmtnum(v) } },
                                    onchange: move |e| {
                                        let v: f64 = e.value().trim().parse().unwrap_or(0.0);
                                        let n = transform_rows(&s.spec.read()).iter().filter(|r| r.1 == part).count();
                                        let mut w = s.spec.write();
                                        let l = transform_part(&mut w.transforms[j], part);
                                        if l.len() < n {
                                            l.resize(n, 0.0);
                                        }
                                        l[i] = v;
                                        drop(w);
                                        reset_results(s);
                                    } } }
                            }
                        }
                    }
                }
            }
        }
    }
}

#[component]
fn Patterns(s: S) -> Element {
    let mut s = s;
    let sp = s.spec.read().clone();
    let nf = if sp.model == "ordinal" { sp.categories.len().saturating_sub(1) + sp.predictors.len() } else if sp.model == "nominal" { sp.predictors.len() * sp.categories.len().saturating_sub(1) } else { sp.predictors.len() };
    let types = [("correlated", "Correlated (unstructured)"), ("independent", "Independent (diagonal)"), ("user-defined", "User-defined")];
    let c2 = sp.cov2pattype.clone().unwrap_or_else(|| "correlated".into());
    let c3 = sp.cov3pattype.clone().unwrap_or_else(|| "correlated".into());
    let ud = sp.fixpattype.as_deref() == Some("user-defined");
    rsx! {
        p { class: "hint", "Patterns constrain parameters: give each a number; equal numbers are estimated as one parameter, 0 fixes it at its starting value. Covariance patterns list the lower triangle row by row." }
        div { class: "form",
            label { class: "k", "Fixed effects" }
            label { class: "chk", input { r#type: "checkbox", checked: ud, onchange: move |e| { let v = e.checked(); let mut sp = s.spec.write(); sp.fixpattype = Some(if v { "user-defined" } else { "free" }.into()); if v && sp.fixpat.is_empty() { sp.fixpat = (1..=nf).map(|k| k as f64).collect(); } drop(sp); reset_results(s); } } "User-defined pattern" }
            if ud {
                label { class: "k", "Pattern ({nf} values)" }
                input { r#type: "text", value: "{show_list(&sp.fixpat)}", onchange: move |e| { s.spec.write().fixpat = parse_list(&e.value()); reset_results(s); } }
            }
            label { class: "k", "Level-2 covariance matrix" }
            select { onchange: move |e| { let v = e.value(); let q = s.spec.read().l2random.len() * if s.spec.read().model == "nominal" { s.spec.read().categories.len().saturating_sub(1) } else { 1 }; let mut sp = s.spec.write(); if v == "user-defined" && sp.cov2pat.is_empty() { sp.cov2pat = (1..=q * (q + 1) / 2).map(|k| k as f64).collect(); } sp.cov2pattype = Some(v); drop(sp); reset_results(s); },
                for (k , lab) in types { option { value: "{k}", selected: c2 == k, "{lab}" } }
            }
            if c2 == "user-defined" {
                label { class: "k", "Pattern" }
                input { r#type: "text", value: "{show_list(&sp.cov2pat)}", onchange: move |e| { s.spec.write().cov2pat = parse_list(&e.value()); reset_results(s); } }
            }
            if sp.model == "nominal" && c2 == "independent" {
                span { class: "hint", "For nominal outcomes SuperMix's independent pattern is its shared-effect model: one effect per random term, scaled per category." }
            }
            if !sp.level3id.is_empty() {
                label { class: "k", "Level-3 covariance matrix" }
                select { onchange: move |e| { let v = e.value(); let q = s.spec.read().l3random.len(); let mut sp = s.spec.write(); if v == "user-defined" && sp.cov3pat.is_empty() { sp.cov3pat = (1..=q * (q + 1) / 2).map(|k| k as f64).collect(); } sp.cov3pattype = Some(v); drop(sp); reset_results(s); },
                    for (k , lab) in types { option { value: "{k}", selected: c3 == k, "{lab}" } }
                }
                if c3 == "user-defined" {
                    label { class: "k", "Pattern" }
                    input { r#type: "text", value: "{show_list(&sp.cov3pat)}", onchange: move |e| { s.spec.write().cov3pat = parse_list(&e.value()); reset_results(s); } }
                }
            }
        }
    }
}

#[component]
fn Advanced(s: S) -> Element {
    let mut s = s;
    let sp = s.spec.read().clone();
    let m = sp.model.clone();
    let mut set = move |f: Box<dyn FnOnce(&mut Spec)>| {
        f(&mut s.spec.write());
        if let Some(d) = s.data.read().clone() {
            let st = s.stem.read().clone();
            normalize(&mut s.spec.write(), &d, &st);
        }
        reset_results(s);
    };
    let ac = sp.autocor.clone().unwrap_or_else(|| "none".into());
    rsx! {
        div { class: "form",
            match m.as_str() {
                "continuous" => rsx! {
                    div { class: "sub", "Autocorrelated level-1 errors (two-level models)" }
                    label { class: "k", "Autocorrelation" }
                    select { onchange: move |e| { let v = e.value(); set(Box::new(move |sp: &mut Spec| { if v != "none" && sp.errorform.is_none() { sp.errorform = Some("ar1".into()); sp.autoterms = Some(1); } if v == "none" { sp.errorform = None; sp.autostart.clear(); sp.timevar.clear(); } sp.autocor = Some(v); })); },
                        option { value: "none", selected: ac == "none", "None" }
                        option { value: "all", selected: ac == "all", "Estimated" }
                        option { value: "fixed", selected: ac == "fixed", "Fixed at the starting values" }
                    }
                    if ac != "none" {
                        label { class: "k", "Error structure" }
                        select { onchange: move |e| { let v = e.value(); set(Box::new(move |sp: &mut Spec| sp.errorform = Some(v))); },
                            for (k , lab) in [("ar1", "Stationary AR(1)"), ("nsar1", "Non-stationary AR(1)"), ("ma1", "Stationary MA(1)"), ("arma11", "Stationary ARMA(1,1)"), ("general", "General (Toeplitz)")] {
                                option { value: "{k}", selected: sp.errorform.as_deref() == Some(k), "{lab}" }
                            }
                        }
                        VarSelect { s, label: "Time variable".to_string(), value: opt_str(&sp.timevar), field: 9 }
                        label { class: "k", "Starting values of the terms" }
                        input { r#type: "text", value: "{show_list(&sp.autostart)}", onchange: move |e| { let v = parse_list(&e.value()); set(Box::new(move |sp: &mut Spec| sp.autostart = v)); } }
                        span { class: "hint", "One for AR(1), NSAR(1) and MA(1); two for ARMA(1,1); one per lag for the general form." }
                    }
                    VarSelect { s, label: "Means table by".to_string(), value: opt_str(&sp.meanstable), field: 11 }
                },
                "count" => rsx! {
                    div { class: "sub", "Count outcome" }
                    label { class: "k", "Distribution" }
                    select { onchange: move |e| { let v = e.value(); set(Box::new(move |sp: &mut Spec| sp.distribution = Some(v))); },
                        option { value: "Poi", selected: sp.distribution.as_deref() != Some("nbin"), "Poisson" }
                        option { value: "nbin", selected: sp.distribution.as_deref() == Some("nbin"), "Negative binomial" }
                    }
                    if sp.distribution.as_deref() == Some("nbin") {
                        label { class: "k", "Dispersion parameter" }
                        input { r#type: "text", value: "{sp.dispersion.map(fmtnum).unwrap_or_default()}", onchange: move |e| { let v = e.value().trim().parse().ok(); set(Box::new(move |sp: &mut Spec| sp.dispersion = v)); } }
                        span { class: "hint", "Fixed at this value (variance \u{3bc} + \u{3b1}\u{3bc}\u{b2}); 0 gives the Poisson model." }
                    } else {
                        label { class: "k", "Estimate scale" }
                        select { "aria-label": "Estimate scale", onchange: move |e| { let v = e.value(); set(Box::new(move |sp: &mut Spec| sp.scale = Some(v))); },
                            for (k , lab) in [("none", "No"), ("deviance", "From the deviance"), ("pearson", "From the Pearson chi-square")] {
                                option { value: "{k}", selected: sp.scale.as_deref().unwrap_or("none").eq_ignore_ascii_case(k), "{lab}" }
                            }
                        }
                        span { class: "hint", "Printed as \u{3c6} = \u{221a}(chi-square / (N \u{2212} parameters)) from the model without random effects, as SuperMix does; the standard errors are not rescaled." }
                    }
                    VarSelect { s, label: "Exposure (offset) variable".to_string(), value: opt_str(&sp.offset), field: 6 }
                    span { class: "hint", "Its logarithm enters the linear predictor." }
                },
                "binary" => rsx! {
                    div { class: "sub", "Binary outcome" }
                    label { class: "k", "Distribution" }
                    select { onchange: move |e| { let v = e.value(); set(Box::new(move |sp: &mut Spec| sp.distribution = Some(v))); },
                        option { value: "ber", selected: sp.distribution.as_deref() != Some("bin"), "Bernoulli (0/1)" }
                        option { value: "bin", selected: sp.distribution.as_deref() == Some("bin"), "Binomial (successes out of trials)" }
                    }
                    if sp.distribution.as_deref() == Some("bin") {
                        VarSelect { s, label: "Number of trials".to_string(), value: opt_str(&sp.ntrials), field: 7 }
                        label { class: "k", "Estimate scale" }
                        select { "aria-label": "Estimate scale", onchange: move |e| { let v = e.value(); set(Box::new(move |sp: &mut Spec| sp.scale = Some(v))); },
                            for (k , lab) in [("none", "No"), ("deviance", "From the deviance"), ("pearson", "From the Pearson chi-square")] {
                                option { value: "{k}", selected: sp.scale.as_deref().unwrap_or("none").eq_ignore_ascii_case(k), "{lab}" }
                            }
                        }
                        span { class: "hint", "Printed as \u{3c6} = \u{221a}(chi-square / (N \u{2212} parameters)) from the model without random effects, as SuperMix does; the standard errors are not rescaled." }
                    }
                },
                "ordinal" => rsx! {
                    div { class: "sub", "Ordinal outcome" }
                    label { class: "k", "Model terms" }
                    select { onchange: move |e| { let v = e.value(); set(Box::new(move |sp: &mut Spec| sp.set_opt("modelterms", &v))); },
                        option { value: "subtract", selected: sp.opt("modelterms") != Some("add"), "Subtracted from the thresholds (SuperMix's default)" }
                        option { value: "add", selected: sp.opt("modelterms") == Some("add"), "Added to the thresholds" }
                    }
                    VarSelect { s, label: "Right-censoring indicator (survival)".to_string(), value: opt_str(&sp.censor), field: 8 }
                    label { class: "k", "Interactions with the thresholds" }
                    input { r#type: "number", min: "0", value: "{sp.interactions.unwrap_or(0)}", onchange: move |e| { let v: i32 = e.value().parse().unwrap_or(0); set(Box::new(move |sp: &mut Spec| sp.interactions = if v > 0 { Some(v) } else { None })); } }
                    span { class: "hint", "The first k fixed effects get their own effect at every threshold (non-proportional odds)." }
                },
                "nominal" => rsx! {
                    div { class: "sub", "Nominal outcome" }
                    label { class: "k", "Reference category" }
                    select { onchange: move |e| { let v = e.value(); set(Box::new(move |sp: &mut Spec| sp.set_opt("refcat", &v))); },
                        option { value: "first", selected: sp.opt("refcat") != Some("last"), "First" }
                        option { value: "last", selected: sp.opt("refcat") == Some("last"), "Last" }
                    }
                },
                _ => rsx! {},
            }
        }
    }
}

#[component]
fn Output(s: S) -> Element {
    let out = s.out.read().clone();
    let f = s.fit.read().clone();
    rsx! {
        if let Some(f) = f {
            if !f.warnings.is_empty() { div { class: "warn", for w in f.warnings.iter() { p { "{w}" } } } }
        }
        pre { class: "out", "{out}" }
    }
}

#[component]
fn Files(s: S) -> Element {
    let mut s = s;
    let files = s.files.read().clone();
    let k = (*s.shown_file.read()).min(files.len().saturating_sub(1));
    rsx! {
        p { class: "hint", "SuperMix's results files for this model, in its layouts: the estimates, the empirical Bayes means and posterior (co)variances of every unit, and the covariance matrix of the estimates." }
        div { class: "filelist",
            for (i , (n , t)) in files.iter().enumerate() {
                button { class: if i == k { "act primary" } else { "act" }, onclick: move |_| s.shown_file.set(i), "{n}" }
                span { class: "hint", "{t.lines().count()} lines" }
                button { class: "act", onclick: { let n = n.clone(); let t = t.clone(); move |_| download_bytes(&n, "text/plain", t.as_bytes()) }, "Download" }
            }
        }
        if let Some((n , t)) = files.get(k) {
            h2 { "{n}" }
            pre { class: "out", {t.replace('\r', "")} }
        }
    }
}

#[component]
fn Differences() -> Element {
    rsx! {
        div { class: "prose",
            h3 { "How RustMix differs from SuperMix" }
            p { "RustMix reads SuperMix's spreadsheets, model setups and syntax files, fits the same models and writes the output and results files in SuperMix's layouts. Its estimates match SuperMix's to the printed digits on SuperMix's examples (the RustMix repository lists the checks); where they differ, RustMix has found a higher likelihood." }
            ul {
                li { "Population-average estimates follow SuperMix 2.1's rule (6-point quadrature, least squares of the marginal logits on the fixed effects, delta-method standard errors) and match it on its examples. Where SuperMix is wrong, RustMix gives the correct values unless the Configuration tab's compatibility option is on: the Poisson intercept's standard error, the negative binomial model (SuperMix repeats the unit-specific values), and nominal models with correlated random effects (SuperMix ignores the covariances and misreads its covariance matrix for the standard errors)." }
                li { "The Pearson chi-square of the model without random effects follows SuperMix (for ordinal and nominal outcomes, a binary term for each category but the last or the reference category) and agrees with it to SuperMix's earlier stopping, except for ordinal models with a censor variable, where SuperMix's formula isn't identified yet." }
                li { "With a censor variable, SuperMix 2.1 computes the likelihood-ratio and Pearson chi-squares as if the outcome were uncensored (C categories, C \u{2212} 1 thresholds, a censored record counted in its category) and reads the parameters with one threshold too few, so each coefficient is taken from the parameter before it (the first from the last threshold) and threshold interactions are left out. RustMix gives \u{2212}2 ln L and the Pearson chi-square with the right coefficients; the Configuration tab's compatibility option reproduces SuperMix's numbers." }
                li { "Three-level categorical models start from the two-level fit and use a quasi-Newton stage on the Cholesky factors before Newton steps, so they can reach a higher maximum than SuperMix (e.g. tvb2)." }
                li { "Scale estimation for count and binomial models prints SuperMix's \u{3c6} after each table of estimates. SuperMix uses the deviance for both choices; RustMix uses the Pearson chi-square when that is chosen." }
                li { "Linear transforms (the Linear Transforms tab) give SuperMix's estimates and standard errors. For the population-average estimates of ordinal models SuperMix's standard errors of the transforms don't follow from its own covariance matrix; RustMix's do. A setup file whose grid has more rows than SuperMix's setup window reads (the Primer's suspend1) is read as it was filled in." }
                li { "The unidimensional covariance pattern is fitted as correlated: SuperMix 2.1's continuous engine does the same, and its categorical engine rejects the pattern." }
                li { "Excel, OpenDocument, SPSS and Stata files are read directly (the first worksheet, with the names in the first row; SPSS's user-missing values and Stata's missing values become missing)." }
                li { "Graphs (the Graphs menu) are drawn in the app and saved as SVG; SuperMix's .mug graph files and its 3-D bar chart are not supported." }
            }
        }
    }
}

#[component]
fn About() -> Element {
    rsx! {
        div { class: "prose",
            h3 { "About RustMix" }
            p { "Mixed-effects regression for continuous, binary, ordinal, nominal and count outcomes with two or three levels, following SuperMix 2.1 (Hedeker, Gibbons, du Toit and Patterson; Scientific Software International) and its manual. Open-source (GPL-3.0-or-later), written in Rust; every computation runs on this computer, in the browser." }
            p { "RustMix is not SuperMix and is not affiliated with SSI. The example files in the Examples menu are SSI's public SuperMix examples." }
            p { "Hedeker, D., du Toit, S. H. C., Demirtas, H., & Gibbons, R. D. (2018). A note on marginalization of regression parameters from mixed models of binary outcomes. ", em { "Biometrics, 74" } "(1), 354\u{2013}361." }
            p { class: "note", "Version {env!(\"CARGO_PKG_VERSION\")}. Source: https://github.com/erweinstein/RustMix" }
        }
    }
}

// ---------------------------------------------------------------------------------------------
// graphs

fn open_graph(mut s: S, kind: u8) {
    let mut g = s.graph.read().clone();
    if g.kind != kind {
        g.kind = kind;
        g.sub = 0;
        g.unit = 0;
    }
    // sensible first choices
    let sp = s.spec.read().clone();
    if g.y.is_empty() {
        g.y = sp.dependent.first().cloned().unwrap_or_default();
    }
    if kind >= 4 {
        if let Some(f) = s.fit.read().as_ref() {
            if !f.design.xnames.contains(&g.x) {
                g.x = f.design.xnames.iter().find(|n| !n.eq_ignore_ascii_case("intercept")).cloned().unwrap_or_default();
            }
            if !g.group.is_empty() && !f.design.xnames.contains(&g.group) && sp.level2id.first() != Some(&g.group) {
                g.group.clear();
            }
        }
    }
    if kind == 5 && sp.level2id.first() == Some(&g.group) {
        g.group.clear();
    }
    if kind == 0 && g.group.is_empty() {
        g.group = sp.level2id.first().cloned().unwrap_or_default();
    }
    s.graph.set(g);
    s.view.set(4);
}

#[component]
fn Graphs(s: S) -> Element {
    let mut s = s;
    let Some(d) = s.data.read().clone() else { return rsx! { p { "Open a data file first." } } };
    let fit = s.fit.read().clone();
    let g = s.graph.read().clone();
    let drawn = graphs::draw(&g, &d, fit.as_deref());
    let mut set = move |f: Box<dyn FnOnce(&mut graphs::G)>| f(&mut s.graph.write());
    let names: Vec<String> = d.names.iter().cloned().collect();
    let model_vars: Vec<String> = match fit.as_deref() {
        Some(f) => {
            let mut v: Vec<String> = f.design.xnames.iter().filter(|n| !n.eq_ignore_ascii_case("intercept")).cloned().collect();
            v.extend(f.spec.level2id.iter().cloned());
            v
        }
        None => vec![],
    };
    let kind = g.kind;
    let pick = |label: &'static str, value: String, opts: Vec<String>, none: Option<&'static str>, field: u8| {
        rsx! {
            label { class: "k", "{label}" }
            select { "aria-label": "{label}",
                onchange: move |e| { let v = e.value(); set(Box::new(move |g: &mut graphs::G| { match field { 0 => g.y = v, 1 => g.x = v, 2 => { g.group = v; g.unit = 0; } _ => g.color = v } })); },
                if let Some(n) = none { option { value: "", selected: value.is_empty(), "{n}" } }
                for o in opts { option { value: "{o}", selected: o == value, "{o}" } }
            }
        }
    };
    let title = match kind { 0 => "Exploratory graphs", 1 => "Univariate graphs", 2 => "Bivariate graphs", 3 => "Scatter-plot matrix", 4 => "Model equations", 5 => "Residuals", _ => "Confidence intervals" };
    rsx! {
        h2 { "{title}" }
        div { class: "graphwrap",
            div { class: "form graphform",
                if graphs::SUBS[kind as usize].len() > 1 {
                    label { class: "k", "Graph" }
                    select { "aria-label": "Graph",
                        onchange: move |e| { let v: u8 = e.value().parse().unwrap_or(0); set(Box::new(move |g: &mut graphs::G| g.sub = v)); },
                        for (k , t) in graphs::SUBS[kind as usize].iter().enumerate() { option { value: "{k}", selected: g.sub as usize == k, "{t}" } }
                    }
                }
                match kind {
                    0 => rsx! {
                        {pick("Y (vertical)", g.y.clone(), names.clone(), None, 0)}
                        {pick("X (horizontal)", g.x.clone(), names.clone(), None, 1)}
                        if g.sub < 2 { {pick("Filter (unit ID)", g.group.clone(), names.clone(), None, 2)} }
                        if g.sub == 2 { {pick("Overlay (groups)", g.group.clone(), names.clone(), Some("(none)"), 2)} }
                        if g.sub != 2 { {pick("Color by", g.color.clone(), names.clone(), Some("(none)"), 3)} }
                    },
                    1 => rsx! {
                        {pick("Variable", g.x.clone(), names.clone(), None, 1)}
                        if g.sub == 2 {
                            label { class: "k", "Bars" }
                            input { r#type: "number", min: "0", max: "60", value: "{g.bins}", "aria-label": "Number of bars (0: automatic)",
                                oninput: move |e| { let v = e.value().parse().unwrap_or(0); set(Box::new(move |g: &mut graphs::G| g.bins = v)); } }
                        }
                    },
                    2 => rsx! {
                        {pick("Y (vertical)", g.y.clone(), names.clone(), None, 0)}
                        {pick("X (horizontal)", g.x.clone(), names.clone(), None, 1)}
                        if g.sub < 3 { {pick("Mark by", g.group.clone(), names.clone(), Some("(none)"), 2)} }
                    },
                    3 => rsx! {
                        label { class: "k", "Variables (2 to 6)" }
                        div { class: "checklist",
                            for n in names.clone() {
                                label { class: "chk",
                                    input { r#type: "checkbox", checked: g.vars.contains(&n),
                                        onchange: { let n = n.clone(); move |e: FormEvent| { let on = e.checked(); let n = n.clone(); set(Box::new(move |g: &mut graphs::G| { g.vars.retain(|v| v != &n); if on { g.vars.push(n); } })); } } }
                                    "{n}"
                                }
                            }
                        }
                    },
                    4 => rsx! {
                        {pick("Predictor (horizontal)", g.x.clone(), model_vars.clone(), None, 1)}
                        {pick("Mark (lines for)", g.group.clone(), model_vars.clone(), Some("(none)"), 2)}
                        label { class: "k", "Remaining predictors" }
                        select { "aria-label": "Remaining predictors",
                            onchange: move |e| { let v = e.value() == "mean"; set(Box::new(move |g: &mut graphs::G| g.at_mean = v)); },
                            option { value: "zero", selected: !g.at_mean, "Fixed at 0" }
                            option { value: "mean", selected: g.at_mean, "Fixed at their means" }
                        }
                    },
                    5 => rsx! {
                        {pick("Mark by", g.group.clone(), model_vars.clone(), Some("(none)"), 2)}
                        label { class: "k", "Residuals" }
                        select { "aria-label": "Residuals",
                            onchange: move |e| { let v = e.value() == "raw"; set(Box::new(move |g: &mut graphs::G| g.raw = v)); },
                            option { value: "std", selected: !g.raw, "Standardized" }
                            option { value: "raw", selected: g.raw, "Unstandardized" }
                        }
                    },
                    _ => rsx! {
                        if let Some(f) = fit.as_deref() {
                            if f.levels == 3 && !f.eb3_mean.is_empty() {
                                label { class: "k", "Level" }
                                select { "aria-label": "Level",
                                    onchange: move |e| { let v: u8 = e.value().parse().unwrap_or(2); set(Box::new(move |g: &mut graphs::G| { g.level = v; g.effect = 0; })); },
                                    option { value: "2", selected: g.level != 3, "Level 2" }
                                    option { value: "3", selected: g.level == 3, "Level 3" }
                                }
                            }
                            label { class: "k", "Random effect" }
                            select { "aria-label": "Random effect",
                                onchange: move |e| { let v: usize = e.value().parse().unwrap_or(0); set(Box::new(move |g: &mut graphs::G| g.effect = v)); },
                                for (k , n) in (if g.level == 3 && !f.eb3_mean.is_empty() { f.r3names.clone() } else { f.rnames.clone() }).into_iter().enumerate() { option { value: "{k}", selected: g.effect == k, "{n}" } }
                            }
                        }
                    },
                }
            }
            match drawn {
                Ok(dr) => rsx! {
                    if kind == 0 && g.sub == 0 && dr.units > 1 {
                        div { class: "runbar slider",
                            button { class: "act", disabled: g.unit == 0, onclick: move |_| set(Box::new(|g: &mut graphs::G| g.unit = g.unit.saturating_sub(1))), "\u{2190} Previous" }
                            input { r#type: "range", min: "0", max: "{dr.units - 1}", value: "{g.unit}", "aria-label": "Unit",
                                oninput: move |e| { let v = e.value().parse().unwrap_or(0); set(Box::new(move |g: &mut graphs::G| g.unit = v)); } }
                            button { class: "act", disabled: g.unit + 1 >= dr.units, onclick: move |_| set(Box::new(|g: &mut graphs::G| g.unit += 1)), "Next \u{2192}" }
                        }
                    }
                    div { class: "graphbox", dangerous_inner_html: "{dr.svg}" }
                    div { class: "runbar",
                        button { class: "act", onclick: { let svg = dr.svg.clone(); let name = format!("{}.svg", s.stem.read()); move |_| download_bytes(&name, "image/svg+xml", graphs::standalone(&svg).as_bytes()) }, "Save as SVG" }
                    }
                    details { class: "graphtable",
                        summary { "The plotted values" }
                        table { class: "sheet",
                            for (i , row) in dr.table.iter().enumerate() {
                                tr { for c in row { if i == 0 { th { "{c}" } } else { td { "{c}" } } } }
                            }
                        }
                    }
                },
                Err(e) => rsx! { p { class: "hint", "{e}" } },
            }
        }
    }
}
