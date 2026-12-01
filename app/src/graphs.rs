//! SuperMix's graphs (Primer, chapter 4), drawn as SVG: data-based graphs (exploratory plots of
//! trends, univariate bar and pie charts and histograms, bivariate scatter, line and
//! box-and-whisker plots, a scatter-plot matrix) and model-based graphs (model equations,
//! residuals, confidence intervals of the empirical Bayes estimates).

use rustmix_core::data::{fmtnum, Dataset};
use rustmix_core::fit::Fit;

/// What to draw. `kind`: 0 exploratory, 1 univariate, 2 bivariate, 3 matrix, 4 equations,
/// 5 residuals, 6 confidence intervals. `sub` picks the variant within a kind.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct G {
    pub kind: u8,
    pub sub: u8,
    pub y: String,
    pub x: String,
    pub group: String,
    pub color: String,
    pub unit: usize,
    pub vars: Vec<String>,
    pub at_mean: bool,
    pub raw: bool,
    pub level: u8,
    pub effect: usize,
    pub bins: usize,
}

pub const SUBS: [&[&str]; 7] = [
    &["One unit at a time", "All units overlaid", "Group averages", "All values at each X"],
    &["Bar chart", "Pie chart", "Histogram"],
    &["Scatter plot", "Line plot (means)", "Line and scatter", "Box-and-whisker plot"],
    &["Scatter-plot matrix"],
    &["Model equations"],
    &["Residuals against predicted values"],
    &["95% confidence intervals"],
];

/// a drawn graph: the SVG, its title, and the plotted values as a table
#[allow(dead_code)]
pub struct Drawn {
    pub svg: String,
    pub title: String,
    pub table: Vec<Vec<String>>,
    pub units: usize,
}

// ------------------------------------------------------------------------------------------
// drawing

const W: f64 = 760.0;
const H: f64 = 460.0;
const ML: f64 = 70.0;
const MR: f64 = 170.0;
const MT: f64 = 40.0;
const MB: f64 = 56.0;
/// categorical slots (app CSS --s1..--s6, validated light and dark); shapes double the encoding
const NS: usize = 6;

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

fn num(v: f64) -> String {
    if v.is_nan() {
        "missing".into()
    } else {
        let a = v.abs();
        if a != 0.0 && (a >= 1e6 || a < 1e-3) {
            format!("{v:.3e}")
        } else {
            let s = format!("{v:.4}");
            let s = s.trim_end_matches('0').trim_end_matches('.').to_string();
            if s == "-0" {
                "0".into()
            } else {
                s
            }
        }
    }
}

fn nice_ticks(lo: f64, hi: f64, n: usize) -> Vec<f64> {
    if !(lo.is_finite() && hi.is_finite()) {
        return vec![];
    }
    let (lo, hi) = if hi > lo { (lo, hi) } else { (lo - 0.5, hi + 0.5) };
    let raw = (hi - lo) / n.max(2) as f64;
    let mag = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 2.5, 5.0, 10.0].iter().map(|m| m * mag).find(|s| *s >= raw).unwrap_or(10.0 * mag);
    let mut t = (lo / step).floor() * step;
    let mut out = Vec::new();
    while t <= hi + step * 1e-9 {
        if t >= lo - step * 1e-9 {
            out.push(if t.abs() < step * 1e-9 { 0.0 } else { t });
        }
        t += step;
    }
    out
}

struct Plot {
    s: String,
    x0: f64,
    x1: f64,
    y0: f64,
    y1: f64,
    left: f64,
    top: f64,
    w: f64,
    h: f64,
    legend: Vec<(usize, String, bool)>,
}

impl Plot {
    fn new(x: (f64, f64), y: (f64, f64)) -> Plot {
        Plot::at(x, y, ML, MT, W - ML - MR, H - MT - MB)
    }
    fn at(x: (f64, f64), y: (f64, f64), left: f64, top: f64, w: f64, h: f64) -> Plot {
        let pad = |a: f64, b: f64| -> (f64, f64) {
            if !(a.is_finite() && b.is_finite()) {
                (0.0, 1.0)
            } else if b > a {
                let t = nice_ticks(a, b, 6);
                let st = if t.len() > 1 { t[1] - t[0] } else { (b - a) / 5.0 };
                ((a / st).floor() * st, (b / st).ceil() * st)
            } else {
                (a - 1.0, b + 1.0)
            }
        };
        let (x0, x1) = pad(x.0, x.1);
        let (y0, y1) = pad(y.0, y.1);
        Plot { s: String::new(), x0, x1, y0, y1, left, top, w, h, legend: vec![] }
    }
    fn px(&self, v: f64) -> f64 {
        self.left + (v - self.x0) / (self.x1 - self.x0) * self.w
    }
    fn py(&self, v: f64) -> f64 {
        self.top + self.h - (v - self.y0) / (self.y1 - self.y0) * self.h
    }
    fn axes(&mut self, xl: &str, yl: &str, xcats: Option<&[String]>) {
        let (l, t, w, h) = (self.left, self.top, self.w, self.h);
        for v in nice_ticks(self.y0, self.y1, 6) {
            let y = self.py(v);
            self.s += &format!("<line x1='{l}' x2='{}' y1='{y:.1}' y2='{y:.1}' class='g-grid'/><text x='{}' y='{:.1}' class='g-tick' text-anchor='end'>{}</text>", l + w, l - 6.0, y + 4.0, num(v));
        }
        match xcats {
            Some(c) => {
                for (k, lab) in c.iter().enumerate() {
                    let x = self.px(k as f64);
                    self.s += &format!("<text x='{x:.1}' y='{}' class='g-tick' text-anchor='middle'>{}</text>", t + h + 16.0, esc(lab));
                }
            }
            None => {
                for v in nice_ticks(self.x0, self.x1, 7) {
                    let x = self.px(v);
                    self.s += &format!("<line x1='{x:.1}' x2='{x:.1}' y1='{}' y2='{}' class='g-axis'/><text x='{x:.1}' y='{}' class='g-tick' text-anchor='middle'>{}</text>", t + h, t + h + 4.0, t + h + 16.0, num(v));
                }
            }
        }
        self.s += &format!("<line x1='{l}' x2='{}' y1='{}' y2='{}' class='g-axis'/>", l + w, t + h, t + h);
        self.s += &format!("<text x='{}' y='{}' class='g-label' text-anchor='middle'>{}</text>", l + w / 2.0, t + h + 40.0, esc(xl));
        self.s += &format!("<text transform='translate({},{}) rotate(-90)' class='g-label' text-anchor='middle'>{}</text>", l - 52.0, t + h / 2.0, esc(yl));
    }
    fn marker(&mut self, x: f64, y: f64, k: usize, tip: &str) {
        let (cx, cy) = (self.px(x), self.py(y));
        if !(cx.is_finite() && cy.is_finite()) {
            return;
        }
        let c = k % NS;
        let r = 4.0;
        let shape = match c {
            0 => format!("<circle cx='{cx:.1}' cy='{cy:.1}' r='{r}'/>"),
            1 => format!("<rect x='{:.1}' y='{:.1}' width='{}' height='{}' rx='1'/>", cx - r, cy - r, 2.0 * r, 2.0 * r),
            2 => format!("<path d='M{cx:.1},{:.1} L{:.1},{:.1} L{:.1},{:.1} Z'/>", cy - r - 1.0, cx + r + 1.0, cy + r, cx - r - 1.0, cy + r),
            3 => format!("<path d='M{cx:.1},{:.1} L{:.1},{cy:.1} L{cx:.1},{:.1} L{:.1},{cy:.1} Z'/>", cy - r - 1.0, cx + r + 1.0, cy + r + 1.0, cx - r - 1.0),
            4 => format!("<path d='M{:.1},{cy:.1} L{:.1},{cy:.1} M{cx:.1},{:.1} L{cx:.1},{:.1}' class='g-stroke'/>", cx - r - 1.0, cx + r + 1.0, cy - r - 1.0, cy + r + 1.0),
            _ => format!("<path d='M{:.1},{:.1} L{:.1},{:.1} M{:.1},{:.1} L{:.1},{:.1}' class='g-stroke'/>", cx - r, cy - r, cx + r, cy + r, cx - r, cy + r, cx + r, cy - r),
        };
        self.s += &format!("<g class='g-s{} g-mark'><title>{}</title>{shape}</g>", c + 1, esc(tip));
    }
    fn line(&mut self, pts: &[(f64, f64)], k: Option<usize>, tip: &str, thin: bool) {
        let d: Vec<String> = pts.iter().filter(|(x, y)| x.is_finite() && y.is_finite()).map(|(x, y)| format!("{:.1},{:.1}", self.px(*x), self.py(*y))).collect();
        if d.len() < 2 {
            return;
        }
        let cls = match k {
            Some(k) => format!("g-s{}", k % NS + 1),
            None => "g-muted".into(),
        };
        self.s += &format!("<polyline points='{}' class='{cls} g-line{}'><title>{}</title></polyline>", d.join(" "), if thin { " g-thin" } else { "" }, esc(tip));
    }
    fn draw_legend(&mut self) {
        let x = self.left + self.w + 20.0;
        let mut y = self.top + 8.0;
        let items = std::mem::take(&mut self.legend);
        for (k, lab, line) in &items {
            let c = k % NS + 1;
            if *line {
                self.s += &format!("<line x1='{x}' x2='{}' y1='{y}' y2='{y}' class='g-s{c} g-line'/>", x + 18.0);
            }
            // the marker shape, as in the plot
            let save = (self.x0, self.x1, self.y0, self.y1, self.left, self.top, self.w, self.h);
            self.x0 = 0.0;
            self.x1 = 1.0;
            self.y0 = 0.0;
            self.y1 = 1.0;
            self.left = x + 9.0;
            self.w = 1.0;
            self.top = y;
            self.h = 0.0;
            self.marker(0.0, 0.0, *k, lab);
            (self.x0, self.x1, self.y0, self.y1, self.left, self.top, self.w, self.h) = save;
            self.s += &format!("<text x='{}' y='{}' class='g-legend'>{}</text>", x + 26.0, y + 4.0, esc(lab));
            y += 20.0;
        }
    }
    fn finish(mut self, title: &str) -> String {
        self.draw_legend();
        format!(
            "<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {W} {H}' class='graph' role='img' aria-label='{}'><style>{}</style><text x='{ML}' y='22' class='g-title'>{}</text>{}</svg>",
            esc(title),
            STYLE,
            esc(title),
            self.s
        )
    }
}

const STYLE: &str = ".graph{font-family:system-ui,sans-serif}.g-title{font-size:15px;font-weight:600;fill:var(--text,#1f2328)}.g-label{font-size:13px;fill:var(--text,#1f2328)}.g-tick,.g-legend{font-size:12px;fill:var(--muted,#5f6368)}.g-legend{fill:var(--text,#1f2328)}.g-grid{stroke:var(--line,#d9d9d6);stroke-width:1}.g-axis{stroke:var(--muted,#5f6368);stroke-width:1}.g-line{fill:none;stroke-width:2;stroke-linejoin:round}.g-thin{stroke-width:1.25;opacity:.7}.g-muted{stroke:var(--muted,#5f6368)}.g-mark{stroke:var(--pane,#fff);stroke-width:1}.g-stroke{fill:none!important;stroke-width:2!important}.g-bar{stroke:var(--pane,#fff);stroke-width:2}.g-box{fill:var(--accent-soft,#e7eef6);stroke:var(--accent,#2f5d8a);stroke-width:1.5}.g-ci{stroke:var(--accent,#2f5d8a);stroke-width:1.5}.g-zero{stroke:var(--muted,#5f6368);stroke-dasharray:4 3}.g-s1{fill:var(--s1,#2a78d6);stroke:var(--s1,#2a78d6)}.g-s2{fill:var(--s2,#eb6834);stroke:var(--s2,#eb6834)}.g-s3{fill:var(--s3,#1baf7a);stroke:var(--s3,#1baf7a)}.g-s4{fill:var(--s4,#eda100);stroke:var(--s4,#eda100)}.g-s5{fill:var(--s5,#e87ba4);stroke:var(--s5,#e87ba4)}.g-s6{fill:var(--s6,#008300);stroke:var(--s6,#008300)}polyline.g-s1,polyline.g-s2,polyline.g-s3,polyline.g-s4,polyline.g-s5,polyline.g-s6,line.g-s1,line.g-s2,line.g-s3,line.g-s4,line.g-s5,line.g-s6{fill:none}";

/// for a saved file: the light palette in place of the app's CSS variables
pub fn standalone(svg: &str) -> String {
    let mut s = svg.to_string();
    for (v, c) in [("--text", "#1f2328"), ("--muted", "#5f6368"), ("--line", "#d9d9d6"), ("--pane", "#ffffff"), ("--accent-soft", "#e7eef6"), ("--accent", "#2f5d8a"), ("--s1", "#2a78d6"), ("--s2", "#eb6834"), ("--s3", "#1baf7a"), ("--s4", "#eda100"), ("--s5", "#e87ba4"), ("--s6", "#008300")] {
        s = s.replace(&format!("var({v},{c})"), c);
    }
    s.replacen("<style>", "<rect width='100%' height='100%' fill='#ffffff'/><style>", 1)
}

// ------------------------------------------------------------------------------------------
// data helpers

fn col<'a>(d: &'a Dataset, n: &str) -> Result<&'a [f64], String> {
    d.col(n).ok_or_else(|| if n.is_empty() { "choose the variables".to_string() } else { format!("no variable {n}") })
}

/// a grouping variable: each record's group number and the groups' labels, in sorted order
fn groups(d: &Dataset, n: &str) -> Option<(Vec<usize>, Vec<String>)> {
    if n.is_empty() {
        return None;
    }
    let j = d.names.iter().position(|x| x == n)?;
    let keys: Vec<String> = match &d.text[j] {
        Some(t) => t.clone(),
        None => d.cols[j].iter().map(|v| if v.is_nan() { "missing".into() } else { fmtnum(*v) }).collect(),
    };
    let mut labs: Vec<String> = keys.clone();
    let numeric = d.text[j].is_none();
    labs.sort_by(|a, b| if numeric { a.parse::<f64>().unwrap_or(f64::MAX).partial_cmp(&b.parse::<f64>().unwrap_or(f64::MAX)).unwrap() } else { a.cmp(b) });
    labs.dedup();
    let idx = keys.iter().map(|k| labs.iter().position(|l| l == k).unwrap()).collect();
    Some((idx, labs))
}

/// the units of a (level-2) ID variable in the order they appear
fn units(d: &Dataset, n: &str) -> Result<(Vec<usize>, Vec<String>), String> {
    let c = col(d, n)?;
    let mut labs: Vec<f64> = Vec::new();
    let mut idx = Vec::with_capacity(c.len());
    for v in c {
        match labs.iter().position(|x| x == v || (x.is_nan() && v.is_nan())) {
            Some(k) => idx.push(k),
            None => {
                labs.push(*v);
                idx.push(labs.len() - 1);
            }
        }
    }
    Ok((idx, labs.iter().map(|v| fmtnum(*v)).collect()))
}

fn range(v: impl Iterator<Item = f64>) -> (f64, f64) {
    v.filter(|x| x.is_finite()).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| (a.min(x), b.max(x)))
}

fn mean(v: &[f64]) -> f64 {
    let f: Vec<f64> = v.iter().copied().filter(|x| x.is_finite()).collect();
    if f.is_empty() {
        f64::NAN
    } else {
        f.iter().sum::<f64>() / f.len() as f64
    }
}

fn quantile(s: &[f64], p: f64) -> f64 {
    if s.is_empty() {
        return f64::NAN;
    }
    let h = (s.len() - 1) as f64 * p;
    let (a, b) = (h.floor() as usize, h.ceil() as usize);
    s[a] + (h - a as f64) * (s[b] - s[a])
}

/// group averages of y at each distinct x
fn means_by_x(x: &[f64], y: &[f64], keep: &[bool]) -> Vec<(f64, f64, usize)> {
    let mut xs: Vec<f64> = x.iter().zip(keep).filter(|(v, k)| **k && v.is_finite()).map(|(v, _)| *v).collect();
    xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    xs.dedup();
    xs.iter()
        .map(|xv| {
            let ys: Vec<f64> = (0..x.len()).filter(|&i| keep[i] && x[i] == *xv && y[i].is_finite()).map(|i| y[i]).collect();
            (*xv, mean(&ys), ys.len())
        })
        .collect()
}

// ------------------------------------------------------------------------------------------
// the graphs

pub fn draw(g: &G, d: &Dataset, fit: Option<&Fit>) -> Result<Drawn, String> {
    match g.kind {
        0 => exploratory(g, d),
        1 => univariate(g, d),
        2 => bivariate(g, d),
        3 => matrix(g, d),
        4 => equations(g, fit.ok_or("run the model first")?),
        5 => residuals(g, fit.ok_or("run the model first")?),
        _ => intervals(g, fit.ok_or("run the model first")?),
    }
}

fn exploratory(g: &G, d: &Dataset) -> Result<Drawn, String> {
    let (y, x) = (col(d, &g.y)?, col(d, &g.x)?);
    let n = y.len();
    let colr = groups(d, &g.color).filter(|(_, l)| l.len() <= NS);
    let mut table = vec![vec![g.x.clone(), g.y.clone(), "unit or group".into()]];
    let draw;
    let mut nunits = 0;
    match g.sub {
        0 | 1 => {
            let (u, labs) = units(d, &g.group).map_err(|_| "choose the filter variable (the unit ID)".to_string())?;
            nunits = labs.len();
            let one = g.sub == 0;
            let k = g.unit.min(labs.len().saturating_sub(1));
            let keep: Vec<bool> = (0..n).map(|i| !one || u[i] == k).collect();
            let mut p = Plot::new(range((0..n).filter(|&i| keep[i]).map(|i| x[i])), range((0..n).filter(|&i| keep[i]).map(|i| y[i])));
            p.axes(&g.x, &g.y, None);
            for unit in 0..labs.len() {
                if one && unit != k {
                    continue;
                }
                let mut pts: Vec<(f64, f64)> = (0..n).filter(|&i| u[i] == unit).map(|i| (x[i], y[i])).collect();
                pts.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
                let ck = colr.as_ref().map(|(ci, _)| ci[(0..n).find(|&i| u[i] == unit).unwrap()]);
                let tip = format!("{} {}", g.group, labs[unit]);
                p.line(&pts, if one { Some(ck.unwrap_or(0)) } else { ck }, &tip, !one);
                if one {
                    for (a, b) in &pts {
                        p.marker(*a, *b, ck.unwrap_or(0), &format!("{tip}: {} = {}, {} = {}", g.x, num(*a), g.y, num(*b)));
                        table.push(vec![num(*a), num(*b), labs[unit].clone()]);
                    }
                }
            }
            if let Some((_, cl)) = &colr {
                p.legend = cl.iter().enumerate().map(|(k, l)| (k, format!("{} = {l}", g.color), true)).collect();
            }
            let title = if one { format!("{} against {}: {} {} ({} of {})", g.y, g.x, g.group, labs[k], k + 1, labs.len()) } else { format!("{} against {}, one line for each {}", g.y, g.x, g.group) };
            draw = (p.finish(&title), title);
        }
        2 => {
            let gr = groups(d, &g.group);
            let (gi, gl) = gr.clone().unwrap_or((vec![0; n], vec!["all records".into()]));
            if gl.len() > NS {
                return Err(format!("{} has {} values; choose an overlay variable with at most {NS}", g.group, gl.len()));
            }
            let all: Vec<Vec<(f64, f64, usize)>> = (0..gl.len()).map(|k| means_by_x(x, y, &(0..n).map(|i| gi[i] == k).collect::<Vec<_>>())).collect();
            let mut p = Plot::new(range(all.iter().flatten().map(|v| v.0)), range(all.iter().flatten().map(|v| v.1)));
            p.axes(&g.x, &format!("mean of {}", g.y), None);
            for (k, m) in all.iter().enumerate() {
                let pts: Vec<(f64, f64)> = m.iter().map(|v| (v.0, v.1)).collect();
                p.line(&pts, Some(k), &gl[k], false);
                for (a, b, c) in m {
                    p.marker(*a, *b, k, &format!("{}: {} = {}, mean {} = {} ({c} records)", gl[k], g.x, num(*a), g.y, num(*b)));
                    table.push(vec![num(*a), num(*b), gl[k].clone()]);
                }
            }
            if gr.is_some() {
                p.legend = gl.iter().enumerate().map(|(k, l)| (k, format!("{} = {l}", g.group), true)).collect();
            }
            let title = format!("Mean {} against {}{}", g.y, g.x, if gr.is_some() { format!(" by {}", g.group) } else { String::new() });
            draw = (p.finish(&title), title);
        }
        _ => {
            let mut p = Plot::new(range(x.iter().copied()), range(y.iter().copied()));
            p.axes(&g.x, &g.y, None);
            for i in 0..n {
                let k = colr.as_ref().map(|(c, _)| c[i]).unwrap_or(0);
                p.marker(x[i], y[i], k, &format!("{} = {}, {} = {}", g.x, num(x[i]), g.y, num(y[i])));
            }
            if let Some((_, cl)) = &colr {
                p.legend = cl.iter().enumerate().map(|(k, l)| (k, format!("{} = {l}", g.color), false)).collect();
            }
            let title = format!("{} at each value of {}", g.y, g.x);
            draw = (p.finish(&title), title);
        }
    }
    Ok(Drawn { svg: draw.0, title: draw.1, table, units: nunits })
}

fn univariate(g: &G, d: &Dataset) -> Result<Drawn, String> {
    let xv = col(d, &g.x)?;
    let mut table = vec![vec![g.x.clone(), "records".into()]];
    if g.sub == 2 {
        let mut v: Vec<f64> = xv.iter().copied().filter(|x| x.is_finite()).collect();
        if v.is_empty() {
            return Err(format!("{} has no values", g.x));
        }
        v.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let nb = if g.bins > 0 { g.bins } else { ((v.len() as f64).log2().ceil() as usize + 1).clamp(5, 40) };
        let (lo, hi) = (v[0], v[v.len() - 1]);
        let wd = if hi > lo { (hi - lo) / nb as f64 } else { 1.0 };
        let mut c = vec![0usize; nb];
        for x in &v {
            c[(((x - lo) / wd) as usize).min(nb - 1)] += 1;
        }
        let mut p = Plot::new((lo, lo + wd * nb as f64), (0.0, *c.iter().max().unwrap() as f64));
        p.y0 = 0.0;
        p.axes(&g.x, "records", None);
        for (k, cnt) in c.iter().enumerate() {
            let (a, b) = (lo + wd * k as f64, lo + wd * (k + 1) as f64);
            let (x0, x1, yt, yb) = (p.px(a), p.px(b), p.py(*cnt as f64), p.py(0.0));
            p.s += &format!("<rect x='{x0:.1}' y='{yt:.1}' width='{:.1}' height='{:.1}' class='g-s1 g-bar'><title>{} to {}: {cnt} records</title></rect>", (x1 - x0).max(0.5), (yb - yt).max(0.0), num(a), num(b));
            table.push(vec![format!("{} to {}", num(a), num(b)), cnt.to_string()]);
        }
        let title = format!("Histogram of {}", g.x);
        return Ok(Drawn { svg: p.finish(&title), title, table, units: 0 });
    }
    let (gi, gl) = groups(d, &g.x).ok_or("choose a variable")?;
    if gl.len() > 40 {
        return Err(format!("{} has {} distinct values; a histogram shows it better", g.x, gl.len()));
    }
    let mut c = vec![0usize; gl.len()];
    for k in &gi {
        c[*k] += 1;
    }
    for (k, l) in gl.iter().enumerate() {
        table.push(vec![l.clone(), c[k].to_string()]);
    }
    let tot: usize = c.iter().sum();
    if g.sub == 1 {
        if gl.len() > NS {
            return Err(format!("{} has {} values; a pie chart shows at most {NS} (use the bar chart)", g.x, gl.len()));
        }
        let mut p = Plot::new((0.0, 1.0), (0.0, 1.0));
        let (cx, cy, r) = (ML + (W - ML - MR) / 2.0, MT + (H - MT - MB) / 2.0 + 10.0, (H - MT - MB) / 2.0);
        let mut a0 = -std::f64::consts::FRAC_PI_2;
        for (k, cnt) in c.iter().enumerate() {
            let a1 = a0 + *cnt as f64 / tot as f64 * std::f64::consts::TAU;
            let large = if a1 - a0 > std::f64::consts::PI { 1 } else { 0 };
            let (x0, y0, x1, y1) = (cx + r * a0.cos(), cy + r * a0.sin(), cx + r * a1.cos(), cy + r * a1.sin());
            let pct = 100.0 * *cnt as f64 / tot as f64;
            p.s += &format!("<path d='M{cx:.1},{cy:.1} L{x0:.1},{y0:.1} A{r},{r} 0 {large} 1 {x1:.1},{y1:.1} Z' class='g-s{} g-bar'><title>{} = {}: {cnt} records ({pct:.1}%)</title></path>", k + 1, g.x, gl[k]);
            let am = (a0 + a1) / 2.0;
            if pct >= 4.0 {
                p.s += &format!("<text x='{:.1}' y='{:.1}' class='g-legend' text-anchor='middle'>{pct:.0}%</text>", cx + (r + 16.0) * am.cos(), cy + (r + 16.0) * am.sin() + 4.0);
            }
            a0 = a1;
        }
        p.legend = gl.iter().enumerate().map(|(k, l)| (k, format!("{} = {l}", g.x), false)).collect();
        // squares for the slices' colors (no line)
        let title = format!("{} ({tot} records)", g.x);
        return Ok(Drawn { svg: p.finish(&title), title, table, units: 0 });
    }
    let mut p = Plot::new((-0.5, gl.len() as f64 - 0.5), (0.0, *c.iter().max().unwrap_or(&1) as f64));
    p.x0 = -0.5;
    p.x1 = gl.len() as f64 - 0.5;
    p.y0 = 0.0;
    p.axes(&g.x, "records", Some(&gl));
    let bw = p.w / gl.len() as f64 * 0.7;
    for (k, cnt) in c.iter().enumerate() {
        let (xc, yt, yb) = (p.px(k as f64), p.py(*cnt as f64), p.py(0.0));
        p.s += &format!("<rect x='{:.1}' y='{yt:.1}' width='{bw:.1}' height='{:.1}' rx='3' class='g-s1 g-bar'><title>{} = {}: {cnt} records</title></rect>", xc - bw / 2.0, (yb - yt).max(0.0), g.x, gl[k]);
        p.s += &format!("<text x='{xc:.1}' y='{:.1}' class='g-legend' text-anchor='middle'>{cnt}</text>", yt - 5.0);
    }
    let title = format!("{} ({tot} records)", g.x);
    Ok(Drawn { svg: p.finish(&title), title, table, units: 0 })
}

fn bivariate(g: &G, d: &Dataset) -> Result<Drawn, String> {
    let (y, x) = (col(d, &g.y)?, col(d, &g.x)?);
    let n = y.len();
    let mut table = vec![vec![g.x.clone(), g.y.clone(), "group".into()]];
    if g.sub == 3 {
        let (gi, gl) = groups(d, &g.x).ok_or("choose X")?;
        if gl.len() > 30 {
            return Err(format!("{} has {} distinct values; box plots need a variable with few", g.x, gl.len()));
        }
        let mut p = Plot::new((-0.5, gl.len() as f64 - 0.5), range(y.iter().copied()));
        p.x0 = -0.5;
        p.x1 = gl.len() as f64 - 0.5;
        p.axes(&g.x, &g.y, Some(&gl));
        let bw = (p.w / gl.len() as f64 * 0.5).min(60.0);
        table = vec![vec![g.x.clone(), "n".into(), "minimum".into(), "lower quartile".into(), "median".into(), "upper quartile".into(), "maximum".into()]];
        for k in 0..gl.len() {
            let mut v: Vec<f64> = (0..n).filter(|&i| gi[i] == k && y[i].is_finite()).map(|i| y[i]).collect();
            if v.is_empty() {
                continue;
            }
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let (q1, md, q3) = (quantile(&v, 0.25), quantile(&v, 0.5), quantile(&v, 0.75));
            let iqr = q3 - q1;
            let lo = v.iter().copied().find(|t| *t >= q1 - 1.5 * iqr).unwrap_or(v[0]);
            let hi = v.iter().rev().copied().find(|t| *t <= q3 + 1.5 * iqr).unwrap_or(v[v.len() - 1]);
            let xc = p.px(k as f64);
            let tip = format!("{} = {}: n {}, median {}, quartiles {} and {}", g.x, gl[k], v.len(), num(md), num(q1), num(q3));
            p.s += &format!("<g><title>{}</title><line x1='{xc:.1}' x2='{xc:.1}' y1='{:.1}' y2='{:.1}' class='g-ci'/><line x1='{xc:.1}' x2='{xc:.1}' y1='{:.1}' y2='{:.1}' class='g-ci'/><rect x='{:.1}' y='{:.1}' width='{bw:.1}' height='{:.1}' class='g-box'/><line x1='{:.1}' x2='{:.1}' y1='{:.1}' y2='{:.1}' class='g-ci' style='stroke-width:2.5'/></g>", esc(&tip), p.py(hi), p.py(q3), p.py(q1), p.py(lo), xc - bw / 2.0, p.py(q3), (p.py(q1) - p.py(q3)).max(1.0), xc - bw / 2.0, xc + bw / 2.0, p.py(md), p.py(md));
            for t in v.iter().filter(|t| **t < lo || **t > hi) {
                p.marker(k as f64, *t, 0, &format!("{} = {}: {} = {}", g.x, gl[k], g.y, num(*t)));
            }
            table.push(vec![gl[k].clone(), v.len().to_string(), num(v[0]), num(q1), num(md), num(q3), num(v[v.len() - 1])]);
        }
        let title = format!("{} by {}", g.y, g.x);
        return Ok(Drawn { svg: p.finish(&title), title, table, units: 0 });
    }
    let gr = groups(d, &g.group);
    let (gi, gl) = gr.clone().unwrap_or((vec![0; n], vec!["all records".into()]));
    if gl.len() > NS {
        return Err(format!("{} has {} values; choose a marking variable with at most {NS}", g.group, gl.len()));
    }
    let mut p = Plot::new(range(x.iter().copied()), range(y.iter().copied()));
    p.axes(&g.x, &g.y, None);
    for k in 0..gl.len() {
        if g.sub == 0 || g.sub == 2 {
            for i in (0..n).filter(|&i| gi[i] == k) {
                p.marker(x[i], y[i], k, &format!("{}{} = {}, {} = {}", if gr.is_some() { format!("{} = {}: ", g.group, gl[k]) } else { String::new() }, g.x, num(x[i]), g.y, num(y[i])));
            }
        }
        if g.sub == 1 || g.sub == 2 {
            let m = means_by_x(x, y, &(0..n).map(|i| gi[i] == k).collect::<Vec<_>>());
            let pts: Vec<(f64, f64)> = m.iter().map(|v| (v.0, v.1)).collect();
            p.line(&pts, Some(k), &format!("mean of {}{}", g.y, if gr.is_some() { format!(", {} = {}", g.group, gl[k]) } else { String::new() }), false);
            for (a, b, c) in &m {
                if g.sub == 1 {
                    p.marker(*a, *b, k, &format!("{} = {}: mean {} = {} ({c} records)", g.x, num(*a), g.y, num(*b)));
                }
                table.push(vec![num(*a), num(*b), gl[k].clone()]);
            }
        }
    }
    if gr.is_some() {
        p.legend = gl.iter().enumerate().map(|(k, l)| (k, format!("{} = {l}", g.group), g.sub != 0)).collect();
    }
    let title = format!("{} against {}{}", g.y, g.x, if gr.is_some() { format!(" by {}", g.group) } else { String::new() });
    Ok(Drawn { svg: p.finish(&title), title, table, units: 0 })
}

fn matrix(g: &G, d: &Dataset) -> Result<Drawn, String> {
    let v: Vec<&String> = g.vars.iter().take(6).collect();
    if v.len() < 2 {
        return Err("tick two to six variables".into());
    }
    let k = v.len();
    let cols: Vec<&[f64]> = v.iter().map(|n| col(d, n)).collect::<Result<_, _>>()?;
    let (gw, gh) = ((W - 60.0) / k as f64, (H - 60.0) / k as f64);
    let mut out = String::new();
    for a in 0..k {
        for b in 0..k {
            let (left, top) = (40.0 + b as f64 * gw, 40.0 + a as f64 * gh);
            let mut p = Plot::at(range(cols[b].iter().copied()), range(cols[a].iter().copied()), left + 4.0, top + 4.0, gw - 8.0, gh - 8.0);
            out += &format!("<rect x='{left:.1}' y='{top:.1}' width='{gw:.1}' height='{gh:.1}' fill='none' class='g-grid'/>");
            if a == b {
                out += &format!("<text x='{:.1}' y='{:.1}' class='g-label' text-anchor='middle'>{}</text>", left + gw / 2.0, top + gh / 2.0 + 4.0, esc(v[a]));
                continue;
            }
            for i in 0..cols[a].len() {
                let (cx, cy) = (p.px(cols[b][i]), p.py(cols[a][i]));
                if cx.is_finite() && cy.is_finite() {
                    p.s += &format!("<circle cx='{cx:.1}' cy='{cy:.1}' r='2' class='g-s1' style='opacity:.6'/>");
                }
            }
            out += &p.s;
        }
    }
    let title = format!("Scatter-plot matrix of {}", v.iter().map(|s| s.as_str()).collect::<Vec<_>>().join(", "));
    let svg = format!("<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 {W} {H}' class='graph' role='img' aria-label='{}'><style>{STYLE}</style><text x='40' y='22' class='g-title'>{}</text>{out}</svg>", esc(&title), esc(&title));
    let mut table = vec![vec!["".to_string()]];
    table[0].extend(v.iter().map(|s| s.to_string()));
    for a in 0..k {
        let mut row = vec![v[a].clone()];
        for b in 0..k {
            row.push(num(corr(cols[a], cols[b])));
        }
        table.push(row);
    }
    Ok(Drawn { svg, title, table, units: 0 })
}

fn corr(a: &[f64], b: &[f64]) -> f64 {
    let p: Vec<(f64, f64)> = a.iter().zip(b).filter(|(x, y)| x.is_finite() && y.is_finite()).map(|(x, y)| (*x, *y)).collect();
    let n = p.len() as f64;
    let (ma, mb) = (p.iter().map(|v| v.0).sum::<f64>() / n, p.iter().map(|v| v.1).sum::<f64>() / n);
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for (x, y) in &p {
        sab += (x - ma) * (y - mb);
        saa += (x - ma).powi(2);
        sbb += (y - mb).powi(2);
    }
    sab / (saa * sbb).sqrt()
}

// ------------------------------------------------------------------------------------------
// model-based graphs

/// the outcome scale of the linear predictor
fn response(fit: &Fit, eta: f64) -> f64 {
    if fit.kind.starts_with("linear") {
        return eta;
    }
    match fit.spec.model.as_str() {
        "binary" => rustmix_core::math::link_cdf(fit.link, eta),
        "count" => eta.exp(),
        _ => eta,
    }
}

fn outcome_label(fit: &Fit) -> String {
    let y = fit.spec.dependent.first().cloned().unwrap_or_default();
    match fit.spec.model.as_str() {
        "binary" => format!("predicted probability ({y})"),
        "count" => format!("predicted rate ({y})"),
        "ordinal" | "nominal" => format!("linear predictor ({y})"),
        _ => format!("predicted {y}"),
    }
}

fn equations(g: &G, fit: &Fit) -> Result<Drawn, String> {
    if matches!(fit.spec.model.as_str(), "ordinal" | "nominal") {
        return Err("model equations are drawn for continuous, binary and count outcomes".into());
    }
    let ds = &fit.design;
    let xi = ds.xnames.iter().position(|n| n == &g.x).ok_or("choose the predictor for the horizontal axis")?;
    let p = ds.xnames.len();
    let beta = &fit.theta[..p];
    let base: Vec<f64> = (0..p).map(|k| if ds.xnames[k].eq_ignore_ascii_case("intercept") { 1.0 } else if g.at_mean { mean(&ds.x[k]) } else { 0.0 }).collect();
    let (lo, hi) = range(ds.x[xi].iter().copied());
    let grid: Vec<f64> = (0..=40).map(|t| lo + (hi - lo) * t as f64 / 40.0).collect();
    let eta = |xv: f64, set: &[(usize, f64)]| -> f64 {
        (0..p)
            .map(|k| {
                let v = if k == xi { xv } else { set.iter().find(|s| s.0 == k).map(|s| s.1).unwrap_or(base[k]) };
                beta[k] * v
            })
            .sum()
    };
    let mut lines: Vec<(String, Vec<(f64, f64)>, Option<usize>)> = Vec::new();
    let level2 = fit.spec.level2id.first().cloned().unwrap_or_default();
    let mut legend = true;
    if !g.group.is_empty() && g.group == level2 {
        // a line for each unit: the fixed part plus the unit's EB estimates
        if fit.eb_mean.is_empty() || fit.q == 0 {
            return Err("unit lines need the random effects' EB estimates".into());
        }
        let q = fit.q;
        for (j, id) in fit.unit_ids.iter().enumerate() {
            let pts = grid
                .iter()
                .map(|xv| {
                    let mut e = eta(*xv, &[]);
                    for r in 0..q {
                        let nm = &fit.rnames[r];
                        let z = if nm.eq_ignore_ascii_case("intercept") { 1.0 } else if nm == &g.x { *xv } else { ds.xnames.iter().position(|n| n == nm).map(|k| base[k]).unwrap_or(0.0) };
                        e += z * fit.eb_mean[j * q + r];
                    }
                    (*xv, response(fit, e))
                })
                .collect();
            lines.push((format!("{level2} {}", fmtnum(*id)), pts, None));
        }
        legend = false;
    } else if !g.group.is_empty() {
        let k = ds.xnames.iter().position(|n| n == &g.group).ok_or("the marking variable must be a predictor or the level-2 ID")?;
        let mut vals: Vec<f64> = ds.x[k].iter().copied().filter(|v| v.is_finite()).collect();
        vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
        vals.dedup();
        if vals.len() > NS {
            let (a, b) = (vals[0], vals[vals.len() - 1]);
            vals = vec![a, (a + b) / 2.0, b];
        }
        for (c, v) in vals.iter().enumerate() {
            lines.push((format!("{} = {}", g.group, num(*v)), grid.iter().map(|xv| (*xv, response(fit, eta(*xv, &[(k, *v)])))).collect(), Some(c)));
        }
    } else {
        lines.push(("model".into(), grid.iter().map(|xv| (*xv, response(fit, eta(*xv, &[])))).collect(), Some(0)));
        legend = false;
    }
    let mut pl = Plot::new((lo, hi), range(lines.iter().flat_map(|l| l.1.iter().map(|v| v.1))));
    let yl = outcome_label(fit);
    pl.axes(&g.x, &yl, None);
    let mut table = vec![vec![g.x.clone()]];
    table[0].extend(lines.iter().map(|l| l.0.clone()));
    for (lab, pts, k) in &lines {
        pl.line(pts, *k, lab, k.is_none());
    }
    for t in (0..grid.len()).step_by(5) {
        let mut row = vec![num(grid[t])];
        row.extend(lines.iter().map(|l| num(l.1[t].1)));
        table.push(row);
    }
    if legend {
        pl.legend = lines.iter().filter_map(|l| l.2.map(|k| (k, l.0.clone(), true))).collect();
    }
    let rest = if g.at_mean { "other predictors at their means" } else { "other predictors at 0" };
    let title = format!("Model equation: {yl} against {}, {rest}", g.x);
    Ok(Drawn { svg: pl.finish(&title), title, table, units: 0 })
}

/// each record's level-2 (and level-3) unit number, in the order of the EB estimates
fn record_units(fit: &Fit) -> (Vec<usize>, Vec<usize>) {
    let ds = &fit.design;
    let n = ds.y.len();
    let (mut u2, mut u3) = (vec![0; n], vec![0; n]);
    let (mut a, mut b) = (0usize, 0usize);
    for i in 0..n {
        if i > 0 {
            let new3 = ds.id3.as_ref().map(|v| v[i] != v[i - 1]).unwrap_or(false);
            if new3 {
                b += 1;
            }
            if new3 || ds.id2[i] != ds.id2[i - 1] {
                a += 1;
            }
        }
        u2[i] = a;
        u3[i] = b;
    }
    (u2, u3)
}

fn residuals(g: &G, fit: &Fit) -> Result<Drawn, String> {
    if !fit.kind.starts_with("linear") || fit.eb_mean.is_empty() {
        return Err("residual plots are drawn for continuous outcomes (two or three levels)".into());
    }
    let ds = &fit.design;
    let n = ds.y.len();
    let p = ds.xnames.len();
    let (u2, u3) = record_units(fit);
    let (q, q3) = (fit.q, if fit.levels == 3 { fit.q3 } else { 0 });
    let s1 = fit.vnames.iter().position(|v| v.ends_with("(1)")).map(|k| fit.theta[fit.nf + k]).unwrap_or(1.0);
    let mut fitted = vec![0.0; n];
    let mut res = vec![0.0; n];
    for i in 0..n {
        let mut e: f64 = (0..p).map(|k| ds.x[k][i] * fit.theta[k]).sum::<f64>() + ds.off[i];
        for r in 0..q {
            e += ds.z2[r][i] * fit.eb_mean[u2[i] * q + r];
        }
        for r in 0..q3 {
            if !fit.eb3_mean.is_empty() {
                e += ds.z3[r][i] * fit.eb3_mean[u3[i] * q3 + r];
            }
        }
        fitted[i] = e;
        res[i] = (ds.y[i] - e) / if g.raw { 1.0 } else { s1.max(1e-300).sqrt() };
    }
    let gr = if g.group.is_empty() { None } else { Some(g.group.clone()) };
    let gvals: Option<(Vec<usize>, Vec<String>)> = gr.as_ref().and_then(|nm| {
        let col: Vec<f64> = ds.xnames.iter().position(|x| x == nm).map(|k| ds.x[k].clone()).or_else(|| if fit.spec.level2id.first() == Some(nm) { Some(ds.id2.clone()) } else { None })?;
        let mut labs: Vec<f64> = col.iter().copied().filter(|v| v.is_finite()).collect();
        labs.sort_by(|a, b| a.partial_cmp(b).unwrap());
        labs.dedup();
        Some((col.iter().map(|v| labs.iter().position(|l| l == v).unwrap_or(0)).collect(), labs.iter().map(|v| fmtnum(*v)).collect()))
    });
    let mut note = String::new();
    let gvals = match gvals {
        Some((_, l)) if l.len() > NS => {
            note = format!(" ({} has {} values: not marked)", g.group, l.len());
            None
        }
        v => v,
    };
    let mut pl = Plot::new(range(fitted.iter().copied()), range(res.iter().copied()));
    let yl = if g.raw { "residual" } else { "standardized residual" };
    pl.axes("predicted value (fixed part + EB estimates)", yl, None);
    let z = pl.py(0.0);
    pl.s += &format!("<line x1='{}' x2='{}' y1='{z:.1}' y2='{z:.1}' class='g-zero'/>", pl.left, pl.left + pl.w);
    for i in 0..n {
        let k = gvals.as_ref().map(|(c, _)| c[i]).unwrap_or(0);
        pl.marker(fitted[i], res[i], k, &format!("record {}: predicted {}, {yl} {}", i + 1, num(fitted[i]), num(res[i])));
    }
    if let Some((_, l)) = &gvals {
        pl.legend = l.iter().enumerate().map(|(k, v)| (k, format!("{} = {v}", g.group), false)).collect();
    }
    let mut table = vec![vec!["record".to_string(), "predicted".into(), yl.into()]];
    for i in 0..n.min(500) {
        table.push(vec![(i + 1).to_string(), num(fitted[i]), num(res[i])]);
    }
    let title = format!("{} of {} against predicted values{note}", if g.raw { "Residuals" } else { "Standardized residuals" }, fit.spec.dependent.first().cloned().unwrap_or_default());
    Ok(Drawn { svg: pl.finish(&title), title, table, units: 0 })
}

fn intervals(g: &G, fit: &Fit) -> Result<Drawn, String> {
    let three = g.level == 3 && !fit.eb3_mean.is_empty();
    let (m, c, q, ids, names) = if three { (&fit.eb3_mean, &fit.eb3_cov, fit.q3, &fit.unit3_ids, &fit.r3names) } else { (&fit.eb_mean, &fit.eb_cov, fit.q, &fit.unit_ids, &fit.rnames) };
    if m.is_empty() || q == 0 {
        return Err("the model has no EB estimates at this level".into());
    }
    let r = g.effect.min(q - 1);
    let mut pts: Vec<(f64, f64, f64)> = (0..ids.len()).map(|j| (ids[j], m[j * q + r], c[j * q * q + r + r * q].max(0.0).sqrt())).collect();
    pts.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
    let nu = pts.len();
    let mut pl = Plot::new((0.0, nu as f64 + 1.0), range(pts.iter().flat_map(|v| [v.1 - 1.96 * v.2, v.1 + 1.96 * v.2])));
    let unit = if three { fit.spec.level3id.first() } else { fit.spec.level2id.first() }.cloned().unwrap_or_default();
    pl.axes(&format!("{unit} units, ordered by their estimates"), &format!("EB estimate of {}", names[r]), None);
    let z = pl.py(0.0);
    pl.s += &format!("<line x1='{}' x2='{}' y1='{z:.1}' y2='{z:.1}' class='g-zero'/>", pl.left, pl.left + pl.w);
    let mut table = vec![vec![unit.clone(), "estimate".into(), "lower".into(), "upper".into()]];
    // with many units: hairlines and small dots
    let many = nu > 80;
    let lw = if many { (pl.w / nu as f64 * 0.6).clamp(0.4, 1.5) } else { 1.5 };
    for (k, (id, e, s)) in pts.iter().enumerate() {
        let x = pl.px(k as f64 + 1.0);
        let tip = format!("{unit} {}: {} (95% interval {} to {})", fmtnum(*id), num(*e), num(e - 1.96 * s), num(e + 1.96 * s));
        pl.s += &format!("<g><title>{}</title><line x1='{x:.1}' x2='{x:.1}' y1='{:.1}' y2='{:.1}' class='g-ci' style='stroke-width:{lw:.2}'/></g>", esc(&tip), pl.py(e - 1.96 * s), pl.py(e + 1.96 * s));
        if many {
            pl.s += &format!("<circle cx='{x:.1}' cy='{:.1}' r='1.6' class='g-s1'><title>{}</title></circle>", pl.py(*e), esc(&tip));
        } else {
            pl.marker(k as f64 + 1.0, *e, 0, &tip);
        }
        table.push(vec![fmtnum(*id), num(*e), num(e - 1.96 * s), num(e + 1.96 * s)]);
    }
    let title = format!("95% intervals of the {unit} units' EB estimates of {}", names[r]);
    Ok(Drawn { svg: pl.finish(&title), title, table, units: 0 })
}
