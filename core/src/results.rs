//! SuperMix's results files (Manual 3.5), in the layouts its engines write: for categorical
//! models name.est (estimates), name.ba2 (empirical Bayes means and posterior variances),
//! name_res2.bay2 (EB means and posterior covariances, one row per unit) and name_params.acm (the
//! covariance matrix of the estimates, then their standard errors); for continuous models
//! name.EST, name.BA2 (two-level models), name_fixed.acm and name_random.acm (the continuous
//! engine names them in upper case). Lines end in CR-LF.

use crate::fit::Fit;
use crate::mat::Mat;

/// Fortran's G15.6 edit descriptor (as SuperMix writes the .acm files)
pub fn fortran_g(v: f64, w: usize, d: i32) -> String {
    let a = v.abs();
    if v != 0.0 && (a < 0.1 || a >= 10f64.powi(d)) {
        let mut e = a.log10().floor() as i32 + 1;
        let mut m = a / 10f64.powi(e);
        if (m * 10f64.powi(d)).round() / 10f64.powi(d) >= 1.0 {
            m /= 10.0;
            e += 1;
        }
        let s = format!("{}0.{:0width$}E{}{:02}", if v < 0.0 { "-" } else { "" }, (m * 10f64.powi(d)).round() as i64, if e < 0 { "-" } else { "+" }, e.abs(), width = d as usize);
        format!("{:>w$}", s, w = w)
    } else {
        let k = if v == 0.0 { 0 } else { a.log10().floor() as i32 + 1 };
        let dec = (d - k).max(0) as usize;
        format!("{:>w$}    ", format!("{:.*}", dec, v), w = w - 4)
    }
}

fn crlf(lines: &[String]) -> String {
    let mut s = String::new();
    for l in lines {
        s += l;
        s += "\r\n";
    }
    s
}

fn strip_cat(s: &str) -> String {
    // "intercept_1" -> "intercept" (the category suffix SuperMix's file doesn't show)
    match s.rfind('_') {
        Some(i) if s[i + 1..].chars().all(|c| c.is_ascii_digit() || c == '.' || c == '-') && i + 1 < s.len() => s[..i].to_string(),
        _ => s.to_string(),
    }
}

fn acm(v: &Mat) -> Vec<String> {
    let k = v.r;
    let mut out = Vec::new();
    for i in 0..k {
        let g: Vec<String> = (0..=i).map(|j| fortran_g(v[(i, j)], 15, 6)).collect();
        for ch in g.chunks(10) {
            out.push(ch.concat());
        }
    }
    out
}

/// the results files for a fit: (file name, contents)
pub fn results_files(fit: &Fit, stem: &str) -> Vec<(String, String)> {
    if fit.kind != "categorical" {
        return linear_files(fit, stem);
    }
    let nf = fit.nf;
    let isth: Vec<bool> = fit.fnames.iter().take(nf).map(|n| n.starts_with("Threshold")).collect();
    let nm: Vec<String> = fit.fnames.iter().take(nf).map(|n| strip_cat(n)).collect();
    let q = fit.q;
    let mut names = Vec::new();
    let mut vals = Vec::new();
    for k in 0..nf {
        if !isth[k] {
            names.push(nm[k].clone());
            vals.push(fit.theta[k]);
        }
    }
    names.push("ScalFac".into());
    vals.push(1.0);
    let mut k = nf;
    for r in 0..q {
        for s in 0..=r {
            names.push(format!("VarCov({:2},{:2}) Level-2", r + 1, s + 1));
            vals.push(fit.theta[k]);
            k += 1;
        }
    }
    for k in 0..nf {
        if isth[k] {
            names.push(nm[k].clone());
            vals.push(fit.theta[k]);
        }
    }
    let est: Vec<String> = names.iter().zip(&vals).map(|(n, v)| format!(" {:<24}{:19.6}", n, v)).collect();
    let jn = fit.j;
    let rn: Vec<String> = fit.rnames.iter().map(|n| strip_cat(n)).collect();
    let have_eb = fit.eb_mean.len() == jn * q && fit.eb_cov.len() == jn * q * q && q > 0;
    let jn = if have_eb { jn } else { 0 };
    let mut ba2 = Vec::new();
    for j in 0..jn {
        for r in 0..q {
            ba2.push(format!("{:15.2}{:8}{:13.7}{:13.7}  {:<16}", fit.unit_ids[j], r + 1, fit.eb_mean[j * q + r], fit.eb_cov[j * q * q + r + r * q], rn[r]));
        }
    }
    let mut hdr = "     Level-3 ID     Level-2 ID".to_string();
    for r in 0..q {
        hdr += &format!("       Uij{:02}   ", r + 1);
    }
    for r in 0..q {
        for s in 0..=r {
            hdr += &format!("     Cov({:02},{:02})", r + 1, s + 1);
        }
    }
    let mut bay = vec![hdr];
    for j in 0..jn {
        let mut l = format!("{:15.2}{:15.2}", 1.0, fit.unit_ids[j]);
        for r in 0..q {
            l += &format!("{:15.6}", fit.eb_mean[j * q + r]);
        }
        for r in 0..q {
            for s in 0..=r {
                l += &format!("{:15.6}", fit.eb_cov[j * q * q + s * q + r]);
            }
        }
        bay.push(l);
    }
    let v = &fit.vcov_free;
    let mut a = acm(v);
    a.push(String::new());
    a.push("    Parameter Number    Standard Deviation".into());
    a.push("    ----------------    ------------------".into());
    for i in 0..v.r {
        a.push(format!("{:14}{:25.5}", i + 1, v[(i, i)].max(0.0).sqrt()));
    }
    let mut out = vec![(format!("{stem}.est"), crlf(&est))];
    if have_eb {
        out.push((format!("{stem}.ba2"), crlf(&ba2)));
        out.push((format!("{stem}_res2.bay2"), crlf(&bay)));
    }
    out.push((format!("{stem}_params.acm"), crlf(&a)));
    out
}

fn linear_files(fit: &Fit, stem: &str) -> Vec<(String, String)> {
    let mut est: Vec<String> = fit.fnames.iter().zip(&fit.theta).map(|(n, v)| format!(" {:<24}{:9.5}", n, v)).collect();
    est.push(format!(" {:<24}{:8.5}", "ScalFac", 1.0));
    let nf = fit.nf;
    let keep: Vec<usize> = (0..fit.fnames.len()).filter(|k| !fit.aliased_fixed.contains(k)).collect();
    let _ = nf;
    let vb = &fit.vcov_fixed;
    let fixed = acm(vb);
    let nv = fit.vcov_var.r;
    let free: Vec<usize> = (0..nv).filter(|i| fit.vcov_var[(*i, *i)] > 0.0).collect();
    let mut vr = Mat::zeros(free.len(), free.len());
    for (a, i) in free.iter().enumerate() {
        for (b, j) in free.iter().enumerate() {
            vr[(a, b)] = fit.vcov_var[(*i, *j)];
        }
    }
    let random = acm(&vr);
    let _ = keep;
    let mut out = vec![(format!("{stem}.EST"), crlf(&est))];
    // SuperMix's continuous engine: name.BA2, F15.2, I10, G15.5, G15.5, 2X, A16 per unit and effect
    let q = fit.q;
    if q > 0 && !fit.eb_mean.is_empty() && fit.levels == 3 {
        // three-level models: the level-2 units only, F15.2 (level-3 ID), F15.2 (level-2 ID),
        // I8 (records), I8 (effect), G15.5, G15.5, 2X, A16
        let mut ba2 = Vec::new();
        let mut k = 0;
        let mut left = fit.n_per3.first().copied().unwrap_or(0);
        for (j, id) in fit.unit_ids.iter().enumerate() {
            while left == 0 && k + 1 < fit.n_per3.len() {
                k += 1;
                left = fit.n_per3[k];
            }
            left = left.saturating_sub(1);
            let id3 = fit.unit3_ids.get(k).copied().unwrap_or(0.0);
            for r in 0..q {
                ba2.push(format!("{:15.2}{:15.2}{:8}{:8}{}{}  {:<16}", id3, id, fit.n_per2.get(j).copied().unwrap_or(0), r + 1, fortran_g(fit.eb_mean[j * q + r], 15, 5), fortran_g(fit.eb_cov[j * q * q + r + r * q], 15, 5), fit.rnames[r]));
            }
        }
        out.push((format!("{stem}.BA2"), crlf(&ba2)));
        // and the level-3 units: name.BA3, F15.2, I10, G15.5, G15.5, 2X, A16
        let q3 = fit.q3;
        if q3 > 0 && !fit.eb3_mean.is_empty() {
            let mut ba3 = Vec::new();
            for (k, id) in fit.unit3_ids.iter().enumerate() {
                for r in 0..q3 {
                    ba3.push(format!("{:15.2}{:10}{}{}  {:<16}", id, r + 1, fortran_g(fit.eb3_mean[k * q3 + r], 15, 5), fortran_g(fit.eb3_cov[k * q3 * q3 + r + r * q3], 15, 5), fit.r3names[r]));
                }
            }
            out.push((format!("{stem}.BA3"), crlf(&ba3)));
        }
    } else if q > 0 && !fit.eb_mean.is_empty() {
        let mut ba2 = Vec::new();
        for (j, id) in fit.unit_ids.iter().enumerate() {
            for r in 0..q {
                ba2.push(format!("{:15.2}{:10}{}{}  {:<16}", id, r + 1, fortran_g(fit.eb_mean[j * q + r], 15, 5), fortran_g(fit.eb_cov[j * q * q + r + r * q], 15, 5), fit.rnames[r]));
            }
        }
        out.push((format!("{stem}.BA2"), crlf(&ba2)));
    }
    out.push((format!("{stem}_fixed.acm"), crlf(&fixed)));
    out.push((format!("{stem}_random.acm"), crlf(&random)));
    out
}
