//! Population-average estimates against SuperMix 2.1's: every example setup (.mum) whose SuperMix
//! output (validation/supermix-runs) has a "Population Average Estimates" table is fitted and its
//! marginal estimates and SEs compared row by row.
//!   cargo run --release -p rustmix-core --features parallel --example pa_check [filter]
use rustmix_core::{data, fit, mat::Mat, spec};
use std::path::{Path, PathBuf};

fn find(dir: &Path, name: &str) -> Option<PathBuf> {
    std::fs::read_dir(dir).ok()?.filter_map(|e| e.ok()).map(|e| e.path()).find(|q| q.file_name().unwrap().to_string_lossy().eq_ignore_ascii_case(name))
}

/// SuperMix's population-average table: (name, estimate, SE) in the printed order
fn supermix_pa(out: &str) -> Vec<(String, f64, f64)> {
    let mut v = Vec::new();
    let mut on = false;
    for l in out.lines() {
        if l.contains("Population Average Estimates") {
            on = true;
            v.clear();
            continue;
        }
        if on {
            if l.contains("Odds Ratio") || l.contains("Event Rate") || l.contains("o===") || l.contains("Calculation of") || l.contains("Transform No.") || l.contains("Linear transform") {
                on = false;
                continue;
            }
            let w: Vec<&str> = l.split_whitespace().collect();
            if w.len() >= 5 {
                let n = w.len();
                if let (Ok(a), Ok(b)) = (w[n - 4].parse::<f64>(), w[n - 3].parse::<f64>()) {
                    v.push((w[..n - 4].join(" "), a, b));
                }
            }
        }
    }
    v
}

fn main() {
    let filt = std::env::args().nth(1).unwrap_or_default();
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    let (mut nrow, mut nok) = (0, 0);
    for (tag, sub) in [("m", "examples/manual"), ("p", "examples/primer")] {
        let base = root.join(sub);
        let mut folders: Vec<PathBuf> = std::fs::read_dir(&base).unwrap().filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.is_dir()).collect();
        folders.sort();
        for fo in folders {
            let mut mums: Vec<PathBuf> = std::fs::read_dir(&fo).unwrap().filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.extension().map(|x| x.eq_ignore_ascii_case("mum")).unwrap_or(false)).collect();
            mums.sort();
            for m in mums {
                let stem = m.file_stem().unwrap().to_string_lossy().to_string();
                let key = format!("{tag}_{}_{stem}", fo.file_name().unwrap().to_string_lossy());
                if !key.contains(&filt) {
                    continue;
                }
                let Some(outp) = find(&root.join("validation/supermix-runs").join(&key), &format!("{stem}.out")) else { continue };
                let sm = supermix_pa(&String::from_utf8_lossy(&std::fs::read(outp).unwrap()));
                if sm.is_empty() {
                    continue;
                }
                let txt = String::from_utf8_lossy(&std::fs::read(&m).unwrap()).to_string();
                let dname = spec::mum_datafile(&txt).rsplit(['\\', '/']).next().unwrap().to_string();
                let Some(d) = find(&fo, &dname).and_then(|p| data::read_any(&dname, &std::fs::read(p).ok()?).ok()) else {
                    println!("{key}: no data file {dname}");
                    continue;
                };
                let mut sp = spec::read_mum(&txt, &d, &stem);
                sp.compat = true; // SuperMix's own rules (its non-adaptive quadrature for counts)
                let f = match fit::fit(&sp, &d, 8) {
                    Ok(mut f) => {
                        // AT_SM=1: the population-average step at SuperMix's own estimates (.est) and
                        // covariance matrix (_params.acm), to separate it from small differences in the fit
                        if std::env::var("AT_SM").is_ok() {
                            let dir = root.join("validation/supermix-runs").join(&key);
                            let est = find(&dir, &format!("{stem}.est")).map(|p| String::from_utf8_lossy(&std::fs::read(p).unwrap()).to_string());
                            let acm = find(&dir, &format!("{stem}_params.acm")).map(|p| String::from_utf8_lossy(&std::fs::read(p).unwrap()).to_string());
                            if let (Some(est), Some(acm)) = (est, acm) {
                                let vals: Vec<(String, f64)> = est.lines().filter(|l| !l.trim().is_empty()).map(|l| (l[..25.min(l.len())].trim().to_string(), l[25.min(l.len())..].trim().parse().unwrap_or(f64::NAN))).collect();
                                let isth: Vec<bool> = f.fnames.iter().take(f.nf).map(|n| n.starts_with("Threshold")).collect();
                                let nonth: Vec<f64> = vals.iter().filter(|(n, _)| !n.starts_with("Threshold") && n != "ScalFac" && !n.starts_with("VarCov")).map(|x| x.1).collect();
                                let mut vc: Vec<f64> = vals.iter().filter(|(n, _)| n.starts_with("VarCov") && !n.contains("Level-3")).map(|x| x.1).collect();
                                vc.extend(vals.iter().filter(|(n, _)| n.starts_with("VarCov") && n.contains("Level-3")).map(|x| x.1));
                                let th: Vec<f64> = vals.iter().filter(|(n, _)| n.starts_with("Threshold")).map(|x| x.1).collect();
                                let (mut a, mut b) = (nonth.into_iter(), th.into_iter());
                                let mut t = Vec::new();
                                for k in 0..f.nf {
                                    t.push(if isth[k] { b.next() } else { a.next() }.unwrap_or(f64::NAN));
                                }
                                t.extend(vc);
                                let nums: Vec<f64> = acm.split("Parameter").next().unwrap().split_whitespace().filter_map(|w| w.parse().ok()).collect();
                                let n = ((((8 * nums.len() + 1) as f64).sqrt() - 1.0) / 2.0).round() as usize;
                                // FixPat equality constraints: SuperMix's acm covers the distinct free codes
                                // (in code order), then the variance terms; expand it to rustmix's theta
                                // (and the independent pattern's variances only)
                                let mut map: Vec<Option<usize>> = (0..f.theta.len()).map(Some).collect();
                                if n < f.theta.len() {
                                    if let Some(free) = fit::sm_free_pub(&f) {
                                        let codes = &sp.fixpat;
                                        map = vec![None; f.theta.len()];
                                        for (a, pos) in free.iter().enumerate() {
                                            map[*pos] = Some(a);
                                        }
                                        // tied fixed effects share their code's row
                                        if codes.len() == f.nf {
                                            for k in 0..f.nf {
                                                if map[k].is_none() && codes[k] != 0.0 {
                                                    let j = (0..f.nf).find(|j| codes[*j] == codes[k]).unwrap();
                                                    map[k] = map[j];
                                                }
                                            }
                                        }
                                    }
                                }
                                let nmap = map.iter().flatten().max().map(|m| m + 1).unwrap_or(0);
                                if t.len() == f.theta.len() && n == nmap && n < f.theta.len() && t.iter().all(|x| x.is_finite()) {
                                    let mut v = Mat::zeros(f.theta.len(), f.theta.len());
                                    let at = |i: usize, j: usize| if i >= j { nums[i * (i + 1) / 2 + j] } else { nums[j * (j + 1) / 2 + i] };
                                    for i in 0..f.theta.len() {
                                        for j in 0..f.theta.len() {
                                            if let (Some(a), Some(b)) = (map[i], map[j]) {
                                                v[(i, j)] = at(a, b);
                                            }
                                        }
                                    }
                                    println!("{key}: SuperMix's covariance matrix expanded over FixPat ({n} free parameters)");
                                    f.theta = t;
                                    f.vcov = v;
                                } else if t.len() == f.theta.len() && n == f.theta.len() && t.iter().all(|x| x.is_finite()) {
                                    let mut v = Mat::zeros(n, n);
                                    let mut k = 0;
                                    for i in 0..n {
                                        for j in 0..=i {
                                            v[(i, j)] = nums[k];
                                            v[(j, i)] = nums[k];
                                            k += 1;
                                        }
                                    }
                                    f.theta = t;
                                    f.vcov = v;
                                } else if t.len() == f.theta.len() && t.iter().all(|x| x.is_finite()) {
                                    println!("{key}: SuperMix's estimates used, rustmix's covariance matrix (SuperMix's has {n} free parameters)");
                                    f.theta = t;
                                } else {
                                    println!("{key}: SuperMix's estimates don't map ({} vs {} values, acm {n})", t.len(), f.theta.len());
                                }
                            }
                        }
                        f
                    }
                    Err(e) => {
                        println!("{key}: ERROR {e}");
                        continue;
                    }
                };
                let Some(pa) = fit::pop_ave(&f) else {
                    println!("{key}: no population-average estimates in rustmix ({} rows in SuperMix)", sm.len());
                    continue;
                };
                println!("{key}  ({}, {} rows)", sp.model, sm.len());
                for (k, (n, a, b)) in sm.iter().enumerate() {
                    let (ra, rb) = (pa.theta.get(k).copied().unwrap_or(f64::NAN), pa.se.get(k).copied().unwrap_or(f64::NAN));
                    let ok = (ra - a).abs() <= 6e-5 && (rb - b).abs() <= 6e-5;
                    nrow += 1;
                    nok += ok as usize;
                    println!("   {:18} SuperMix {:9.4} {:8.4}   rustmix {:9.4} {:8.4}  {}", n, a, b, ra, rb, if ok { "" } else { "  <--" });
                }
            }
        }
    }
    println!("{nok} of {nrow} rows agree to the printed digits");
}
