//! Fit every example model setup (.mum) of SuperMix's manual and primer and compare -2lnL with
//! the output SuperMix wrote for the same model (validation/supermix-runs).
//!   cargo run --release -p rustmix-core --features parallel --example validate [filter]
use rustmix_core::{data, fit, spec};
use std::path::{Path, PathBuf};

fn find(dir: &Path, name: &str) -> Option<PathBuf> {
    std::fs::read_dir(dir).ok()?.filter_map(|e| e.ok()).map(|e| e.path()).find(|q| q.file_name().unwrap().to_string_lossy().eq_ignore_ascii_case(name))
}

fn supermix_dev(out: &str) -> Option<f64> {
    let mut v = None;
    for l in out.lines() {
        if l.contains("-2lnL (deviance statistic)") || l.contains("-2 Log Likelihood") {
            v = l.rsplit(['=', ' ']).find(|w| !w.is_empty()).and_then(|w| w.parse().ok());
        }
    }
    v
}

fn main() {
    let filt = std::env::args().nth(1).unwrap_or_default();
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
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
                if !key.contains(&filt) || std::env::var("SKIP").map(|v| v.split(',').any(|x| key.contains(x))).unwrap_or(false) {
                    continue;
                }
                let txt = String::from_utf8_lossy(&std::fs::read(&m).unwrap()).to_string();
                let df = spec::mum_datafile(&txt);
                let dname = df.rsplit(['\\', '/']).next().unwrap().to_string();
                let d = match find(&fo, &dname).and_then(|p| data::read_any(&dname, &std::fs::read(p).ok()?).ok()) {
                    Some(d) => d,
                    None => {
                        println!("{key:32} no data file {dname}");
                        continue;
                    }
                };
                let sp = spec::read_mum(&txt, &d, &stem);
                let sm = find(&root.join("validation/supermix-runs").join(&key), &format!("{stem}.out")).and_then(|p| supermix_dev(&String::from_utf8_lossy(&std::fs::read(p).ok()?)));
                let t = std::time::Instant::now();
                let r = fit::fit(&sp, &d, 8);
                let secs = t.elapsed().as_secs_f64();
                match r {
                    Ok(f) => {
                        let dv = f.deviance();
                        let diff = sm.map(|s| format!("{:+.5}", dv - s)).unwrap_or("-".into());
                        println!("{key:32} {:11} rustmix {:14.5} supermix {:>14} diff {:>10} iter {:3} {:6.1}s", sp.model, dv, sm.map(|s| format!("{s:.5}")).unwrap_or("-".into()), diff, f.iter, secs);
                    }
                    Err(e) => println!("{key:32} {:11} ERROR {e}  (supermix {:?})", sp.model, sm),
                }
            }
        }
    }
}
