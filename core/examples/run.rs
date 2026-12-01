//! Fit a model from a SuperMix syntax (.inp) or model-setup (.mum) file and print the output:
//!   cargo run --release -p rustmix-core --example run -- path/to/model.inp
use rustmix_core::{data, fit, report, spec};
use std::path::Path;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let p = Path::new(&a[1]);
    let dir = match p.parent() { Some(d) if !d.as_os_str().is_empty() => d.to_path_buf(), _ => std::path::PathBuf::from(".") };
    let dir = dir.as_path();
    let stem = p.file_stem().unwrap().to_string_lossy().to_string();
    let txt = String::from_utf8_lossy(&std::fs::read(p).unwrap()).to_string();
    let ext = p.extension().unwrap().to_string_lossy().to_lowercase();
    let (sp, d) = if ext == "mum" {
        let df = spec::mum_datafile(&txt);
        let name = df.rsplit(['\\', '/']).next().unwrap().to_string();
        let path = std::fs::read_dir(dir).unwrap().filter_map(|e| e.ok()).map(|e| e.path()).find(|q| q.file_name().unwrap().to_string_lossy().eq_ignore_ascii_case(&name)).expect("data file");
        let d = data::read_any(&name, &std::fs::read(path).unwrap()).unwrap();
        (spec::read_mum(&txt, &d, &stem), d)
    } else {
        let sp = spec::read_inp(&txt);
        let name = sp.datafile.clone();
        let path = std::fs::read_dir(dir).unwrap().filter_map(|e| e.ok()).map(|e| e.path()).find(|q| q.file_name().unwrap().to_string_lossy().eq_ignore_ascii_case(&name)).expect("data file");
        let d = data::read_dat(&String::from_utf8_lossy(&std::fs::read(path).unwrap()), &sp.varnames).unwrap();
        (sp, d)
    };
    let mut sp = sp;
    sp.compat = std::env::var("RUSTMIX_COMPAT").is_ok(); // SuperMix 2.1's rules where it is wrong
    let t = std::time::Instant::now();
    let f = fit::fit(&sp, &d, 4).unwrap();
    eprintln!("fitted in {:.2}s", t.elapsed().as_secs_f64());
    if a.len() > 2 && a[2] == "--short" {
        println!("-2lnL {:.5} iter {}", f.deviance(), f.iter);
        for (i, v) in f.theta.iter().enumerate() {
            println!("{:3} {:12.6} {:12.6}", i, v, f.se[i]);
        }
        if let Some(pa) = &f.pa { println!("PA {:?}", pa.theta.iter().map(|x| format!("{:.4}", x)).collect::<Vec<_>>()); }
        let (tr, trp, notes) = fit::transforms(&f);
        for t in tr.iter().chain(&trp) {
            println!("{} {:.4} {:.4} {:?}", t.name, t.est, t.se, t.coef.iter().map(|x| format!("{x}")).collect::<Vec<_>>());
        }
        for n in notes {
            println!("note: {n}");
        }
    } else if a.len() > 2 && a[2] == "--files" {
        for (name, body) in rustmix_core::results::results_files(&f, &stem) {
            std::fs::write(dir.join(format!("rm_{name}")), body).unwrap();
            println!("wrote rm_{name}");
        }
    } else {
        print!("{}", report::report(&f, &stem, ""));
    }
}
