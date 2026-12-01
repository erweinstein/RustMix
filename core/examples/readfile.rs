//! Read a data file (any format RustMix reads) and print its variables and first rows:
//!   cargo run --release -p rustmix-core --example readfile -- path/to/file
fn main() {
    for a in std::env::args().skip(1) {
        let b = std::fs::read(&a).unwrap();
        match rustmix_core::data::read_any(&a, &b) {
            Ok(d) => {
                println!("{a}: {} variables, {} rows", d.names.len(), d.nrow());
                for (j, n) in d.names.iter().enumerate() {
                    let show: Vec<String> = (0..d.nrow().min(6)).map(|i| match &d.text[j] { Some(t) => format!("{:?}", t[i]), None => format!("{}", d.cols[j][i]) }).collect();
                    println!("  {n:<26} {}", show.join(" "));
                }
            }
            Err(e) => println!("{a}: ERROR {e}"),
        }
    }
}
