//! Spreading units over threads (with the `parallel` feature); sequential otherwise, as in the
//! browser.

#[cfg(feature = "parallel")]
pub fn map_range<T: Send, F: Fn(usize) -> T + Sync + Send>(r: std::ops::Range<usize>, threads: usize, f: F) -> Vec<T> {
    use rayon::prelude::*;
    if threads <= 1 {
        return r.map(f).collect();
    }
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().expect("thread pool");
    pool.install(|| r.into_par_iter().map(f).collect())
}

#[cfg(not(feature = "parallel"))]
pub fn map_range<T, F: Fn(usize) -> T>(r: std::ops::Range<usize>, _threads: usize, f: F) -> Vec<T> {
    r.map(f).collect()
}
