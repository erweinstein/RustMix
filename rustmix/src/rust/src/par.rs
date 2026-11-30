// A persistent rayon pool, built the first time a given number of threads is asked for.
use std::sync::{Arc, Mutex, OnceLock};

type SharedPool = Mutex<Option<(usize, Arc<rayon::ThreadPool>)>>;
static POOL: OnceLock<SharedPool> = OnceLock::new();

pub fn pool(threads: usize) -> Arc<rayon::ThreadPool> {
    let cell = POOL.get_or_init(|| Mutex::new(None));
    let mut g = cell.lock().unwrap_or_else(|e| e.into_inner());
    if let Some((n, p)) = g.as_ref() {
        if *n == threads {
            return p.clone();
        }
    }
    let p = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(threads).build().expect("thread pool"));
    *g = Some((threads, p.clone()));
    p
}
