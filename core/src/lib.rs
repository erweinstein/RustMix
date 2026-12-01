//! rustmix-core: RustMix's computations in plain Rust (no R), for the RustMix app (WebAssembly in
//! the browser, or native) and for tests against the R package `rustmix`.
//!
//! - SuperMix's files: `.ss3` spreadsheets, `.mum` model setups, `.inp` syntax and `.dat` data
//!   (`data`, `spec`), and Excel, OpenDocument, SPSS and Stata data files (`formats`);
//! - the models: two- and three-level models for binary, ordinal, nominal and count outcomes by
//!   (adaptive) Gauss-Hermite quadrature (`fit`), and two- and three-level linear models, with
//!   autocorrelated level-1 errors (`linear`);
//! - SuperMix's results files and printed output (`results`, `report`).

#![allow(clippy::too_many_arguments, clippy::needless_range_loop)]

pub mod data;
pub mod design;
pub mod fam;
pub mod fit;
pub mod formats;
pub mod glmm;
pub mod glmm3;
pub mod la;
pub mod linear;
pub mod math;
pub mod mat;
pub mod par;
pub mod report;
pub mod results;
pub mod spec;
