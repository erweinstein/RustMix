//! A small dense matrix type (column-major) for the model fitting code.

use std::ops::{Index, IndexMut};

#[derive(Clone, Debug, PartialEq)]
pub struct Mat {
    pub r: usize,
    pub c: usize,
    pub d: Vec<f64>,
}

impl Index<(usize, usize)> for Mat {
    type Output = f64;
    fn index(&self, (i, j): (usize, usize)) -> &f64 {
        &self.d[i + j * self.r]
    }
}
impl IndexMut<(usize, usize)> for Mat {
    fn index_mut(&mut self, (i, j): (usize, usize)) -> &mut f64 {
        &mut self.d[i + j * self.r]
    }
}

impl Mat {
    pub fn zeros(r: usize, c: usize) -> Mat {
        Mat { r, c, d: vec![0.0; r * c] }
    }
    pub fn eye(n: usize) -> Mat {
        let mut m = Mat::zeros(n, n);
        for i in 0..n {
            m[(i, i)] = 1.0;
        }
        m
    }
    pub fn diag(v: &[f64]) -> Mat {
        let mut m = Mat::zeros(v.len(), v.len());
        for (i, x) in v.iter().enumerate() {
            m[(i, i)] = *x;
        }
        m
    }
    pub fn from_vec(r: usize, c: usize, d: Vec<f64>) -> Mat {
        assert_eq!(d.len(), r * c);
        Mat { r, c, d }
    }
    pub fn col(&self, j: usize) -> &[f64] {
        &self.d[j * self.r..(j + 1) * self.r]
    }
    pub fn t(&self) -> Mat {
        let mut m = Mat::zeros(self.c, self.r);
        for j in 0..self.c {
            for i in 0..self.r {
                m[(j, i)] = self[(i, j)];
            }
        }
        m
    }
    pub fn mul(&self, b: &Mat) -> Mat {
        assert_eq!(self.c, b.r);
        Mat { r: self.r, c: b.c, d: crate::la::matmul(&self.d, self.r, self.c, &b.d, b.c) }
    }
    pub fn mulv(&self, v: &[f64]) -> Vec<f64> {
        let mut o = vec![0.0; self.r];
        for j in 0..self.c {
            let vj = v[j];
            if vj != 0.0 {
                for i in 0..self.r {
                    o[i] += self[(i, j)] * vj;
                }
            }
        }
        o
    }
    /// t(self) %*% v
    pub fn tmulv(&self, v: &[f64]) -> Vec<f64> {
        (0..self.c).map(|j| self.col(j).iter().zip(v).map(|(a, b)| a * b).sum()).collect()
    }
    pub fn add(&self, b: &Mat) -> Mat {
        Mat { r: self.r, c: self.c, d: self.d.iter().zip(&b.d).map(|(x, y)| x + y).collect() }
    }
    pub fn sub(&self, b: &Mat) -> Mat {
        Mat { r: self.r, c: self.c, d: self.d.iter().zip(&b.d).map(|(x, y)| x - y).collect() }
    }
    pub fn scale(&self, s: f64) -> Mat {
        Mat { r: self.r, c: self.c, d: self.d.iter().map(|x| x * s).collect() }
    }
    pub fn diag_vec(&self) -> Vec<f64> {
        (0..self.r.min(self.c)).map(|i| self[(i, i)]).collect()
    }
    /// rows and columns `idx` of a square matrix
    pub fn sub_sq(&self, idx: &[usize]) -> Mat {
        let n = idx.len();
        let mut m = Mat::zeros(n, n);
        for (b, &j) in idx.iter().enumerate() {
            for (a, &i) in idx.iter().enumerate() {
                m[(a, b)] = self[(i, j)];
            }
        }
        m
    }
    /// solve self x = b (LU with partial pivoting); None if singular
    pub fn solve(&self, b: &[f64]) -> Option<Vec<f64>> {
        crate::la::lu_solve(&self.d, self.r, b, 1)
    }
    pub fn inv(&self) -> Option<Mat> {
        let n = self.r;
        let e = Mat::eye(n);
        crate::la::lu_solve(&self.d, n, &e.d, n).map(|d| Mat::from_vec(n, n, d))
    }
    /// lower Cholesky factor
    pub fn chol(&self) -> Option<Mat> {
        crate::la::chol_lower(&self.d, self.r).map(|d| Mat::from_vec(self.r, self.r, d))
    }
    /// inverse, or the pseudo-inverse of the symmetric part when singular (R's .safe_inv)
    pub fn safe_inv(&self) -> Mat {
        if let Some(m) = self.inv() {
            if m.d.iter().all(|x| x.is_finite()) {
                return m;
            }
        }
        let n = self.r;
        let mut s = Mat::zeros(n, n);
        for j in 0..n {
            for i in 0..n {
                s[(i, j)] = 0.5 * (self[(i, j)] + self[(j, i)]);
            }
        }
        let (ev, v) = crate::la::sym_eigen(&s.d, n);
        let mut o = Mat::zeros(n, n);
        for k in 0..n {
            if ev[k] > 1e-10 {
                for j in 0..n {
                    for i in 0..n {
                        o[(i, j)] += v[i + k * n] * v[j + k * n] / ev[k];
                    }
                }
            }
        }
        o
    }
}

/// row-wise lower-triangle elements of a symmetric matrix (R's .vech)
pub fn vech(m: &Mat) -> Vec<f64> {
    let mut o = Vec::new();
    for r in 0..m.r {
        for s in 0..=r {
            o.push(m[(r, s)]);
        }
    }
    o
}

pub fn unvech(v: &[f64], q: usize) -> Mat {
    let mut m = Mat::zeros(q, q);
    let mut k = 0;
    for r in 0..q {
        for s in 0..=r {
            m[(r, s)] = v[k];
            m[(s, r)] = v[k];
            k += 1;
        }
    }
    m
}

/// (row, column) of each vech element
pub fn vech_rc(q: usize) -> Vec<(usize, usize)> {
    let mut o = Vec::new();
    for r in 0..q {
        for s in 0..=r {
            o.push((r, s));
        }
    }
    o
}

/// names "a/b" of the vech elements of a covariance matrix of effects `nm`
pub fn vech_names(nm: &[String]) -> Vec<String> {
    vech_rc(nm.len()).into_iter().map(|(r, s)| format!("{}/{}", nm[r], nm[s])).collect()
}
