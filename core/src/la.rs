// Small dense linear algebra on column-major slices (n x n), for the per-unit
// work in the quadrature and residual-file kernels, where n is the number of
// random effects (at most a few) or the size of one unit.

/// Lower Cholesky factor of a symmetric positive-definite matrix (column-major).
/// Returns None if the matrix is not positive definite.
pub fn chol_lower(a: &[f64], n: usize) -> Option<Vec<f64>> {
    let mut l = vec![0.0; n * n];
    for j in 0..n {
        let mut s = a[j + j * n];
        for k in 0..j {
            s -= l[j + k * n] * l[j + k * n];
        }
        if !(s > 0.0) || !s.is_finite() {
            return None;
        }
        let d = s.sqrt();
        l[j + j * n] = d;
        for i in (j + 1)..n {
            let mut s = a[i + j * n];
            for k in 0..j {
                s -= l[i + k * n] * l[j + k * n];
            }
            l[i + j * n] = s / d;
        }
    }
    Some(l)
}

/// chol_lower into a reusable buffer (resized to n x n); false if not positive definite.
/// Same arithmetic as chol_lower.
pub fn chol_lower_into(a: &[f64], n: usize, l: &mut Vec<f64>) -> bool {
    l.clear();
    l.resize(n * n, 0.0);
    for j in 0..n {
        let mut s = a[j + j * n];
        for k in 0..j {
            s -= l[j + k * n] * l[j + k * n];
        }
        if !(s > 0.0) || !s.is_finite() {
            return false;
        }
        let d = s.sqrt();
        l[j + j * n] = d;
        for i in (j + 1)..n {
            let mut s = a[i + j * n];
            for k in 0..j {
                s -= l[i + k * n] * l[j + k * n];
            }
            l[i + j * n] = s / d;
        }
    }
    true
}

/// Solve L x = b in place (L lower triangular).
pub fn fsolve(l: &[f64], n: usize, b: &mut [f64]) {
    for i in 0..n {
        let mut s = b[i];
        for k in 0..i {
            s -= l[i + k * n] * b[k];
        }
        b[i] = s / l[i + i * n];
    }
}

/// Solve L' x = b in place (L lower triangular).
pub fn bsolve_t(l: &[f64], n: usize, b: &mut [f64]) {
    for i in (0..n).rev() {
        let mut s = b[i];
        for k in (i + 1)..n {
            s -= l[k + i * n] * b[k];
        }
        b[i] = s / l[i + i * n];
    }
}

/// Solve A x = b for symmetric positive-definite A, given its lower Cholesky factor.
pub fn chol_solve(l: &[f64], n: usize, b: &mut [f64]) {
    fsolve(l, n, b);
    bsolve_t(l, n, b);
}

/// Inverse of a symmetric positive-definite matrix from its lower Cholesky factor.
pub fn chol_inverse(l: &[f64], n: usize) -> Vec<f64> {
    let mut inv = vec![0.0; n * n];
    let mut e = vec![0.0; n];
    for j in 0..n {
        e.iter_mut().for_each(|v| *v = 0.0);
        e[j] = 1.0;
        chol_solve(l, n, &mut e);
        inv[j * n..(j + 1) * n].copy_from_slice(&e);
    }
    inv
}

/// General square solve A X = B by Gaussian elimination with partial pivoting
/// (B is n x m, column-major), as R's solve() does. None if singular.
pub fn lu_solve(a: &[f64], n: usize, b: &[f64], m: usize) -> Option<Vec<f64>> {
    let mut a = a.to_vec();
    let mut x = b.to_vec();
    for k in 0..n {
        let mut p = k;
        let mut best = a[k + k * n].abs();
        for i in (k + 1)..n {
            if a[i + k * n].abs() > best {
                best = a[i + k * n].abs();
                p = i;
            }
        }
        if best == 0.0 || !best.is_finite() {
            return None;
        }
        if p != k {
            for j in 0..n {
                a.swap(k + j * n, p + j * n);
            }
            for j in 0..m {
                x.swap(k + j * n, p + j * n);
            }
        }
        let d = a[k + k * n];
        for i in (k + 1)..n {
            let f = a[i + k * n] / d;
            if f != 0.0 {
                for j in (k + 1)..n {
                    a[i + j * n] -= f * a[k + j * n];
                }
                for j in 0..m {
                    x[i + j * n] -= f * x[k + j * n];
                }
            }
        }
    }
    for j in 0..m {
        for i in (0..n).rev() {
            let mut s = x[i + j * n];
            for k in (i + 1)..n {
                s -= a[i + k * n] * x[k + j * n];
            }
            x[i + j * n] = s / a[i + i * n];
        }
    }
    Some(x)
}

/// Numerical rank of an n x q matrix (column-major), as R's qr() finds it
/// (LINPACK dqrdc2, tol = 1e-7): Householder QR with limited pivoting, where a
/// column whose remaining norm has fallen below tol times its original norm is
/// moved to the end; the rank is the number of columns not moved (at most n).
pub fn qr_rank(z: &[f64], n: usize, q: usize) -> usize {
    let tol = 1e-7;
    let mut a = z.to_vec();
    let col_norm = |a: &[f64], j: usize, from: usize| -> f64 { (from..n).map(|i| a[i + j * n] * a[i + j * n]).sum::<f64>().sqrt() };
    let mut orig: Vec<f64> = (0..q).map(|j| col_norm(&a, j, 0)).collect();
    for v in orig.iter_mut() {
        if *v == 0.0 {
            *v = 1.0;
        }
    }
    let mut cols: Vec<usize> = (0..q).collect();
    let lup = n.min(q);
    let mut k = q; // columns before position k have not been moved to the end
    for l in 0..lup {
        // cycle negligible columns to the end
        while l < k && col_norm(&a, cols[l], l) < orig[cols[l]] * tol {
            let c = cols.remove(l);
            cols.push(c);
            k -= 1;
        }
        if l >= k || l + 1 == n {
            continue;
        }
        let j = cols[l];
        let nrm = col_norm(&a, j, l);
        if nrm == 0.0 {
            continue;
        }
        let alpha = if a[l + j * n] > 0.0 { -nrm } else { nrm };
        let mut v: Vec<f64> = (l..n).map(|i| a[i + j * n]).collect();
        v[0] -= alpha;
        let vn: f64 = v.iter().map(|x| x * x).sum();
        if vn > 0.0 {
            for &c in cols.iter().skip(l) {
                let dot: f64 = (l..n).zip(v.iter()).map(|(i, vi)| vi * a[i + c * n]).sum();
                let f = 2.0 * dot / vn;
                for (i, vi) in (l..n).zip(v.iter()) {
                    a[i + c * n] -= f * vi;
                }
            }
        }
    }
    k.min(n)
}

/// Eigenvalues and eigenvectors of a symmetric matrix by cyclic Jacobi rotations
/// (for the small q x q matrices of the residual files). Returns (values, vectors
/// column-major).
pub fn sym_eigen(a: &[f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut a = a.to_vec();
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i + i * n] = 1.0;
    }
    for _sweep in 0..100 {
        let off: f64 = (0..n).flat_map(|j| (0..n).filter(move |&i| i != j).map(move |i| (i, j))).map(|(i, j)| a[i + j * n] * a[i + j * n]).sum();
        let tot: f64 = a.iter().map(|x| x * x).sum();
        if off <= 1e-30 * tot.max(f64::MIN_POSITIVE) {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p + q * n];
                if apq == 0.0 {
                    continue;
                }
                let app = a[p + p * n];
                let aqq = a[q + q * n];
                let theta = (aqq - app) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let akp = a[k + p * n];
                    let akq = a[k + q * n];
                    a[k + p * n] = c * akp - s * akq;
                    a[k + q * n] = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a[p + k * n];
                    let aqk = a[q + k * n];
                    a[p + k * n] = c * apk - s * aqk;
                    a[q + k * n] = s * apk + c * aqk;
                }
                for k in 0..n {
                    let vkp = v[k + p * n];
                    let vkq = v[k + q * n];
                    v[k + p * n] = c * vkp - s * vkq;
                    v[k + q * n] = s * vkp + c * vkq;
                }
            }
        }
    }
    ((0..n).map(|i| a[i + i * n]).collect(), v)
}

/// Moore-Penrose inverse of a symmetric matrix, as .pinv() in R/residuals.R:
/// eigenvalues above tol * max |eigenvalue| are kept.
pub fn pinv_sym(a: &[f64], n: usize, tol: f64) -> Vec<f64> {
    let mut s = vec![0.0; n * n];
    for j in 0..n {
        for i in 0..n {
            s[i + j * n] = 0.5 * (a[i + j * n] + a[j + i * n]);
        }
    }
    let (ev, vec) = sym_eigen(&s, n);
    let mx = ev.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let mut out = vec![0.0; n * n];
    for k in 0..n {
        if ev[k] > tol * mx {
            for j in 0..n {
                for i in 0..n {
                    out[i + j * n] += vec[i + k * n] * vec[j + k * n] / ev[k];
                }
            }
        }
    }
    out
}

/// C = A B (A: m x k, B: k x n; column-major)
pub fn matmul(a: &[f64], m: usize, k: usize, b: &[f64], n: usize) -> Vec<f64> {
    let mut c = vec![0.0; m * n];
    for j in 0..n {
        for l in 0..k {
            let blj = b[l + j * k];
            if blj != 0.0 {
                for i in 0..m {
                    c[i + j * m] += a[i + l * m] * blj;
                }
            }
        }
    }
    c
}

/// transpose of an m x n matrix
pub fn transpose(a: &[f64], m: usize, n: usize) -> Vec<f64> {
    let mut t = vec![0.0; m * n];
    for j in 0..n {
        for i in 0..m {
            t[j + i * n] = a[i + j * m];
        }
    }
    t
}
