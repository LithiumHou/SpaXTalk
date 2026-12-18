//! Small dense linear algebra and Krylov helpers for the interaction tests.
//! Dense matrices are row-major `Vec<f64>` of size p*p.

/// Cholesky factorization of a symmetric positive definite p×p matrix (lower factor, row-major).
pub fn cholesky(a: &[f64], p: usize) -> Option<Vec<f64>> {
    let mut l = vec![0.0; p * p];
    for i in 0..p {
        for j in 0..=i {
            let mut s = a[i * p + j];
            for k in 0..j {
                s -= l[i * p + k] * l[j * p + k];
            }
            if i == j {
                if !(s > 0.0) || !s.is_finite() {
                    return None;
                }
                l[i * p + i] = s.sqrt();
            } else {
                l[i * p + j] = s / l[j * p + j];
            }
        }
    }
    Some(l)
}

/// Solve (L Lᵀ) x = b given the lower Cholesky factor.
pub fn cholesky_solve(l: &[f64], p: usize, b: &[f64]) -> Vec<f64> {
    let mut y = b.to_vec();
    for i in 0..p {
        for k in 0..i {
            y[i] -= l[i * p + k] * y[k];
        }
        y[i] /= l[i * p + i];
    }
    for i in (0..p).rev() {
        for k in i + 1..p {
            y[i] -= l[k * p + i] * y[k];
        }
        y[i] /= l[i * p + i];
    }
    y
}

/// Eigen-decomposition of a symmetric p×p matrix by cyclic Jacobi rotations.
/// Returns (eigenvalues, eigenvectors as columns of a row-major p×p matrix).
pub fn sym_eigen(a: &[f64], p: usize) -> (Vec<f64>, Vec<f64>) {
    let mut m = a.to_vec();
    let mut v = vec![0.0; p * p];
    for i in 0..p {
        v[i * p + i] = 1.0;
    }
    for _sweep in 0..100 {
        let mut off = 0.0;
        for i in 0..p {
            for j in i + 1..p {
                off += m[i * p + j] * m[i * p + j];
            }
        }
        let scale: f64 = (0..p).map(|i| m[i * p + i] * m[i * p + i]).sum::<f64>().max(1e-300);
        if off <= 1e-30 * scale {
            break;
        }
        for i in 0..p {
            for j in i + 1..p {
                let aij = m[i * p + j];
                if aij.abs() <= 1e-300 {
                    continue;
                }
                let theta = (m[j * p + j] - m[i * p + i]) / (2.0 * aij);
                let t = if theta == 0.0 { 1.0 } else { theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt()) };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..p {
                    let mki = m[k * p + i];
                    let mkj = m[k * p + j];
                    m[k * p + i] = c * mki - s * mkj;
                    m[k * p + j] = s * mki + c * mkj;
                }
                for k in 0..p {
                    let mik = m[i * p + k];
                    let mjk = m[j * p + k];
                    m[i * p + k] = c * mik - s * mjk;
                    m[j * p + k] = s * mik + c * mjk;
                }
                for k in 0..p {
                    let vki = v[k * p + i];
                    let vkj = v[k * p + j];
                    v[k * p + i] = c * vki - s * vkj;
                    v[k * p + j] = s * vki + c * vkj;
                }
            }
        }
    }
    ((0..p).map(|i| m[i * p + i]).collect(), v)
}

/// Top-k eigenpairs of a symmetric linear operator by Lanczos with full reorthogonalization.
/// Returns (eigenvalues descending, eigenvectors as k columns of length n, max residual norm).
pub fn lanczos_top<F: Fn(&[f64]) -> Vec<f64>>(op: F, n: usize, k: usize, steps: usize, start: &[f64]) -> (Vec<f64>, Vec<Vec<f64>>, f64) {
    let m = steps.min(n).max(k);
    let mut basis: Vec<Vec<f64>> = Vec::with_capacity(m);
    let mut alpha = Vec::with_capacity(m);
    let mut beta: Vec<f64> = Vec::with_capacity(m);
    let norm = |v: &[f64]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
    let mut q: Vec<f64> = start.to_vec();
    let s = norm(&q);
    q.iter_mut().for_each(|x| *x /= s);
    for j in 0..m {
        let mut w = op(&q);
        let a: f64 = w.iter().zip(&q).map(|(x, y)| x * y).sum();
        alpha.push(a);
        basis.push(q.clone());
        for _ in 0..2 {
            for b in &basis {
                let d: f64 = w.iter().zip(b).map(|(x, y)| x * y).sum();
                w.iter_mut().zip(b).for_each(|(x, y)| *x -= d * y);
            }
        }
        let bnorm = norm(&w);
        if j + 1 == m || bnorm < 1e-12 {
            beta.push(bnorm);
            break;
        }
        beta.push(bnorm);
        q = w.iter().map(|x| x / bnorm).collect();
    }
    let mm = alpha.len();
    let mut t = vec![0.0; mm * mm];
    for i in 0..mm {
        t[i * mm + i] = alpha[i];
        if i + 1 < mm {
            t[i * mm + i + 1] = beta[i];
            t[(i + 1) * mm + i] = beta[i];
        }
    }
    let (vals, vecs) = sym_eigen(&t, mm);
    let mut order: Vec<usize> = (0..mm).collect();
    order.sort_by(|&a, &b| vals[b].partial_cmp(&vals[a]).unwrap());
    let kk = k.min(mm);
    let last_beta = *beta.last().unwrap_or(&0.0);
    let mut out_vals = Vec::with_capacity(kk);
    let mut out_vecs = Vec::with_capacity(kk);
    let mut max_res: f64 = 0.0;
    for &c in order.iter().take(kk) {
        let mut x = vec![0.0; n];
        for (j, b) in basis.iter().enumerate() {
            let coef = vecs[j * mm + c];
            x.iter_mut().zip(b).for_each(|(xi, bi)| *xi += coef * bi);
        }
        let s = norm(&x);
        x.iter_mut().for_each(|v| *v /= s);
        max_res = max_res.max((last_beta * vecs[(mm - 1) * mm + c]).abs());
        out_vals.push(vals[c]);
        out_vecs.push(x);
    }
    (out_vals, out_vecs, max_res)
}

/// Conjugate gradient for a symmetric positive definite operator.
pub fn cg_solve<F: Fn(&[f64]) -> Vec<f64>>(op: F, b: &[f64], tol: f64, maxit: usize) -> Vec<f64> {
    let n = b.len();
    let mut x = vec![0.0; n];
    let mut r = b.to_vec();
    let mut p = r.clone();
    let mut rr: f64 = r.iter().map(|v| v * v).sum();
    let bn = rr.sqrt().max(1e-300);
    for _ in 0..maxit {
        if rr.sqrt() <= tol * bn {
            break;
        }
        let ap = op(&p);
        let alpha = rr / p.iter().zip(&ap).map(|(a, b)| a * b).sum::<f64>();
        for i in 0..n {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        let rr_new: f64 = r.iter().map(|v| v * v).sum();
        let beta = rr_new / rr;
        for i in 0..n {
            p[i] = r[i] + beta * p[i];
        }
        rr = rr_new;
    }
    x
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn eigen_and_cholesky() {
        let a = vec![4.0, 1.0, 0.5, 1.0, 3.0, 0.2, 0.5, 0.2, 2.0];
        let (vals, vecs) = sym_eigen(&a, 3);
        for c in 0..3 {
            for i in 0..3 {
                let av: f64 = (0..3).map(|k| a[i * 3 + k] * vecs[k * 3 + c]).sum();
                assert!((av - vals[c] * vecs[i * 3 + c]).abs() < 1e-10);
            }
        }
        let l = cholesky(&a, 3).unwrap();
        let x = cholesky_solve(&l, 3, &[1.0, 2.0, 3.0]);
        for i in 0..3 {
            let ax: f64 = (0..3).map(|k| a[i * 3 + k] * x[k]).sum();
            assert!((ax - [1.0, 2.0, 3.0][i]).abs() < 1e-12);
        }
    }
}
