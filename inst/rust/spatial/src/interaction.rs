//! Single-cell, cell-type-stratified crosstalk interaction tests.
//!
//! For each receiver cell type T and target TF, using the analysis units annotated as T:
//!   null:  log E[y_i] = log N_i + a + c*z(log N_i) + sum_l b_l A_l(i) + sum_{m<=M0} f_m phi_m(i)
//!   test:  add g * A_A(i) * A_B(i)
//! y = TF counts, N = unit total counts, A_l = 1[channel l active], phi = Moran eigenvectors of the
//! type's symmetric kNN graph. Quasi-Poisson log link with a small ridge on non-intercept
//! coefficients (prevents separation from sparse indicator columns). Reported per pair: a score test
//! on the null fit (one-step g, single-unit influence) and a full refit (MLE g, Wald SE, quasi-F LRT).
//!
//! Edges follow the GRN stage: RTDB targets restricted to the TF list, receptor and TF expressed in
//! more than exp_thres of the type's units, top ppr_top records per TF by descending PPR (ties in
//! database order). Channels are CCC columns from spax-ccc; active = CCC > 0 and >= 1% of the type's
//! 95th percentile. Excluded: homophilic channels (ligand = receptor), and pairs in which the TF is
//! one of the receptors or one of the ligands.
//!
//! Effects mode (--effects pairs.tsv, run after significance is decided in R): for the listed pairs,
//! refit with graded channel scores s = within-type percentile rank of CCC among active units (0 if
//! inactive): mains s_l and interaction g*s_A*s_B (per-unit effect on the log scale), plus a test of
//! s_A*s_B added to the indicator model with graded mains (does the effect scale with intensity).
use crate::csr::{read_mm, Csr};
use crate::dist::{f_sf, ln_gamma, norm_two_sided, t_two_sided};
use crate::io::{read_f64, read_meta, read_names, read_tsv, write_f64, CsvWriter};
use crate::linalg::{cg_solve, cholesky, cholesky_solve, lanczos_top, sym_eigen};
use crate::{Args, Rng};
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::time::Instant;

// ---------------------------------------------------------------- settings and data
struct Settings {
    cell_types: Vec<String>,
    tfs: HashSet<String>,
    exp_thres: f64,
    ppr_top: usize,
    min_coactive: usize,
    min_main_active: usize,
    max_main: usize,
    min_tf_units: usize,
    min_type_units: usize,
    m0: usize,
    knn: usize,
    ridge: f64,
}

struct Sample {
    cells: Vec<String>,
    genes: Vec<String>,
    gidx: HashMap<String, usize>,
    expr: Csr,
    n: usize,
    x_um: Vec<f64>,
    y_um: Vec<f64>,
    ann: Vec<String>,
    total: Vec<f64>,
    lr: Vec<String>,
    lig: Vec<String>,
    rec: Vec<String>,
    nlr: usize,
    ccc: Vec<f64>,
}

impl Sample {
    fn load(inputs: &str, core: &str, unit_um: f64) -> Sample {
        let genes = read_names(&format!("{inputs}/genes.txt"));
        let cells = read_names(&format!("{inputs}/cells.txt"));
        let meta = read_meta(&format!("{inputs}/meta.csv"));
        assert_eq!(meta.cells, cells, "meta.csv order differs from cells.txt");
        let expr = read_mm(&format!("{inputs}/exp_data.mtx"));
        assert_eq!((expr.nrows, expr.ncols), (genes.len(), cells.len()), "expression dimensions");
        let receivers = read_names(&format!("{core}/ccc_names_receiver.txt"));
        assert_eq!(receivers, cells, "CCC receivers differ from input cells");
        let lr = read_names(&format!("{core}/ccc_names_lr.txt"));
        let n = cells.len();
        let ccc = read_f64(&format!("{core}/ccc_values.f64"), n, lr.len());
        let mut total = vec![0.0; n];
        for (&c, &v) in expr.col.iter().zip(&expr.val) {
            total[c as usize] += v;
        }
        let lig = lr.iter().map(|s| s.split('=').next().unwrap().to_string()).collect();
        let rec = lr.iter().map(|s| s.split('=').nth(1).unwrap().to_string()).collect();
        Sample {
            cells,
            gidx: genes.iter().enumerate().map(|(i, g)| (g.clone(), i)).collect(),
            genes,
            expr,
            n,
            x_um: meta.x.iter().map(|v| v * unit_um).collect(),
            y_um: meta.y.iter().map(|v| v * unit_um).collect(),
            ann: meta.ann,
            total,
            nlr: lr.len(),
            lr,
            lig,
            rec,
            ccc,
        }
    }

    fn gene_over(&self, g: usize, idx: &[usize], pos: &[usize]) -> Vec<f64> {
        let mut out = vec![0.0; idx.len()];
        for t in self.expr.row_ptr[g]..self.expr.row_ptr[g + 1] {
            let p = pos[self.expr.col[t] as usize];
            if p != usize::MAX {
                out[p] = self.expr.val[t];
            }
        }
        out
    }
}

struct Cand {
    pairs: Vec<(usize, usize, usize)>,
    mains: Vec<usize>,
    n_channels: usize,
    selfloop: usize,
    tfligand: usize,
}

struct TypeData {
    name: String,
    idx: Vec<usize>,
    pos: Vec<usize>,
    active: HashMap<usize, Vec<bool>>,
    phi: Vec<Vec<f64>>,
    mem_residual: f64,
    adj: Vec<Vec<usize>>,
    cand: BTreeMap<String, Cand>,
    edges: Vec<(String, String, f64, usize)>,
    homophilic: usize,
}

// ---------------------------------------------------------------- helpers
fn quantile_nonneg(col: &[f64], q: f64) -> f64 {
    // Linear interpolation (numpy default) on a nonnegative vector, sorting only positive values.
    let n = col.len();
    if n == 0 {
        return 0.0;
    }
    let mut pos: Vec<f64> = col.iter().copied().filter(|v| *v > 0.0).collect();
    let zeros = n - pos.len();
    pos.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let at = |k: usize| if k < zeros { 0.0 } else { pos[k - zeros] };
    let h = q * (n - 1) as f64;
    let lo = h.floor() as usize;
    let hi = (lo + 1).min(n - 1);
    at(lo) + (h - lo as f64) * (at(hi) - at(lo))
}

fn zscore(v: &[f64]) -> Vec<f64> {
    let n = v.len() as f64;
    let mu = v.iter().sum::<f64>() / n;
    let sd = (v.iter().map(|x| (x - mu) * (x - mu)).sum::<f64>() / n).sqrt();
    if !sd.is_finite() || sd <= 1e-12 {
        vec![0.0; v.len()]
    } else {
        v.iter().map(|x| (x - mu) / sd).collect()
    }
}

fn poisson_deviance(y: &[f64], mu: &[f64]) -> f64 {
    2.0 * y
        .iter()
        .zip(mu)
        .map(|(&yi, &mi)| if yi > 0.0 { yi * (yi / mi).ln() } else { 0.0 } - (yi - mi))
        .sum::<f64>()
}

fn knn_graph(x: &[f64], y: &[f64], k: usize) -> Vec<Vec<usize>> {
    let n = x.len();
    let (xmin, xmax) = x.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, &v| (a.0.min(v), a.1.max(v)));
    let (ymin, ymax) = y.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, &v| (a.0.min(v), a.1.max(v)));
    let area = ((xmax - xmin) * (ymax - ymin)).max(1e-12);
    let h = (area / n as f64 * k as f64).sqrt().max(1e-9);
    let key = |i: usize| (((x[i] - xmin) / h).floor() as i64, ((y[i] - ymin) / h).floor() as i64);
    let mut grid: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
    for i in 0..n {
        grid.entry(key(i)).or_default().push(i);
    }
    let maxr = ((xmax - xmin).max(ymax - ymin) / h).ceil() as i64 + 1;
    let lists: Vec<Vec<usize>> = (0..n)
        .into_par_iter()
        .map(|i| {
            let (cx, cy) = key(i);
            let mut best: Vec<(f64, usize)> = Vec::with_capacity(4 * k);
            for r in 0..=maxr {
                for gx in cx - r..=cx + r {
                    for gy in cy - r..=cy + r {
                        if (gx - cx).abs() != r && (gy - cy).abs() != r {
                            continue;
                        }
                        if let Some(js) = grid.get(&(gx, gy)) {
                            for &j in js {
                                if j != i {
                                    let d = (x[i] - x[j]).powi(2) + (y[i] - y[j]).powi(2);
                                    best.push((d, j));
                                }
                            }
                        }
                    }
                }
                if best.len() >= k {
                    best.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap().then(a.1.cmp(&b.1)));
                    best.truncate(k);
                    if (r as f64 * h).powi(2) >= best[k - 1].0 {
                        break;
                    }
                }
            }
            best.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap().then(a.1.cmp(&b.1)));
            best.truncate(k);
            best.into_iter().map(|b| b.1).collect()
        })
        .collect();
    let mut sets: Vec<HashSet<usize>> = vec![HashSet::new(); n];
    for (i, l) in lists.iter().enumerate() {
        for &j in l {
            sets[i].insert(j);
            sets[j].insert(i);
        }
    }
    sets.into_iter()
        .map(|s| {
            let mut v: Vec<usize> = s.into_iter().collect();
            v.sort_unstable();
            v
        })
        .collect()
}

fn adj_apply(adj: &[Vec<usize>], v: &[f64]) -> Vec<f64> {
    adj.iter().map(|nb| nb.iter().map(|&j| v[j]).sum()).collect()
}

fn mem_basis(adj: &[Vec<usize>], m: usize) -> (Vec<Vec<f64>>, f64) {
    let n = adj.len();
    let center = |v: &[f64]| {
        let mu = v.iter().sum::<f64>() / v.len() as f64;
        v.iter().map(|x| x - mu).collect::<Vec<f64>>()
    };
    let op = |v: &[f64]| center(&adj_apply(adj, &center(v)));
    let mut rng = Rng::new(20261106);
    let start = center(&(0..n).map(|_| rng.f64() - 0.5).collect::<Vec<_>>());
    let steps = (12 * m + 40).min(n.saturating_sub(1)).max(m);
    let (_, vecs, res) = lanczos_top(op, n, m, steps, &start);
    (vecs, res)
}

fn morans_i(adj: &[Vec<usize>], x: &[f64]) -> f64 {
    let n = x.len() as f64;
    let mu = x.iter().sum::<f64>() / n;
    let c: Vec<f64> = x.iter().map(|v| v - mu).collect();
    let wsum: f64 = adj.iter().map(|a| a.len() as f64).sum();
    let num: f64 = adj.iter().enumerate().map(|(i, nb)| c[i] * nb.iter().map(|&j| c[j]).sum::<f64>()).sum();
    n / wsum * num / c.iter().map(|v| v * v).sum::<f64>()
}

// ---------------------------------------------------------------- GLM
struct Design {
    n: usize,
    p: usize,
    x: Vec<f64>, // row-major n×p
}

impl Design {
    fn eta(&self, beta: &[f64], extra: Option<&[f64]>, off: &[f64]) -> Vec<f64> {
        (0..self.n)
            .map(|i| {
                let row = &self.x[i * self.p..(i + 1) * self.p];
                let mut e = off[i] + row.iter().zip(beta).map(|(a, b)| a * b).sum::<f64>();
                if let Some(ex) = extra {
                    e += ex[i] * beta[self.p];
                }
                e.clamp(-30.0, 30.0)
            })
            .collect()
    }

    /// Weighted cross products Σ w x xᵀ (q×q) and Σ w z x for the design plus an optional column.
    fn cross(&self, w: &[f64], z: Option<&[f64]>, extra: Option<&[f64]>) -> (Vec<f64>, Vec<f64>) {
        let q = self.p + extra.is_some() as usize;
        let mut a = vec![0.0; q * q];
        let mut b = vec![0.0; q];
        let mut row = vec![0.0; q];
        for i in 0..self.n {
            row[..self.p].copy_from_slice(&self.x[i * self.p..(i + 1) * self.p]);
            if let Some(ex) = extra {
                row[self.p] = ex[i];
            }
            let wi = w[i];
            for r in 0..q {
                let wr = wi * row[r];
                if wr == 0.0 {
                    continue;
                }
                let ar = &mut a[r * q..r * q + r + 1];
                for (c, ac) in ar.iter_mut().enumerate() {
                    *ac += wr * row[c];
                }
                if let Some(zz) = z {
                    b[r] += wr * zz[i];
                }
            }
        }
        for r in 0..q {
            for c in 0..r {
                a[c * q + r] = a[r * q + c];
            }
        }
        (a, b)
    }

    /// IRLS for the log-link Poisson mean with ridge on non-intercept coefficients;
    /// glm.fit deviance convergence. Returns (mu, converged, iterations, beta).
    fn fit(&self, y: &[f64], off: &[f64], extra: Option<&[f64]>, beta0: Option<Vec<f64>>, ridge: f64) -> (Vec<f64>, bool, usize, Vec<f64>) {
        let q = self.p + extra.is_some() as usize;
        let mut beta = beta0.unwrap_or_else(|| {
            let mut b = vec![0.0; q];
            let e: f64 = off.iter().map(|o| o.exp()).sum();
            b[0] = (y.iter().sum::<f64>() / e).max(1e-12).ln();
            b
        });
        let pen = |b: &[f64]| ridge * b[1..].iter().map(|v| v * v).sum::<f64>();
        let mut mu: Vec<f64> = self.eta(&beta, extra, off).iter().map(|e| e.exp()).collect();
        let mut dev = poisson_deviance(y, &mu) + pen(&beta);
        for it in 1..=50 {
            let eta = self.eta(&beta, extra, off);
            mu = eta.iter().map(|e| e.exp()).collect();
            let z: Vec<f64> = (0..self.n).map(|i| eta[i] - off[i] + (y[i] - mu[i]) / mu[i]).collect();
            let (mut a, b) = self.cross(&mu, Some(&z), extra);
            for j in 1..q {
                a[j * q + j] += ridge;
            }
            let new = match cholesky(&a, q) {
                Some(l) => cholesky_solve(&l, q, &b),
                None => return (mu, false, it, beta),
            };
            if !new.iter().all(|v| v.is_finite()) {
                return (mu, false, it, beta);
            }
            beta = new;
            mu = self.eta(&beta, extra, off).iter().map(|e| e.exp()).collect();
            let dnew = poisson_deviance(y, &mu) + pen(&beta);
            if (dnew - dev).abs() / (dnew.abs() + 0.1) < 1e-8 {
                return (mu, true, it, beta);
            }
            dev = dnew;
        }
        (mu, false, 50, beta)
    }
}

struct ScoreBasis {
    q: Vec<f64>, // row-major n×r orthonormal basis of sqrt(mu)-weighted design
    r: usize,
    sw: Vec<f64>,
    resid: Vec<f64>,
    rr: f64,
    df: f64,
}

fn score_basis(d: &Design, y: &[f64], mu: &[f64]) -> ScoreBasis {
    let (n, p) = (d.n, d.p);
    let sw: Vec<f64> = mu.iter().map(|m| m.sqrt()).collect();
    let (g, _) = d.cross(mu, None, None); // XᵀWX = (√W X)ᵀ(√W X)
    let (vals, vecs) = sym_eigen(&g, p);
    let vmax = vals.iter().cloned().fold(0.0, f64::max);
    let keep: Vec<usize> = (0..p).filter(|&j| vals[j] > 1e-14 * vmax).collect();
    let r = keep.len();
    // Q = √W X V_k Λ_k^{-1/2}
    let mut tmat = vec![0.0; p * r];
    for (c, &j) in keep.iter().enumerate() {
        let s = 1.0 / vals[j].sqrt();
        for i in 0..p {
            tmat[i * r + c] = vecs[i * p + j] * s;
        }
    }
    let mut q = vec![0.0; n * r];
    for i in 0..n {
        let row = &d.x[i * p..(i + 1) * p];
        let out = &mut q[i * r..(i + 1) * r];
        for (k, &xk) in row.iter().enumerate() {
            let v = xk * sw[i];
            if v == 0.0 {
                continue;
            }
            for c in 0..r {
                out[c] += v * tmat[k * r + c];
            }
        }
    }
    let mut resid: Vec<f64> = (0..n).map(|i| (y[i] - mu[i]) / sw[i]).collect();
    let mut qt = vec![0.0; r];
    for i in 0..n {
        for c in 0..r {
            qt[c] += q[i * r + c] * resid[i];
        }
    }
    for i in 0..n {
        resid[i] -= (0..r).map(|c| q[i * r + c] * qt[c]).sum::<f64>();
    }
    let rr = resid.iter().map(|v| v * v).sum();
    ScoreBasis { q, r, sw, resid, rr, df: (n - r - 1) as f64 }
}

struct ScoreOut {
    g: f64,
    t: f64,
    p: f64,
    infl1: f64,
    infl10: f64,
}

fn score_pair(sb: &ScoreBasis, ones: &[usize]) -> Option<ScoreOut> {
    let r = sb.r;
    let n = sb.sw.len();
    let mut qp = vec![0.0; r];
    let mut pw2 = 0.0;
    for &i in ones {
        pw2 += sb.sw[i] * sb.sw[i];
        for c in 0..r {
            qp[c] += sb.q[i * r + c] * sb.sw[i];
        }
    }
    let mut is_one = vec![false; n];
    for &i in ones {
        is_one[i] = true;
    }
    let (mut pp, mut u) = (0.0, 0.0);
    let mut top: Vec<f64> = Vec::with_capacity(11);
    for i in 0..n {
        let mut pt = -(0..r).map(|c| sb.q[i * r + c] * qp[c]).sum::<f64>();
        if is_one[i] {
            pt += sb.sw[i];
        }
        pp += pt * pt;
        let c = pt * sb.resid[i];
        u += c;
        let ac = c.abs();
        if top.len() < 10 || ac > *top.last().unwrap() {
            let k = top.partition_point(|v| *v >= ac);
            top.insert(k, ac);
            top.truncate(10);
        }
    }
    if pp <= 1e-12 * pw2.max(1.0) {
        return None;
    }
    let g = u / pp;
    let sse1 = (sb.rr - g * g * pp).max(0.0);
    let t = g / (sse1 / sb.df / pp).sqrt();
    let tot = u.abs().max(1e-300);
    Some(ScoreOut { g, t, p: t_two_sided(t, sb.df), infl1: top[0] / tot, infl10: top.iter().sum::<f64>() / tot })
}

struct RefitOut {
    g: f64,
    se: f64,
    p_wald: f64,
    p_lrt: f64,
    obs: f64,
    exp: f64,
    converged: bool,
}

fn refit_pair(d: &Design, y: &[f64], off: &[f64], pcol: &[f64], beta0: &[f64], mu0: &[f64], ridge: f64) -> RefitOut {
    let obs = y.iter().zip(pcol).map(|(a, b)| a * b).sum();
    let exp = mu0.iter().zip(pcol).map(|(a, b)| a * b).sum();
    let mut b0 = beta0.to_vec();
    b0.push(0.0);
    let (mu, conv, _, beta) = d.fit(y, off, Some(pcol), Some(b0), ridge);
    let mut out = RefitOut { g: f64::NAN, se: f64::NAN, p_wald: f64::NAN, p_lrt: f64::NAN, obs, exp, converged: false };
    if !conv {
        return out;
    }
    let p0 = d.p;
    let df = (d.n - p0 - 1) as f64;
    let phi = y.iter().zip(&mu).map(|(a, m)| (a - m) * (a - m) / m).sum::<f64>() / df;
    let (mut a, _) = d.cross(&mu, None, Some(pcol));
    let q = p0 + 1;
    for j in 1..q {
        a[j * q + j] += ridge;
    }
    let l = match cholesky(&a, q) {
        Some(l) => l,
        None => return out,
    };
    let mut e = vec![0.0; q];
    e[q - 1] = 1.0;
    let inv_last = cholesky_solve(&l, q, &e)[q - 1];
    let g = beta[p0];
    let se = (phi * inv_last).sqrt();
    let dev0 = poisson_deviance(y, mu0);
    let dev1 = poisson_deviance(y, &mu);
    out.g = g;
    out.se = se;
    out.p_wald = norm_two_sided(g / se);
    out.p_lrt = f_sf((dev0 - dev1).max(0.0) / phi, 1.0, df);
    out.converged = true;
    out
}

// ---------------------------------------------------------------- per-type preparation
fn prepare_type(s: &Sample, set: &Settings, name: &str, rtdb: &[(String, String, f64, usize)]) -> Option<TypeData> {
    let idx: Vec<usize> = (0..s.n).filter(|&i| s.ann[i] == name && s.total[i] > 0.0).collect();
    if idx.len() < set.min_type_units {
        return None;
    }
    let nt = idx.len();
    let mut pos = vec![usize::MAX; s.n];
    for (k, &i) in idx.iter().enumerate() {
        pos[i] = k;
    }
    // GRN edges with the expression filter over this type's units
    let mut cand_genes: HashSet<usize> = HashSet::new();
    let rows: Vec<(usize, usize, f64, usize)> = rtdb
        .iter()
        .filter(|r| set.tfs.contains(&r.1))
        .filter_map(|r| Some((*s.gidx.get(&r.0)?, *s.gidx.get(&r.1)?, r.2, r.3)))
        .collect();
    for r in &rows {
        cand_genes.insert(r.0);
        cand_genes.insert(r.1);
    }
    let min_cnt = set.exp_thres * nt as f64;
    let kept: HashSet<usize> = cand_genes
        .into_iter()
        .filter(|&g| {
            let mut c = 0usize;
            for t in s.expr.row_ptr[g]..s.expr.row_ptr[g + 1] {
                if s.expr.val[t] > 0.0 && pos[s.expr.col[t] as usize] != usize::MAX {
                    c += 1;
                }
            }
            c as f64 > min_cnt
        })
        .collect();
    let mut groups: BTreeMap<usize, Vec<(f64, usize, usize)>> = BTreeMap::new();
    for &(f, t, ppr, orig) in &rows {
        if kept.contains(&f) && kept.contains(&t) {
            groups.entry(t).or_default().push((ppr, orig, f));
        }
    }
    let mut edges = Vec::new();
    let mut recs_of: BTreeMap<String, HashSet<String>> = BTreeMap::new();
    for (t, mut g) in groups {
        g.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then(a.1.cmp(&b.1)));
        g.truncate(set.ppr_top);
        for (ppr, orig, f) in g {
            edges.push((s.genes[f].clone(), s.genes[t].clone(), ppr, orig + 2));
            recs_of.entry(s.genes[t].clone()).or_default().insert(s.genes[f].clone());
        }
    }
    // channel activity flags within the type
    let mut canon: BTreeMap<&str, usize> = BTreeMap::new();
    for (k, nm) in s.lr.iter().enumerate() {
        canon.entry(nm.as_str()).or_insert(k);
    }
    let mut usable: Vec<usize> = canon.values().copied().filter(|&k| s.lig[k] != s.rec[k]).collect();
    usable.sort_unstable();
    let homophilic = canon.values().filter(|&&k| s.lig[k] == s.rec[k]).count();
    let flags: Vec<(usize, Vec<bool>)> = usable
        .par_iter()
        .map(|&k| {
            let col: Vec<f64> = idx.iter().map(|&i| s.ccc[i * s.nlr + k]).collect();
            let mu = 0.01 * quantile_nonneg(&col, 0.95);
            (k, col.iter().map(|&v| v > 0.0 && v >= mu).collect())
        })
        .collect();
    let counts: HashMap<usize, usize> = flags.iter().map(|(k, a)| (*k, a.iter().filter(|b| **b).count())).collect();
    let active: HashMap<usize, Vec<bool>> = flags.into_iter().collect();
    // candidate pairs and main-effect sets per TF
    let mut cand = BTreeMap::new();
    for (tf, recs) in &recs_of {
        let chans: Vec<usize> = usable.iter().copied().filter(|&k| recs.contains(&s.rec[k])).collect();
        let (mut pairs, mut selfloop, mut tfligand) = (Vec::new(), 0, 0);
        for x in 0..chans.len() {
            if counts[&chans[x]] < set.min_coactive {
                continue;
            }
            let ax = &active[&chans[x]];
            for y in x + 1..chans.len() {
                if counts[&chans[y]] < set.min_coactive {
                    continue;
                }
                let ay = &active[&chans[y]];
                let co = ax.iter().zip(ay).filter(|(a, b)| **a && **b).count();
                if co < set.min_coactive {
                    continue;
                }
                if *tf == s.rec[chans[x]] || *tf == s.rec[chans[y]] {
                    selfloop += 1;
                    continue;
                }
                if *tf == s.lig[chans[x]] || *tf == s.lig[chans[y]] {
                    tfligand += 1;
                    continue;
                }
                pairs.push((chans[x], chans[y], co));
            }
        }
        let mut mains: Vec<usize> = chans.iter().copied().filter(|k| counts[k] >= set.min_main_active).collect();
        mains.sort_by(|a, b| counts[b].cmp(&counts[a]).then(s.lr[*a].cmp(&s.lr[*b])));
        mains.truncate(set.max_main);
        for &(a, b, _) in &pairs {
            for k in [a, b] {
                if !mains.contains(&k) {
                    mains.push(k);
                }
            }
        }
        cand.insert(tf.clone(), Cand { pairs, mains, n_channels: chans.len(), selfloop, tfligand });
    }
    let xs: Vec<f64> = idx.iter().map(|&i| s.x_um[i]).collect();
    let ys: Vec<f64> = idx.iter().map(|&i| s.y_um[i]).collect();
    let adj = knn_graph(&xs, &ys, set.knn);
    let (phi, mem_residual) = mem_basis(&adj, set.m0);
    Some(TypeData { name: name.to_string(), idx, pos, active, phi, mem_residual, adj, cand, edges, homophilic })
}

fn design_for(s: &Sample, set: &Settings, td: &TypeData, tf: &str) -> (Vec<f64>, Vec<f64>, Design) {
    let n = td.idx.len();
    let y = s.gene_over(s.gidx[tf], &td.idx, &td.pos);
    let off: Vec<f64> = td.idx.iter().map(|&i| s.total[i].max(1.0).ln()).collect();
    let zoff = zscore(&off);
    let mains = &td.cand[tf].mains;
    let p = 2 + mains.len() + set.m0;
    let mut x = vec![0.0; n * p];
    for i in 0..n {
        let row = &mut x[i * p..(i + 1) * p];
        row[0] = 1.0;
        row[1] = zoff[i];
        for (j, k) in mains.iter().enumerate() {
            row[2 + j] = td.active[k][i] as u8 as f64;
        }
        for m in 0..set.m0 {
            row[2 + mains.len() + m] = td.phi[m][i];
        }
    }
    (y, off, Design { n, p, x })
}

fn pair_ones(td: &TypeData, k1: usize, k2: usize) -> Vec<usize> {
    let (a, b) = (&td.active[&k1], &td.active[&k2]);
    (0..a.len()).filter(|&i| a[i] && b[i]).collect()
}

// ---------------------------------------------------------------- markers
fn markers(s: &Sample, types: &[String], top: usize, min_frac: f64) -> Vec<(String, Vec<String>)> {
    let tidx: HashMap<&str, usize> = types.iter().enumerate().map(|(i, t)| (t.as_str(), i)).collect();
    let code: Vec<usize> = s.ann.iter().map(|a| *tidx.get(a.as_str()).unwrap_or(&usize::MAX)).collect();
    let nt: Vec<f64> = (0..types.len()).map(|t| code.iter().filter(|&&c| c == t).count() as f64).collect();
    let ntotal = s.n as f64;
    let ng = s.genes.len();
    let per_gene: Vec<Vec<f64>> = (0..ng)
        .into_par_iter()
        .map(|g| {
            let k = types.len();
            let (mut ins, mut det) = (vec![0.0; k], vec![0.0; k]);
            let mut all = 0.0;
            for t in s.expr.row_ptr[g]..s.expr.row_ptr[g + 1] {
                let c = s.expr.col[t] as usize;
                let v = s.expr.val[t] * 1e4 / s.total[c].max(1.0);
                all += v;
                if code[c] != usize::MAX {
                    ins[code[c]] += v;
                    if s.expr.val[t] > 0.0 {
                        det[code[c]] += 1.0;
                    }
                }
            }
            (0..k)
                .map(|ti| {
                    let m_in = ins[ti] / nt[ti].max(1.0);
                    let m_out = (all - ins[ti]) / (ntotal - nt[ti]).max(1.0);
                    if det[ti] / nt[ti].max(1.0) < min_frac {
                        f64::NEG_INFINITY
                    } else {
                        ((m_in + 1e-3) / (m_out + 1e-3)).log2()
                    }
                })
                .collect()
        })
        .collect();
    types
        .iter()
        .enumerate()
        .map(|(ti, t)| {
            let mut order: Vec<usize> = (0..ng).collect();
            order.sort_by(|&a, &b| per_gene[b][ti].partial_cmp(&per_gene[a][ti]).unwrap().then(a.cmp(&b)));
            (t.clone(), order.into_iter().take(top).map(|g| s.genes[g].clone()).collect())
        })
        .collect()
}

// ---------------------------------------------------------------- simulation helpers
fn normal(rng: &mut Rng) -> f64 {
    let u1 = rng.f64().max(1e-300);
    let u2 = rng.f64();
    (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
}

fn poisson(rng: &mut Rng, lam: f64) -> f64 {
    if !(lam > 0.0) {
        return 0.0;
    }
    if lam < 30.0 {
        let l = (-lam).exp();
        let (mut k, mut p) = (0.0, 1.0);
        loop {
            p *= rng.f64();
            if p <= l {
                return k;
            }
            k += 1.0;
        }
    }
    // PTRS (Hörmann 1993)
    let slam = lam.sqrt();
    let loglam = lam.ln();
    let b = 0.931 + 2.53 * slam;
    let a = -0.059 + 0.02483 * b;
    let invalpha = 1.1239 + 1.1328 / (b - 3.4);
    let vr = 0.9277 - 3.6224 / (b - 2.0);
    loop {
        let u = rng.f64() - 0.5;
        let v = rng.f64();
        let us = 0.5 - u.abs();
        let k = ((2.0 * a / us + b) * u + lam + 0.43).floor();
        if us >= 0.07 && v <= vr {
            return k;
        }
        if k < 0.0 || (us < 0.013 && v > us) {
            continue;
        }
        if v.ln() + invalpha.ln() - (a / (us * us) + b).ln() <= -lam + k * loglam - ln_gamma(k + 1.0) {
            return k;
        }
    }
}

fn smooth_field(adj: &[Vec<usize>], tau: f64, rng: &mut Rng) -> Vec<f64> {
    let n = adj.len();
    let w: Vec<f64> = (0..n).map(|_| normal(rng)).collect();
    let op = |v: &[f64]| {
        let av = adj_apply(adj, v);
        (0..n).map(|i| v[i] + tau * (adj[i].len() as f64 * v[i] - av[i])).collect::<Vec<f64>>()
    };
    let e = cg_solve(op, &w, 1e-8, 2000);
    zscore(&e)
}

// ---------------------------------------------------------------- drivers
fn read_rtdb(inputs: &str) -> Vec<(String, String, f64, usize)> {
    let t = read_tsv(&format!("{inputs}/RTDB.tsv"));
    assert!(t.header.len() >= 3 && t.header[0] == "From" && t.header[1] == "To" && t.header[2] == "PPR");
    t.rows
        .iter()
        .enumerate()
        .filter(|(_, r)| r.len() >= 3)
        .filter_map(|(k, r)| r[2].parse::<f64>().ok().filter(|v| v.is_finite()).map(|p| (r[0].clone(), r[1].clone(), p, k)))
        .collect()
}

fn settings(a: &Args) -> Settings {
    let tf_file = a.get("tf-list", "");
    assert!(!tf_file.is_empty(), "--tf-list is required");
    let cell_types: Vec<String> = a.get("cell-types", "").split(',').filter(|s| !s.is_empty()).map(String::from).collect();
    assert!(!cell_types.is_empty(), "--cell-types is required (comma-separated annotation labels)");
    Settings {
        cell_types,
        tfs: read_names(&tf_file).into_iter().map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).collect(),
        exp_thres: a.f64("exp-thres", 0.01),
        ppr_top: a.usize("ppr-top", 10),
        min_coactive: a.usize("min-coactive", 100),
        min_main_active: a.usize("min-main-active", 50),
        max_main: a.usize("max-main", 16),
        min_tf_units: a.usize("min-tf-units", 100),
        min_type_units: a.usize("min-type-units", 500),
        m0: a.usize("m0", 30),
        knn: a.usize("knn", 10),
        ridge: a.f64("ridge", 1.0),
    }
}

fn fmt(v: f64) -> String {
    format!("{v}")
}

fn rbool(b: bool) -> String {
    (if b { "TRUE" } else { "FALSE" }).to_string()
}

pub fn run() {
    let a = Args::parse();
    if a.has("threads") {
        rayon::ThreadPoolBuilder::new().num_threads(a.usize("threads", 1)).build_global().unwrap();
    }
    let t0 = Instant::now();
    let inputs = a.get("inputs", "");
    let core = a.get("rust-all", "");
    let out = a.get("out", "");
    assert!(!inputs.is_empty() && !core.is_empty() && !out.is_empty(), "--inputs, --rust-all and --out are required");
    let unit = a.f64("coord-unit-um", f64::NAN);
    assert!(unit.is_finite() && unit > 0.0, "--coord-unit-um must be positive");
    std::fs::create_dir_all(&out).unwrap();
    let set = settings(&a);
    let s = Sample::load(&inputs, &core, unit);
    let rtdb = read_rtdb(&inputs);
    println!("loaded units={} genes={} LR={} RTDB rows={} TFs listed={} ({:.1}s)", s.n, s.genes.len(), s.nlr, rtdb.len(), set.tfs.len(), t0.elapsed().as_secs_f64());

    let mut types = Vec::new();
    let mut tstat = CsvWriter::new(&format!("{out}/types.csv"));
    tstat.row(&["cell_type", "n_units", "status", "n_edges", "n_tfs_with_edges", "n_tfs_tested", "n_pairs", "homophilic_channels", "selfloop_pairs_excluded", "tf_ligand_pairs_excluded", "mem_max_residual"]);
    let mut untested = CsvWriter::new(&format!("{out}/untested.csv"));
    untested.row(&["cell_type", "tf", "reason", "n_units", "tf_nonzero", "n_channels", "n_pairs"]);
    for name in &set.cell_types {
        let n_all = (0..s.n).filter(|&i| &s.ann[i] == name && s.total[i] > 0.0).count();
        match prepare_type(&s, &set, name, &rtdb) {
            None => {
                tstat.row(&[name.clone(), n_all.to_string(), "too_few_units".into(), "0".into(), "0".into(), "0".into(), "0".into(), "".into(), "".into(), "".into(), "".into()]);
                untested.row(&[name.clone(), String::new(), "too_few_units".into(), n_all.to_string(), String::new(), String::new(), String::new()]);
                println!("{name}: {n_all} units < {}, skipped", set.min_type_units);
            }
            Some(td) => {
                let mut tested = 0;
                let mut npairs = 0;
                for (tf, c) in &td.cand {
                    let nz = {
                        let g = s.gidx[tf];
                        (s.expr.row_ptr[g]..s.expr.row_ptr[g + 1]).filter(|&t| s.expr.val[t] > 0.0 && td.pos[s.expr.col[t] as usize] != usize::MAX).count()
                    };
                    let reason = if c.pairs.is_empty() {
                        Some(format!("no_pair_with_coactive>={}", set.min_coactive))
                    } else if nz < set.min_tf_units {
                        Some(format!("tf_nonzero<{}", set.min_tf_units))
                    } else {
                        None
                    };
                    match reason {
                        Some(r) => untested.row(&[name.clone(), tf.clone(), r, td.idx.len().to_string(), nz.to_string(), c.n_channels.to_string(), c.pairs.len().to_string()]),
                        None => {
                            tested += 1;
                            npairs += c.pairs.len();
                        }
                    }
                }
                let sl: usize = td.cand.values().map(|c| c.selfloop).sum();
                let tl: usize = td.cand.values().map(|c| c.tfligand).sum();
                tstat.row(&[name.clone(), td.idx.len().to_string(), "ok".into(), td.edges.len().to_string(), td.cand.len().to_string(), tested.to_string(), npairs.to_string(), td.homophilic.to_string(), sl.to_string(), tl.to_string(), fmt(td.mem_residual)]);
                println!("{name}: units={} edges={} TFs with edges={} tested TFs={tested} pairs={npairs} | excluded homophilic channels={} self-loop pairs={sl} TF-as-ligand pairs={tl} | MEM max residual {:.2e} ({:.1}s)", td.idx.len(), td.edges.len(), td.cand.len(), td.homophilic, td.mem_residual, t0.elapsed().as_secs_f64());
                types.push(td);
            }
        }
    }
    drop(tstat);
    drop(untested);
    let effects_file = a.get("effects", "");
    if !effects_file.is_empty() {
        effects(&s, &set, &types, &out, &effects_file);
        println!("done ({:.1}s)", t0.elapsed().as_secs_f64());
        return;
    }
    let mut ew = CsvWriter::new(&format!("{out}/edges_used.csv"));
    ew.row(&["cell_type", "From", "To", "PPR", "source_row"]);
    for td in &types {
        for (f, t, p, r) in &td.edges {
            ew.row(&[td.name.clone(), f.clone(), t.clone(), fmt(*p), r.to_string()]);
        }
    }
    drop(ew);
    let mk = markers(&s, &set.cell_types, 50, 0.05);
    let mut mw = CsvWriter::new(&format!("{out}/markers.csv"));
    mw.row(&["cell_type", "rank", "gene"]);
    for (t, genes) in &mk {
        for (r, g) in genes.iter().enumerate() {
            mw.row(&[t.clone(), (r + 1).to_string(), g.clone()]);
        }
    }
    drop(mw);
    if a.has("dump-basis") {
        for td in &types {
            write_f64(&format!("{out}/basis_{}.f64", td.name), &td.phi.concat());
        }
    }
    if a.has("calibrate") {
        calibrate(&a, &s, &set, &types, &out);
    } else {
        tests(&s, &set, &types, &out);
    }
    println!("done ({:.1}s)", t0.elapsed().as_secs_f64());
}

fn tested_tfs<'a>(s: &Sample, set: &Settings, td: &'a TypeData) -> Vec<&'a String> {
    td.cand
        .iter()
        .filter(|(tf, c)| {
            let g = s.gidx[*tf];
            let nz = (s.expr.row_ptr[g]..s.expr.row_ptr[g + 1]).filter(|&t| s.expr.val[t] > 0.0 && td.pos[s.expr.col[t] as usize] != usize::MAX).count();
            !c.pairs.is_empty() && nz >= set.min_tf_units
        })
        .map(|(tf, _)| tf)
        .collect()
}

fn tests(s: &Sample, set: &Settings, types: &[TypeData], out: &str) {
    let mut tasks: Vec<(usize, &String)> = types.iter().enumerate().flat_map(|(ti, td)| tested_tfs(s, set, td).into_iter().map(move |tf| (ti, tf))).collect();
    tasks.sort_by_key(|&(ti, tf)| std::cmp::Reverse(types[ti].idx.len() * types[ti].cand[tf].pairs.len()));
    let done = std::sync::atomic::AtomicUsize::new(0);
    let t0 = Instant::now();
    let results: Vec<(Vec<Vec<String>>, Vec<String>)> = tasks
        .par_iter()
        .map(|&(ti, tf)| {
            let td = &types[ti];
            let start = Instant::now();
            let (y, off, d) = design_for(s, set, td, tf);
            let (mu, conv, iters, beta) = d.fit(&y, &off, None, None, set.ridge);
            let c = &td.cand[tf];
            let nz = y.iter().filter(|v| **v > 0.0).count();
            let max_eta = mu.iter().cloned().fold(f64::NEG_INFINITY, f64::max).ln();
            let mut rows = Vec::new();
            if conv {
                let sb = score_basis(&d, &y, &mu);
                let dispersion = sb.rr / (d.n - sb.r) as f64;
                let per_pair: Vec<Vec<String>> = c
                    .pairs
                    .par_iter()
                    .map(|&(k1, k2, co)| {
                        let ones = pair_ones(td, k1, k2);
                        let sc = score_pair(&sb, &ones);
                        let mut pcol = vec![0.0; d.n];
                        for &i in &ones {
                            pcol[i] = 1.0;
                        }
                        let rf = refit_pair(&d, &y, &off, &pcol, &beta, &mu, set.ridge);
                        let (g, t, p, i1, i10) = match sc {
                            Some(o) => (o.g, o.t, o.p, o.infl1, o.infl10),
                            None => (f64::NAN, f64::NAN, f64::NAN, f64::NAN, f64::NAN),
                        };
                        vec![
                            td.name.clone(), tf.clone(), s.lr[k1].clone(), s.lr[k2].clone(), co.to_string(),
                            rbool(s.rec[k1] == s.rec[k2]), fmt(g), fmt(t), fmt(p), fmt(i1), fmt(i10),
                            fmt(rf.g), fmt(rf.se), fmt(rf.p_wald), fmt(rf.p_lrt), fmt(rf.obs), fmt(rf.exp),
                            rbool(rf.converged), fmt(dispersion), nz.to_string(),
                        ]
                    })
                    .collect();
                rows = per_pair;
            }
            let fit = vec![
                td.name.clone(), tf.clone(), d.n.to_string(), nz.to_string(), c.pairs.len().to_string(), c.mains.len().to_string(),
                rbool(conv), iters.to_string(), fmt(max_eta), fmt(start.elapsed().as_secs_f64()),
            ];
            let k = done.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
            if k % 100 == 0 {
                println!("  {k}/{} (type, TF) {:.0}s", tasks.len(), t0.elapsed().as_secs_f64());
            }
            (rows, fit)
        })
        .collect();
    let mut tw = CsvWriter::new(&format!("{out}/tests_raw.csv"));
    tw.row(&["cell_type", "tf", "lr1", "lr2", "coactive", "same_receptor", "g_score", "t_score", "p_score", "infl_top1", "infl_top10", "g_mle", "se_mle", "p_wald", "p_lrt", "obs_P", "exp_P", "refit_converged", "dispersion", "tf_nonzero"]);
    let mut fw = CsvWriter::new(&format!("{out}/fits.csv"));
    fw.row(&["cell_type", "tf", "n_units", "tf_nonzero", "n_pairs", "n_mains", "converged", "iterations", "max_eta", "seconds"]);
    for (rows, fit) in &results {
        for r in rows {
            tw.row(r);
        }
        fw.row(fit);
    }
}

// ---------------------------------------------------------------- graded effects (optional)
/// Within-type percentile rank (average ties) of the channel's CCC among active units; 0 if inactive.
fn graded(s: &Sample, td: &TypeData, k: usize) -> Vec<f64> {
    let act = &td.active[&k];
    let mut v: Vec<(f64, usize)> = (0..td.idx.len()).filter(|&i| act[i]).map(|i| (s.ccc[td.idx[i] * s.nlr + k], i)).collect();
    v.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    let na = v.len() as f64;
    let mut out = vec![0.0; td.idx.len()];
    let mut a = 0;
    while a < v.len() {
        let mut b = a;
        while b + 1 < v.len() && v[b + 1].0 == v[a].0 {
            b += 1;
        }
        let r = (a + b) as f64 / 2.0 + 1.0;
        for t in a..=b {
            out[v[t].1] = r / na;
        }
        a = b + 1;
    }
    out
}

/// Design from intercept, z(log N), the given main-effect columns, the MEM basis and optional fixed columns.
fn design_cols(td: &TypeData, set: &Settings, zoff: &[f64], mains: &[&[f64]], fixed: &[&[f64]]) -> Design {
    let n = td.idx.len();
    let p = 2 + mains.len() + set.m0 + fixed.len();
    let mut x = vec![0.0; n * p];
    for i in 0..n {
        let row = &mut x[i * p..(i + 1) * p];
        row[0] = 1.0;
        row[1] = zoff[i];
        for (j, c) in mains.iter().enumerate() {
            row[2 + j] = c[i];
        }
        for m in 0..set.m0 {
            row[2 + mains.len() + m] = td.phi[m][i];
        }
        for (j, c) in fixed.iter().enumerate() {
            row[2 + mains.len() + set.m0 + j] = c[i];
        }
    }
    Design { n, p, x }
}

fn effects(s: &Sample, set: &Settings, types: &[TypeData], out: &str, file: &str) {
    let t = read_tsv(file);
    assert!(t.header == ["cell_type", "tf", "lr1", "lr2"], "--effects: TSV with columns cell_type, tf, lr1, lr2");
    let mut want: BTreeMap<(usize, String), Vec<(usize, usize)>> = BTreeMap::new();
    let mut skipped = Vec::new();
    for r in t.rows.iter().filter(|r| r.len() == 4) {
        let ti = types.iter().position(|td| td.name == r[0]);
        let kk = |nm: &str| s.lr.iter().position(|x| x == nm);
        let hit = ti.zip(kk(&r[2])).zip(kk(&r[3])).and_then(|((ti, k1), k2)| {
            let c = types[ti].cand.get(&r[1])?;
            c.pairs.iter().find(|p| p.0 == k1 && p.1 == k2).map(|_| (ti, k1, k2))
        });
        match hit {
            Some((ti, k1, k2)) => want.entry((ti, r[1].clone())).or_default().push((k1, k2)),
            None => skipped.push(r.join("|")),
        }
    }
    for k in &skipped {
        println!("  effects: not a candidate pair, skipped: {k}");
    }
    let results: Vec<(Vec<Vec<String>>, Vec<Vec<String>>)> = want
        .par_iter()
        .map(|((ti, tf), pairs)| {
            let td = &types[*ti];
            let (y, off, _) = design_for(s, set, td, tf);
            let zoff = zscore(&off);
            let mains = &td.cand[tf].mains;
            let ind: Vec<Vec<f64>> = mains.iter().map(|k| td.active[k].iter().map(|&b| b as u8 as f64).collect()).collect();
            let grd: Vec<Vec<f64>> = mains.iter().map(|&k| graded(s, td, k)).collect();
            let gref: Vec<&[f64]> = grd.iter().map(|v| v.as_slice()).collect();
            let both: Vec<&[f64]> = ind.iter().chain(grd.iter()).map(|v| v.as_slice()).collect();
            let dg = design_cols(td, set, &zoff, &gref, &[]);
            let (mug, convg, _, betag) = dg.fit(&y, &off, None, None, set.ridge);
            let (mut rows, mut cells) = (Vec::new(), Vec::new());
            for &(k1, k2) in pairs {
                let pos = |k: usize| mains.iter().position(|&m| m == k).unwrap();
                let (s1, s2) = (&grd[pos(k1)], &grd[pos(k2)]);
                let (a1, a2) = (&ind[pos(k1)], &ind[pos(k2)]);
                let prod: Vec<f64> = s1.iter().zip(s2.iter()).map(|(a, b)| a * b).collect();
                let co: Vec<f64> = a1.iter().zip(a2.iter()).map(|(a, b)| a * b).collect();
                let rg = if convg { refit_pair(&dg, &y, &off, &prod, &betag, &mug, set.ridge) } else {
                    RefitOut { g: f64::NAN, se: f64::NAN, p_wald: f64::NAN, p_lrt: f64::NAN, obs: f64::NAN, exp: f64::NAN, converged: false }
                };
                let dh = design_cols(td, set, &zoff, &both, &[&co]);
                let (muh, convh, _, betah) = dh.fit(&y, &off, None, None, set.ridge);
                let rh = if convh { refit_pair(&dh, &y, &off, &prod, &betah, &muh, set.ridge) } else {
                    RefitOut { g: f64::NAN, se: f64::NAN, p_wald: f64::NAN, p_lrt: f64::NAN, obs: f64::NAN, exp: f64::NAN, converged: false }
                };
                let on: Vec<usize> = (0..co.len()).filter(|&i| co[i] > 0.0).collect();
                let mut pc: Vec<f64> = on.iter().map(|&i| prod[i]).collect();
                pc.sort_by(|a, b| a.partial_cmp(b).unwrap());
                let med = if pc.is_empty() { f64::NAN } else if pc.len() % 2 == 1 { pc[pc.len() / 2] } else { (pc[pc.len() / 2 - 1] + pc[pc.len() / 2]) / 2.0 };
                let (l1, l2) = (s.lr[k1].clone(), s.lr[k2].clone());
                rows.push(vec![
                    td.name.clone(), tf.clone(), l1.clone(), l2.clone(), on.len().to_string(), fmt(med),
                    fmt(rg.g), fmt(rg.se), fmt(rg.p_wald), fmt(rg.p_lrt), rbool(rg.converged),
                    fmt(rh.g), fmt(rh.se), fmt(rh.p_wald), fmt(rh.p_lrt), rbool(rh.converged),
                ]);
                for &i in &on {
                    cells.push(vec![
                        td.name.clone(), tf.clone(), l1.clone(), l2.clone(), s.cells[td.idx[i]].clone(),
                        fmt(s1[i]), fmt(s2[i]), fmt(rg.g * prod[i]),
                    ]);
                }
            }
            (rows, cells)
        })
        .collect();
    let mut ew = CsvWriter::new(&format!("{out}/effects_raw.csv"));
    ew.row(&["cell_type", "tf", "lr1", "lr2", "coactive", "s_prod_median", "g_graded", "se_graded", "p_wald_graded", "p_lrt_graded", "converged_graded", "g_intensity", "se_intensity", "p_wald_intensity", "p_lrt_intensity", "converged_intensity"]);
    let mut cw = CsvWriter::new(&format!("{out}/effect_cells.csv"));
    cw.row(&["cell_type", "tf", "lr1", "lr2", "cell", "s1", "s2", "log_effect"]);
    for (rows, cells) in &results {
        for r in rows {
            ew.row(r);
        }
        for r in cells {
            cw.row(r);
        }
    }
    println!("effects: {} pairs in {} (type, TF) fits; {} skipped", results.iter().map(|r| r.0.len()).sum::<usize>(), results.len(), skipped.len());
}

// ---------------------------------------------------------------- calibration (optional)
fn calibrate(a: &Args, s: &Sample, set: &Settings, types: &[TypeData], out: &str) {
    let npairs = a.usize("npairs", 200);
    let null_reps = a.usize("null-reps", 20);
    let power_reps = a.usize("power-reps", 5);
    let effect = a.f64("effect", 0.2);
    let strong_tau = a.f64("strong-tau", 20.0);
    let seed = a.usize("seed", 3) as u64;
    let mut all: Vec<(usize, String, usize, usize)> = Vec::new();
    for (ti, td) in types.iter().enumerate() {
        for tf in tested_tfs(s, set, td) {
            for &(k1, k2, _) in &td.cand[tf].pairs {
                all.push((ti, tf.clone(), k1, k2));
            }
        }
    }
    let mut rng = Rng::new(seed);
    rng.shuffle(&mut all);
    all.truncate(npairs);
    // per type: match the spatial noise to the median Moran's I of real Pearson residuals
    let mut tau = vec![0.0; types.len()];
    let mut info = CsvWriter::new(&format!("{out}/calibration_noise.csv"));
    info.row(&["cell_type", "real_resid_moran_median", "tau", "strong_tau"]);
    for (ti, td) in types.iter().enumerate() {
        let mut mis: Vec<f64> = all
            .iter()
            .filter(|t| t.0 == ti)
            .take(25)
            .filter_map(|(_, tf, _, _)| {
                let (y, off, d) = design_for(s, set, td, tf);
                let (mu, conv, _, _) = d.fit(&y, &off, None, None, set.ridge);
                conv.then(|| morans_i(&td.adj, &score_basis(&d, &y, &mu).resid))
            })
            .collect();
        mis.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let target = if mis.is_empty() { 0.0 } else if mis.len() % 2 == 1 { mis[mis.len() / 2] } else { 0.5 * (mis[mis.len() / 2 - 1] + mis[mis.len() / 2]) };
        let (mut lo, mut hi) = (1e-3f64, 1e3f64);
        let mut r2 = Rng::new(seed + 17 + ti as u64);
        for _ in 0..25 {
            let mid = (lo * hi).sqrt();
            let mi = (0..3).map(|_| morans_i(&td.adj, &smooth_field(&td.adj, mid, &mut r2))).sum::<f64>() / 3.0;
            if mi < target { lo = mid } else { hi = mid }
        }
        tau[ti] = (lo * hi).sqrt();
        info.row(&[td.name.clone(), fmt(target), fmt(tau[ti]), fmt(strong_tau)]);
    }
    drop(info);
    let rows: Vec<Vec<Vec<String>>> = all
        .par_iter()
        .enumerate()
        .map(|(sid, (ti, tf, k1, k2))| {
            let td = &types[*ti];
            let mut rng = Rng::new(seed * 1_000_003 + sid as u64);
            let (y, off, d) = design_for(s, set, td, tf);
            let (mu0, conv, _, beta0) = d.fit(&y, &off, None, None, set.ridge);
            if !conv {
                return Vec::new();
            }
            let ones = pair_ones(td, *k1, *k2);
            let mut pcol = vec![0.0; d.n];
            for &i in &ones {
                pcol[i] = 1.0;
            }
            let xs: Vec<f64> = td.idx.iter().map(|&i| s.x_um[i]).collect();
            let ys: Vec<f64> = td.idx.iter().map(|&i| s.y_um[i]).collect();
            let mut cols: Vec<(Vec<f64>, &str, &str, usize)> = Vec::new();
            for r in 0..null_reps {
                cols.push((mu0.iter().map(|&m| poisson(&mut rng, m)).collect(), "null", "poisson", r));
                let u = smooth_field(&td.adj, tau[*ti], &mut rng);
                cols.push((mu0.iter().zip(&u).map(|(&m, &v)| poisson(&mut rng, m * (0.3 * v - 0.045).exp())).collect(), "null", "poisson_spatial", r));
                let u = smooth_field(&td.adj, strong_tau, &mut rng);
                cols.push((mu0.iter().zip(&u).map(|(&m, &v)| poisson(&mut rng, m * (0.5 * v - 0.125).exp())).collect(), "null", "poisson_spatial_strong", r));
            }
            for r in 0..power_reps {
                let u = smooth_field(&td.adj, tau[*ti], &mut rng);
                let base: Vec<f64> = mu0.iter().zip(&u).map(|(&m, &v)| m * (0.3 * v - 0.045).exp()).collect();
                let ang = rng.f64() * std::f64::consts::TAU;
                let proj: Vec<f64> = (0..d.n).map(|i| xs[i] * ang.cos() + ys[i] * ang.sin()).collect();
                let mut sorted = proj.clone();
                sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
                let med = if d.n % 2 == 1 { sorted[d.n / 2] } else { 0.5 * (sorted[d.n / 2 - 1] + sorted[d.n / 2]) };
                let c = if ones.is_empty() { rng.below(d.n) } else { ones[rng.below(ones.len())] };
                for (sig, gs) in [
                    ("const", vec![effect; d.n]),
                    ("switch", proj.iter().map(|p| effect * ((p - med) / 100.0).tanh()).collect::<Vec<f64>>()),
                    ("hotspot", (0..d.n).map(|i| 2.0 * effect * (-((xs[i] - xs[c]).powi(2) + (ys[i] - ys[c]).powi(2)) / (2.0 * 100.0f64.powi(2))).exp()).collect::<Vec<f64>>()),
                ] {
                    let yy = (0..d.n).map(|i| poisson(&mut rng, base[i] * (gs[i] * pcol[i]).clamp(-3.0, 3.0).exp())).collect();
                    cols.push((yy, sig, "poisson_spatial", r));
                }
            }
            cols.into_iter()
                .map(|(yc, scen, noise, r)| {
                    let (mu, conv, _, beta) = d.fit(&yc, &off, None, Some(beta0.clone()), set.ridge);
                    let (mut ps, mut pw, mut pl) = (f64::NAN, f64::NAN, f64::NAN);
                    if conv {
                        if let Some(o) = score_pair(&score_basis(&d, &yc, &mu), &ones) {
                            ps = o.p;
                        }
                        let rf = refit_pair(&d, &yc, &off, &pcol, &beta, &mu, set.ridge);
                        pw = rf.p_wald;
                        pl = rf.p_lrt;
                    }
                    vec![sid.to_string(), td.name.clone(), tf.clone(), s.lr[*k1].clone(), s.lr[*k2].clone(), scen.to_string(), noise.to_string(), r.to_string(), rbool(conv), fmt(ps), fmt(pw), fmt(pl)]
                })
                .collect()
        })
        .collect();
    let mut w = CsvWriter::new(&format!("{out}/calibration.csv"));
    w.row(&["sid", "cell_type", "tf", "lr1", "lr2", "scenario", "noise", "rep", "converged", "p_score", "p_wald", "p_lrt"]);
    let mut summ: BTreeMap<(String, String), [f64; 7]> = BTreeMap::new();
    for r in rows.iter().flatten() {
        w.row(r);
        let e = summ.entry((r[5].clone(), r[6].clone())).or_insert([0.0; 7]);
        e[0] += 1.0;
        for (j, col) in [9usize, 10, 11].iter().enumerate() {
            if let Ok(p) = r[*col].parse::<f64>() {
                if p.is_finite() {
                    e[1 + 2 * j] += 1.0;
                    e[2 + 2 * j] += (p < 0.05) as u8 as f64;
                }
            }
        }
    }
    let mut sw = CsvWriter::new(&format!("{out}/calibration_rejection_alpha05.csv"));
    sw.row(&["scenario", "noise", "n", "p_score", "p_wald", "p_lrt"]);
    for ((scen, noise), e) in summ {
        sw.row(&[scen, noise, fmt(e[0]), fmt(e[2] / e[1].max(1.0)), fmt(e[4] / e[3].max(1.0)), fmt(e[6] / e[5].max(1.0))]);
    }
}
