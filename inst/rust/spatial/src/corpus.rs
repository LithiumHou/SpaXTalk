use crate::io::*;
use std::collections::HashMap;

pub use crate::io::Meta;

/// 全量推断结果的共享数据模型（Rust core 输出 = outputs/rust_all）。
pub struct Corpus {
    pub meta: Meta,
    pub n: usize,
    pub lr: Vec<String>,       // LR 对名 "Ligand=Receptor"
    pub nlr: usize,
    pub lr_rec: Vec<String>,   // 受体基因名（'=' 后段）
    pub lr_path: Vec<String>,  // KEGG 通路名（按 LRDB 匹配，缺失 "-"）
    pub v: Vec<f64>,           // CCC_agg：cell × LR，行主序
    pub edge_names: Vec<String>,
    pub edges: Vec<(String, String)>, // (受体基因, 靶基因)
    pub nedge: usize,
    pub beta: Vec<f64>,        // edge × cell，行主序
    pub theta: f64,            // 1e-5 × max|beta|
    pub receptors: Vec<String>,
    pub rec_idx: HashMap<String, usize>,
    pub lr_to_rec: Vec<usize>, // LR 列 → 受体通道索引（无 GRN 边 = usize::MAX）
}


/// DB 文件名解析：优先中性名 LRDB/RTDB，回退历史 *_human/*_mouse 命名。
pub fn resolve_db(inputs: &str, base: &str) -> String {
    for suffix in ["", "_human", "_mouse"] {
        let p = format!("{}/{}{}.tsv", inputs, base, suffix);
        if std::path::Path::new(&p).exists() {
            return p;
        }
    }
    format!("{}/{}_mouse.tsv", inputs, base)
}

pub fn load_corpus(rust_all: &str, inputs: &str) -> Corpus {
    let meta = read_meta(&format!("{}/meta.csv", inputs));
    let n = meta.cells.len();

    let lr = read_names(&format!("{}/ccc_names_lr.txt", rust_all));
    let rec_ccc = read_names(&format!("{}/ccc_names_receiver.txt", rust_all));
    assert_eq!(rec_ccc.len(), n);
    for (a, b) in rec_ccc.iter().zip(meta.cells.iter()) {
        assert_eq!(a, b, "receiver order != meta order");
    }
    let nlr = lr.len();
    let v = read_f64(&format!("{}/ccc_values.f64", rust_all), n, nlr);
    let lr_rec: Vec<String> = lr.iter().map(|s| s.split('=').nth(1).unwrap().to_string()).collect();

    let lrdb = read_tsv(&resolve_db(inputs, "LRDB"));
    let ip_from = lrdb.header.iter().position(|h| h == "From").unwrap();
    let ip_to = lrdb.header.iter().position(|h| h == "To").unwrap();
    let ip_pw = lrdb.header.iter().position(|h| h == "Pathway").unwrap();
    let mut pmap: HashMap<String, String> = HashMap::new();
    for r in &lrdb.rows {
        pmap.entry(format!("{}={}", r[ip_from], r[ip_to]))
            .or_insert_with(|| r[ip_pw].clone());
    }
    let lr_path: Vec<String> = lr.iter().map(|s| pmap.get(s).cloned().unwrap_or("-".into())).collect();

    let edge_names = read_names(&format!("{}/grn_names_edge.txt", rust_all));
    let rec_grn = read_names(&format!("{}/grn_names_receiver.txt", rust_all));
    assert_eq!(rec_grn, meta.cells);
    let edges: Vec<(String, String)> = edge_names
        .iter()
        .map(|s| {
            let mut it = s.split('=');
            (it.next().unwrap().to_string(), it.next().unwrap().to_string())
        })
        .collect();
    let nedge = edges.len();
    let beta = read_f64(&format!("{}/grn_beta_values.f64", rust_all), nedge, n);
    let theta = 1e-5 * beta.iter().fold(0.0f64, |a, &b| a.max(b.abs()));

    let mut receptors: Vec<String> = edges.iter().map(|e| e.0.clone()).collect();
    receptors.sort();
    receptors.dedup();
    let rec_idx: HashMap<String, usize> =
        receptors.iter().enumerate().map(|(i, s)| (s.clone(), i)).collect();
    let lr_to_rec: Vec<usize> = lr_rec
        .iter()
        .map(|g| rec_idx.get(g).map(|&i| i).unwrap_or(usize::MAX))
        .collect();

    Corpus {
        meta, n, lr, nlr, lr_rec, lr_path, v, edge_names, edges, nedge, beta, theta,
        receptors, rec_idx, lr_to_rec,
    }
}

impl Corpus {
    /// 每细胞 XT 总量（阈值 θ），a = agg_receptor 结果
    pub fn xt_total(&self, a: &[f64]) -> Vec<f64> {
        let nrec = self.receptors.len();
        let mut xt = vec![0.0f64; self.n];
        for e in 0..self.nedge {
            let ri = self.rec_idx[&self.edges[e].0];
            let brow = e * self.n;
            for c in 0..self.n {
                let b = self.beta[brow + c].abs();
                if b >= self.theta {
                    xt[c] += a[c * nrec + ri] * b;
                }
            }
        }
        xt
    }
}

/// 用 V（cell×LR）聚合出 cell×receptor 活性 A（并行按行）
pub fn agg_receptor(c: &Corpus) -> Vec<f64> {
    use rayon::prelude::*;
    let nrec = c.receptors.len();
    let a: Vec<Vec<f64>> = (0..c.n)
        .into_par_iter()
        .map(|i| {
            let mut r = vec![0.0f64; nrec];
            let row = &c.v[i * c.nlr..(i + 1) * c.nlr];
            for l in 0..c.nlr {
                let ri = c.lr_to_rec[l];
                if ri != usize::MAX {
                    r[ri] += row[l];
                }
            }
            r
        })
        .collect();
    let mut out = vec![0.0f64; c.n * nrec];
    for (i, r) in a.into_iter().enumerate() {
        out[i * nrec..(i + 1) * nrec].copy_from_slice(&r);
    }
    out
}
