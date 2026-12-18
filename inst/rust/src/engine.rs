// spax-core: SpaXTalk 核心流程（Identify_neighbor_list / InferCCC / InferGRN）的 Rust 实现。
//
// 语义严格对齐 R 源码 R/Inference.R：
//  - 邻居：self_neighbor=FALSE（不含自身），dist<=阈值，exp(-d^2) 衰减，按行归一化
//  - CCC：LRDB 先 !duplicated(全行) 再过滤 From/To 存在于表达矩阵；
//         LR_mat[i,s] = L[From_i, s] * decay_s * R[To_i, r]；输出按 sender 聚合的 receiver x LR
//  - GRN：exp_thres 过滤 receiver 中的表达比例；RTDB 按 To 分组按 PPR 降序取前 PPR_top
//         （优先较高的 PPR 分数；并列按原行序）；
//         M = A^T A + blkdiag(0, (lambda*L) * p)，L = diag(rowSums W) - W（非对称）；
//         直接稀疏 LU 是 R 的瓶颈，这里用 Jacobi 右预条件 GMRES + 与 R 相同的
//         ridge 升级阶梯（scale * [1e-8,1e-6,1e-4,1e-2]），失败则置 0（对齐 NA->0）。
//
// 输入：outputs/rust_inputs/（export_rust_inputs.R 导出）
// 输出：<out>/<tag>_{ccc,beta,alpha}_values.f64 + 名称文件（R readBin 可读）

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::time::Instant;

use rayon::prelude::*;

// ---------------- CSR 稀疏矩阵（行=gene） ----------------
struct Csr {
    nrows: usize,
    ncols: usize,
    row_ptr: Vec<usize>,
    col: Vec<u32>,
    val: Vec<f64>,
}

fn read_mm(path: &str) -> Csr {
    let f = File::open(path).unwrap_or_else(|e| panic!("open {}: {}", path, e));
    let mut lines = BufReader::new(f).lines();
    let mut header = String::new();
    loop {
        let l = lines.next().unwrap().unwrap();
        if !l.starts_with('%') {
            header = l;
            break;
        }
    }
    let mut it = header.split_whitespace();
    let nrows: usize = it.next().unwrap().parse().unwrap();
    let ncols: usize = it.next().unwrap().parse().unwrap();
    let nnz: usize = it.next().unwrap().parse().unwrap();

    let mut rows = vec![0u32; nnz];
    let mut cols = vec![0u32; nnz];
    let mut vals = vec![0.0f64; nnz];
    let mut row_count = vec![0usize; nrows + 1];
    for k in 0..nnz {
        let l = lines.next().unwrap().unwrap();
        let mut p = l.split_whitespace();
        let i: u32 = p.next().unwrap().parse().unwrap();
        let j: u32 = p.next().unwrap().parse().unwrap();
        let v: f64 = p.next().unwrap().parse().unwrap();
        rows[k] = i - 1;
        cols[k] = j - 1;
        vals[k] = v;
        row_count[i as usize] += 1;
    }
    // 行前缀和 + 计数排序填充（保持列在行内升序：MM 文件按列主序，
    // 同列内行升序，故按行计数排序后行内列自然升序）
    let mut row_ptr = vec![0usize; nrows + 1];
    for r in 0..nrows {
        row_ptr[r + 1] = row_ptr[r] + row_count[r + 1];
    }
    let mut cur = row_ptr.clone();
    let mut col = vec![0u32; nnz];
    let mut val = vec![0.0f64; nnz];
    for k in 0..nnz {
        let r = rows[k] as usize;
        let pos = cur[r];
        cur[r] += 1;
        col[pos] = cols[k];
        val[pos] = vals[k];
    }
    Csr {
        nrows,
        ncols,
        row_ptr,
        col,
        val,
    }
}

impl Csr {
    fn dense_row(&self, r: usize) -> Vec<f64> {
        let mut out = vec![0.0f64; self.ncols];
        for t in self.row_ptr[r]..self.row_ptr[r + 1] {
            out[self.col[t] as usize] = self.val[t];
        }
        out
    }
}

// ---------------- GMRES（Jacobi 右预条件，带重启） ----------------
fn gmres(
    mv: &mut dyn FnMut(&[f64], &mut [f64]),
    pc: &mut dyn FnMut(&[f64], &mut [f64]),
    b: &[f64],
    x: &mut [f64],
    bnorm: f64,
    restart: usize,
    max_mv: usize,
    tol_rel: f64,
    mv_used_total: &mut usize,
) -> bool {
    let dim = b.len();
    let tol = tol_rel * bnorm.max(1.0);
    let mut v: Vec<Vec<f64>> = vec![vec![0.0; dim]; restart + 1];
    let hcols = restart + 1;
    let mut h = vec![0.0f64; restart * hcols];
    let mut cs = vec![0.0f64; restart];
    let mut sn = vec![0.0f64; restart];
    let mut g = vec![0.0f64; restart + 1];
    let mut z = vec![0.0f64; dim];
    let mut av = vec![0.0f64; dim];
    let mut wvec = vec![0.0f64; dim];

    let mut beta = 0.0f64;
    // Correct initial residual also for --gmres-warm and ridge retries.
    mv(x, &mut av);
    for i in 0..dim {
        wvec[i] = b[i] - av[i];
    }
    pc(&wvec, &mut z);
    for i in 0..dim {
        beta += z[i] * z[i];
    }
    beta = beta.sqrt();
    if beta <= tol {
        return true;
    }

    let mut total_mv = 0usize;
    let mut y = vec![0.0f64; restart + 1];

    loop {
        if total_mv >= max_mv {
            *mv_used_total += total_mv;
            return false;
        }
        for i in 0..dim {
            v[0][i] = z[i] / beta;
        }
        for e in h.iter_mut() {
            *e = 0.0;
        }
        for e in g.iter_mut() {
            *e = 0.0;
        }
        g[0] = beta;

        let mut happy = false;
        let mut jj = 0usize;
        for j in 0..restart {
            mv(&v[j], &mut av);
            total_mv += 1;
            pc(&av, &mut wvec);
            for i in 0..=j {
                let mut d = 0.0;
                for t in 0..dim {
                    d += wvec[t] * v[i][t];
                }
                h[j * hcols + i] = d;
                if d != 0.0 {
                    for t in 0..dim {
                        wvec[t] -= d * v[i][t];
                    }
                }
            }
            let mut wn = 0.0;
            for t in 0..dim {
                wn += wvec[t] * wvec[t];
            }
            let hnext = wn.sqrt();
            if hnext > 1e-300 {
                for t in 0..dim {
                    v[j + 1][t] = wvec[t] / hnext;
                }
            }
            for i in 0..j {
                let hi = h[j * hcols + i];
                let hi1 = h[j * hcols + i + 1];
                h[j * hcols + i] = cs[i] * hi + sn[i] * hi1;
                h[j * hcols + i + 1] = -sn[i] * hi + cs[i] * hi1;
            }
            let denom = h[j * hcols + j].hypot(hnext);
            if denom > 0.0 {
                cs[j] = h[j * hcols + j] / denom;
                sn[j] = hnext / denom;
            } else {
                cs[j] = 1.0;
                sn[j] = 0.0;
            }
            h[j * hcols + j] = denom;
            h[j * hcols + j + 1] = 0.0;
            g[j + 1] = -sn[j] * g[j];
            g[j] = cs[j] * g[j];
            jj = j;

            if g[j + 1].abs() <= tol {
                back_sub_and_update(&h, hcols, &g, &mut y, &v, x, j);
                *mv_used_total += total_mv;
                return true;
            }
            if hnext <= 1e-300 {
                happy = true;
                break;
            }
            if total_mv >= max_mv {
                break;
            }
        }
        back_sub_and_update(&h, hcols, &g, &mut y, &v, x, jj);
        mv(x, &mut av);
        total_mv += 1;
        beta = 0.0;
        for i in 0..dim {
            wvec[i] = b[i] - av[i];
        }
        pc(&wvec, &mut z);
        for i in 0..dim {
            beta += z[i] * z[i];
        }
        beta = beta.sqrt();
        if beta <= tol {
            *mv_used_total += total_mv;
            return true;
        }
        if happy {
            *mv_used_total += total_mv;
            return false;
        }
    }
}

// 稠密 LU（部分主元），供两级预条件的粗网格求解（cdim 很小）
fn lu_decompose(a: &mut [f64], n: usize) -> Option<Vec<usize>> {
    let mut piv: Vec<usize> = (0..n).collect();
    for col in 0..n {
        let mut pmax = col;
        let mut amax = a[col * n + col].abs();
        for r in col + 1..n {
            let v = a[r * n + col].abs();
            if v > amax {
                amax = v;
                pmax = r;
            }
        }
        if amax < 1e-300 {
            return None;
        }
        if pmax != col {
            piv.swap(col, pmax);
            for c in 0..n {
                a.swap(col * n + c, pmax * n + c);
            }
        }
        let pv = a[col * n + col];
        for r in col + 1..n {
            let m = a[r * n + col] / pv;
            a[r * n + col] = m;
            if m != 0.0 {
                for c in col + 1..n {
                    a[r * n + c] -= m * a[col * n + c];
                }
            }
        }
    }
    Some(piv)
}
fn lu_solve_inplace(a: &[f64], piv: &[usize], x: &mut [f64]) {
    let n = piv.len();
    let mut b = vec![0.0f64; n];
    for i in 0..n {
        b[i] = x[piv[i]];
    }
    for i in 0..n {
        let mut s = b[i];
        for j in 0..i {
            s -= a[i * n + j] * b[j];
        }
        b[i] = s;
    }
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in i + 1..n {
            s -= a[i * n + j] * b[j];
        }
        b[i] = s / a[i * n + i];
    }
    x.copy_from_slice(&b);
}

fn back_sub_and_update(
    h: &[f64],
    hcols: usize,
    g: &[f64],
    y: &mut [f64],
    v: &[Vec<f64>],
    x: &mut [f64],
    j: usize,
) {
    for i in (0..=j).rev() {
        let mut s = g[i];
        for k in i + 1..=j {
            s -= h[k * hcols + i] * y[k];
        }
        let d = h[i * hcols + i];
        y[i] = if d.abs() > 1e-300 { s / d } else { 0.0 };
    }
    let dim = x.len();
    for i in 0..=j {
        if y[i] != 0.0 {
            for t in 0..dim {
                x[t] += y[i] * v[i][t];
            }
        }
    }
    for i in 0..=j {
        y[i] = 0.0;
    }
}

// ---------------- 主流程 ----------------
pub fn run_stage(stage: &str) {
    assert!(["all", "ccc", "grn"].contains(&stage));
    let args: Vec<String> = std::env::args().collect();
    let mut inputs = String::from("outputs/rust_inputs");
    let mut out = String::from("outputs/rust");
    let mut receivers_file: Option<String> = None;
    let mut gmres_restart = 60usize;
    let mut gmres_tol = 1e-10f64;
    let mut gmres_warm = false;
    let mut mg = 0usize;
    let mut mg_eps = 0.0f64;
    let mut lambda = 1.0f64;
    let mut exp_thres = 0.25f64;
    let mut ppr_top = if stage == "all" { 5usize } else { 10usize };
    let mut tf_file: Option<String> = None;
    let mut dist_threshold = 2.5f64;
    let mut coord_unit_um = 1.0f64;
    let mut radius_um: Option<f64> = None;
    let mut decay_scale_um: Option<f64> = None;
    let mut self_neighbor = false;
    let mut threads: usize = 0;
    let mut dump_neighbors: Option<String> = None;
    let mut dump_kept_genes: Option<String> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--inputs" => {
                inputs = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out = args[i + 1].clone();
                i += 2;
            }
            "--receivers" => {
                receivers_file = Some(args[i + 1].clone());
                i += 2;
            }
            "--tf-list" => {
                tf_file = Some(args[i + 1].clone());
                i += 2;
            }
            "--lambda" => {
                lambda = args[i + 1].parse().unwrap();
                i += 2;
            }
            "--exp-thres" => {
                exp_thres = args[i + 1].parse().unwrap();
                i += 2;
            }
            "--ppr-top" => {
                ppr_top = args[i + 1].parse().unwrap();
                i += 2;
            }
            "--dist-threshold" => {
                dist_threshold = args[i + 1].parse().unwrap();
                i += 2;
            }
            "--coord-unit-um" => {
                coord_unit_um = args[i + 1].parse().unwrap();
                i += 2;
            }
            "--radius-um" => {
                radius_um = Some(args[i + 1].parse().unwrap());
                i += 2;
            }
            "--decay-scale-um" => {
                decay_scale_um = Some(args[i + 1].parse().unwrap());
                i += 2;
            }
            "--self-neighbor" => {
                self_neighbor = true;
                i += 1;
            }
            "--threads" => {
                threads = args[i + 1].parse().unwrap();
                i += 2;
            }
            "--dump-neighbors" => {
                dump_neighbors = Some(args[i + 1].clone());
                i += 2;
            }
            "--dump-kept-genes" => {
                dump_kept_genes = Some(args[i + 1].clone());
                i += 2;
            }
            "--gmres-restart" => {
                gmres_restart = args[i + 1].parse().unwrap();
                i += 2;
            }
            "--gmres-tol" => {
                gmres_tol = args[i + 1].parse().unwrap();
                i += 2;
            }
            "--gmres-warm" => {
                gmres_warm = true;
                i += 1;
            }
            "--mg" => {
                mg = args[i + 1].parse().unwrap();
                i += 2;
            }
            "--mg-eps" => {
                mg_eps = args[i + 1].parse().unwrap();
                i += 2;
            }
            other => panic!("unknown arg: {}", other),
        }
    }
    assert!(coord_unit_um.is_finite() && coord_unit_um > 0.0);
    if stage != "all" {
        assert!(radius_um.is_some(), "--radius-um must be explicitly specified");
        assert!(decay_scale_um.is_some(), "--decay-scale-um must be explicitly specified");
    }
    if stage == "grn" { assert!(tf_file.is_some(), "--tf-list is required before GRN fitting"); }
    let radius = radius_um.unwrap_or(dist_threshold * coord_unit_um);
    let decay_scale = decay_scale_um.unwrap_or(coord_unit_um);
    assert!(radius.is_finite() && radius >= 0.0 && decay_scale.is_finite() && decay_scale > 0.0);
    dist_threshold = radius / coord_unit_um;
    assert!(lambda.is_finite() && lambda >= 0.0 && gmres_restart > 0);
    if threads > 0 {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build_global()
            .unwrap();
    }
    std::fs::create_dir_all(&out).unwrap();
    std::fs::write(format!("{}/core_config.tsv", out), format!("key\tvalue\ncoord_unit_um\t{}\nradius_um\t{}\ndecay_scale_um\t{}\nself_neighbor\t{}\nlambda\t{}\nexp_thres\t{}\nppr_top\t{}\n", coord_unit_um, radius, decay_scale, self_neighbor, lambda, exp_thres, ppr_top)).unwrap();

    let t0 = Instant::now();
    std::fs::copy(format!("{}/core_config.tsv",out),format!("{}/{}_config.tsv",out,stage)).unwrap();
    let el = |t: Instant| format!("{:.2}s", t.elapsed().as_secs_f64());

    // ---- 读输入 ----
    let genes: Vec<String> = read_lines(&format!("{}/genes.txt", inputs));
    let cells: Vec<String> = read_lines(&format!("{}/cells.txt", inputs));
    let gene_idx: HashMap<String, usize> = genes
        .iter()
        .enumerate()
        .map(|(k, g)| (g.clone(), k))
        .collect();
    let csr = read_mm(&format!("{}/exp_data.mtx", inputs));
    assert_eq!(csr.nrows, genes.len());
    assert_eq!(csr.ncols, cells.len());
    let n_cells = csr.ncols;

    // meta.csv: cell,x,y,annotation
    let (mut xs, mut ys, mut annos): (Vec<f64>, Vec<f64>, Vec<String>) =
        (Vec::new(), Vec::new(), Vec::new());
    {
        let f = BufReader::new(File::open(format!("{}/meta.csv", inputs)).unwrap());
        let mut lines = f.lines();
        lines.next().unwrap().unwrap(); // header
        for l in lines {
            let l = l.unwrap();
            let p = csv_record(&l);
            assert_eq!(p[0], cells[xs.len()]);
            xs.push(p[1].parse().unwrap());
            ys.push(p[2].parse().unwrap());
            annos.push(p[3].to_string());
        }
    }
    assert_eq!(xs.len(), n_cells);
    assert!(xs.iter().chain(ys.iter()).all(|x| x.is_finite()));
    assert!(
        csr.val.iter().all(|v| v.is_finite()),
        "expression must be finite"
    );

    // receivers：全部细胞 或 指定文件（升序索引，对应 R 中 intersect(receivers, allcells)）
    let receivers: Vec<usize> = match &receivers_file {
        None => (0..n_cells).collect(),
        Some(path) => {
            let want: HashSet<String> = read_lines(path).into_iter().collect();
            (0..n_cells).filter(|c| want.contains(&cells[*c])).collect()
        }
    };
    let is_receiver = {
        let mut v = vec![false; n_cells];
        for &r in &receivers {
            v[r] = true;
        }
        v
    };
    println!(
        "[{}] read inputs: {} genes x {} cells, receivers={}",
        el(t0),
        genes.len(),
        n_cells,
        receivers.len()
    );

    // ---- 邻居（对应 Identify_neighbor_list，exp decay + normalize，self 排除） ----
    let t1 = Instant::now();
    let th2 = dist_threshold * dist_threshold;
    // neighbors[k] 对应 receivers[k]；rec_pos[cell] = 其在 receivers 中的位置
    let neighbors: Vec<(Vec<u32>, Vec<f64>)> = receivers
        .par_iter()
        .map(|&r| {
            let mut cand: Vec<(f64, u32)> = Vec::new();
            for s in 0..n_cells {
                if s == r && !self_neighbor {
                    continue;
                }
                let dx = xs[s] - xs[r];
                let dy = ys[s] - ys[r];
                let d2 = dx * dx + dy * dy;
                if d2 <= th2 {
                    cand.push((d2, s as u32));
                }
            }
            cand.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
            let scale2 = (coord_unit_um / decay_scale).powi(2);
            // Shift the exponents to avoid underflow; normalization is unchanged.
            let min_d2 = cand.first().map(|c| c.0).unwrap_or(0.0);
            let w: Vec<f64> = cand
                .iter()
                .map(|c| (-(c.0 - min_d2) * scale2).exp())
                .collect();
            let sw: f64 = w.iter().sum();
            let w: Vec<f64> = w.iter().map(|x| x / sw).collect();
            let senders: Vec<u32> = cand.iter().map(|c| c.1).collect();
            (senders, w)
        })
        .collect();
    if let Some(path) = &dump_neighbors {
        let mut w = BufWriter::new(File::create(path).unwrap());
        for (ri, &r) in receivers.iter().enumerate() {
            let (senders, wt) = &neighbors[ri];
            for (k, &s) in senders.iter().enumerate() {
                writeln!(w, "{}\t{}\t{:.10e}", cells[r], cells[s as usize], wt[k]).unwrap();
            }
        }
    }
    println!("[{}] neighbors built", el(t1));

    // ---- CCC（对应 InferCCC；输出 sender 聚合后的 receiver x LR） ----
    let t1 = Instant::now();
    let lrdb = read_tsv(&resolve_db(inputs.as_str(), "LRDB"));
    let mut seen = HashSet::new();
    let mut lr_pairs: Vec<(usize, usize, String)> = Vec::new(); // (from_idx, to_idx, name)
    for row in &lrdb.rows {
        if row.len() < 2 {
            continue;
        }
        let key = row.join("\t");
        if !seen.insert(key) {
            continue; // R: LRDB[!duplicated(LRDB), ]
        }
        let f = gene_idx.get(&row[0]);
        let t = gene_idx.get(&row[1]);
        if let (Some(f), Some(t)) = (f, t) {
            lr_pairs.push((*f, *t, format!("{}={}", row[0], row[1])));
        }
    }
    let n_lr = lr_pairs.len();
    if stage != "grn" {
    // 涉及基因行密化
    let mut lr_gene_cache: HashMap<usize, Vec<f64>> = HashMap::new();
    for &(f, t, _) in &lr_pairs {
        lr_gene_cache.entry(f).or_insert_with(|| csr.dense_row(f));
        lr_gene_cache.entry(t).or_insert_with(|| csr.dense_row(t));
    }
    let ccc_mat: Vec<f64> = receivers
        .par_iter()
        .enumerate()
        .map(|(ri, &r)| {
            let (senders, w) = &neighbors[ri];
            let mut row = vec![0.0f64; n_lr];
            for (i, &(f, t, _)) in lr_pairs.iter().enumerate() {
                let rv = lr_gene_cache.get(&t).unwrap()[r];
                if rv == 0.0 {
                    continue;
                }
                let lig = lr_gene_cache.get(&f).unwrap();
                let mut s = 0.0;
                for (k, &snd) in senders.iter().enumerate() {
                    s += lig[snd as usize] * w[k];
                }
                row[i] = rv * s;
            }
            row
        })
        .collect::<Vec<Vec<f64>>>()
        .concat();
    write_names(
        &format!("{}/ccc_names_receiver.txt", out),
        &receivers
            .iter()
            .map(|&r| cells[r].clone())
            .collect::<Vec<_>>(),
    );
    write_names(
        &format!("{}/ccc_names_lr.txt", out),
        &lr_pairs.iter().map(|p| p.2.clone()).collect::<Vec<_>>(),
    );
    write_f64(&format!("{}/ccc_values.f64", out), &ccc_mat);
    println!(
        "[{}] CCC done: {} receivers x {} LR pairs",
        el(t1),
        receivers.len(),
        n_lr
    );
    }
    if stage == "ccc" { return; }

    // ---- GRN ----
    let t1 = Instant::now();
    let rtdb = read_tsv(&resolve_db(inputs.as_str(), "RTDB"));
    struct RtdbRow {
        from: usize,
        to: usize,
        ppr: f64,
        orig: u32,
    }
    let mut rtdb_rows: Vec<RtdbRow> = Vec::new();
    let tf_targets: Option<HashSet<String>> = tf_file.as_ref().map(|p| read_lines(p).into_iter().collect());
    for (k, row) in rtdb.rows.iter().enumerate() {
        if row.len() < 3 {
            continue;
        }
        if tf_targets.as_ref().is_some_and(|t| !t.contains(&row[1])) { continue; }
        let ppr: f64 = match row[2].parse::<f64>() {
            Ok(v) if v.is_finite() => v,
            _ => continue,
        };
        if let (Some(f), Some(t)) = (gene_idx.get(&row[0]), gene_idx.get(&row[1])) {
            rtdb_rows.push(RtdbRow {
                from: *f,
                to: *t,
                ppr,
                orig: k as u32,
            });
        }
    }
    if let Some(ref file) = tf_file {
        std::fs::copy(file,format!("{out}/TF_names_requested.txt")).unwrap();
    }
    // 基因过滤：在 receiver 中表达(>0)比例 > exp_thres
    let n_rec = receivers.len();
    let min_cnt = exp_thres * n_rec as f64;
    let candidate_genes: Vec<usize> = rtdb_rows
        .iter()
        .flat_map(|r| [r.from, r.to])
        .collect::<HashSet<_>>()
        .into_iter()
        .collect();
    let kept: HashSet<usize> = candidate_genes
        .par_iter()
        .filter(|&&g| {
            let (lo, hi) = (csr.row_ptr[g], csr.row_ptr[g + 1]);
            let mut cnt = 0usize;
            for t in lo..hi {
                if csr.val[t] > 0.0 && is_receiver[csr.col[t] as usize] {
                    cnt += 1;
                    if cnt as f64 > min_cnt {
                        break;
                    }
                }
            }
            cnt as f64 > min_cnt
        })
        .cloned()
        .collect();
    if let Some(path) = &dump_kept_genes {
        let mut gs: Vec<String> = kept.iter().map(|g| genes[*g].clone()).collect();
        gs.sort();
        write_names(path, &gs);
    }
    // LR 对（去重+过滤后）名称也导出，供与 R 端 LRDB_filtered 逐行比对
    write_names(
        &format!("{}/ccc_names_lr_used.txt", out),
        &lr_pairs.iter().map(|p| p.2.clone()).collect::<Vec<_>>(),
    );

    // RTDB_used：group_by(To) %>% arrange(desc(PPR)) %>% slice_head(n=PPR_top)
    // 组内 PPR 降序；并列按原行序。
    let mut groups: BTreeMap<usize, Vec<(f64, u32, usize)>> = BTreeMap::new(); // to -> (ppr, orig, from)
    for r in &rtdb_rows {
        if kept.contains(&r.from) && kept.contains(&r.to) {
            groups
                .entry(r.to)
                .or_default()
                .push((r.ppr, r.orig, r.from));
        }
    }
    struct Target {
        to_gene: usize,
        predictors: Vec<usize>,
        edge_rows: Vec<usize>, // 全局 edge 序号（本 target 的每个 predictor 一行）
    }
    let mut targets: Vec<Target> = Vec::new();
    let mut edge_names: Vec<String> = Vec::new();
    let mut used = BufWriter::new(File::create(format!("{out}/RTDB_used.tsv")).unwrap());
    writeln!(used,"From\tTo\tPPR\tsource_row").unwrap();
    for (&to, g) in &groups {
        let mut g2 = g.clone();
        g2.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then(a.1.cmp(&b.1)));
        g2.truncate(ppr_top);
        let mut t = Target {
            to_gene: to,
            predictors: Vec::new(),
            edge_rows: Vec::new(),
        };
        for &(ppr, orig, from) in &g2 {
            writeln!(used,"{}\t{}\t{}\t{}",genes[from],genes[to],ppr,orig+2).unwrap();
            t.predictors.push(from);
            t.edge_rows.push(edge_names.len());
            edge_names.push(format!("{}={}", genes[from], genes[to]));
        }
        targets.push(t);
    }
    println!(
        "[{}] GRN setup: kept_genes={} targets={} edges={}",
        el(t1),
        kept.len(),
        targets.len(),
        edge_names.len()
    );

    // W -> L = diag(rowSums W) - W（n x n；仅 receiver 行非空；非对称）
    let mut l_row_ptr = vec![0usize; n_cells + 1];
    let mut l_entries: Vec<(u32, f64)> = Vec::new();
    let mut l_diag = vec![0.0f64; n_cells];
    let mut l_col: Vec<u32> = Vec::new();
    let mut l_val: Vec<f64> = Vec::new();
    for (ri, &r) in receivers.iter().enumerate() {
        let (senders, w) = &neighbors[ri];
        let sw: f64 = w.iter().sum();
        l_diag[r] = sw
            - senders
                .iter()
                .zip(w)
                .filter(|(&s, _)| s as usize == r)
                .map(|(_, v)| *v)
                .sum::<f64>();
        l_entries.push((r as u32, sw));
        for (k, &s) in senders.iter().enumerate() {
            l_entries.push((s, -w[k]));
        }
        l_entries.sort_by(|a, b| a.0.cmp(&b.0));
        for &(c, v) in &l_entries {
            l_col.push(c);
            l_val.push(v);
        }
        l_row_ptr[r + 1] = l_col.len();
        l_entries.clear();
    }
    // 非 receiver 行：空行，边界继承上一行
    for i in 0..n_cells {
        if !is_receiver[i] {
            l_row_ptr[i + 1] = l_row_ptr[i];
        }
    }

    // 涉及基因（target 与 predictor）密化缓存
    let mut gene_cache: HashMap<usize, Vec<f64>> = HashMap::new();
    {
        let mut need: Vec<usize> = Vec::new();
        for t in &targets {
            need.push(t.to_gene);
            need.extend(t.predictors.iter().cloned());
        }
        need.sort();
        need.dedup();
        for g in need {
            gene_cache.insert(g, csr.dense_row(g));
        }
    }

    // ---- 两级分块预条件（--mg side>0）：规则网格切 side×side 块；粗空间=每块每预测子分片常数+α ----
    let mut mg_ctx: Option<(usize, Vec<Vec<u32>>)> = None;
    if mg > 0 {
        let mut xmi = f64::INFINITY;
        let mut xma = f64::NEG_INFINITY;
        let mut ymi = f64::INFINITY;
        let mut yma = f64::NEG_INFINITY;
        for i in 0..n_cells {
            xmi = xmi.min(xs[i]);
            xma = xma.max(xs[i]);
            ymi = ymi.min(ys[i]);
            yma = yma.max(ys[i]);
        }
        let gx = ((xma - xmi) / mg as f64).floor() as usize + 1;
        let gy = ((yma - ymi) / mg as f64).floor() as usize + 1;
        let mut members: Vec<Vec<u32>> = vec![Vec::new(); gx * gy];
        for i in 0..n_cells {
            let cx = ((xs[i] - xmi) / mg as f64).floor() as usize;
            let cy = ((ys[i] - ymi) / mg as f64).floor() as usize;
            members[cx * gy + cy].push(i as u32);
        }
        members.retain(|m| !m.is_empty());
        let nb = members.len();
        println!(
            "[{}] MG: side={} blocks {}x{} -> {} nonempty",
            el(t1),
            mg,
            gx,
            gy,
            nb
        );
        mg_ctx = Some((nb, members));
    }

    let t_grn = Instant::now();
    let n_edges = edge_names.len();
    struct TargetOut {
        edge_rows: Vec<usize>,
        alpha: f64,
        betas: Vec<Vec<f64>>, // 与 predictors 对齐，长度 n_rec
        solved: bool,
        ridge: f64,
        residual: f64,
    }
    let mv_total = std::sync::atomic::AtomicUsize::new(0);
    let fail_count = std::sync::atomic::AtomicUsize::new(0);
    let done_count = std::sync::atomic::AtomicUsize::new(0);
    let total_targets = targets.len();

    let outs: Vec<TargetOut> = targets
        .par_iter()
        .map(|t| {
            let tt = Instant::now();
            let p = t.predictors.len();
            let dim = 1 + p * n_cells;
            let xs: Vec<&Vec<f64>> = t
                .predictors
                .iter()
                .map(|g| gene_cache.get(g).unwrap())
                .collect();
            let yrow = gene_cache.get(&t.to_gene).unwrap();
            let mean: f64 = yrow.iter().sum::<f64>() / n_cells as f64;
            let yd: Vec<f64> = yrow.iter().map(|v| v - mean).collect();

            let mut b = vec![0.0f64; dim];
            b[0] = yd.iter().sum();
            for k in 0..p {
                let base = 1 + k * n_cells;
                for i in 0..n_cells {
                    b[base + i] = xs[k][i] * yd[i];
                }
            }
            let bnorm: f64 = b.iter().map(|v| v * v).sum::<f64>().sqrt();
            let mut x = vec![0.0f64; dim];
            let mut solved = false;
            let mut ridge_used = f64::NAN;
            let mut residual = f64::NAN;

            // 对角（Jacobi 与 ridge 阶梯共用）
            let mut diag = vec![0.0f64; dim];
            diag[0] = n_cells as f64;
            let mut dmax = diag[0];
            for k in 0..p {
                let base = 1 + k * n_cells;
                for i in 0..n_cells {
                    let d = xs[k][i] * xs[k][i] + lambda * l_diag[i];
                    diag[base + i] = d;
                    if d > dmax {
                        dmax = d;
                    }
                }
            }
            let ridge_values: Vec<f64> = vec![0.0, 1e-8, 1e-6, 1e-4, 1e-2]
                .iter()
                .map(|r| r * dmax)
                .collect();
            // M 有零行（非 receiver 细胞且 x_k[i]==0）时 R 的稀疏 LU 会失败并进入
            // ridge 阶梯；这里同构检测：存在 diag==0 即跳过无 ridge 尝试
            let zero_row = diag.iter().any(|d| *d == 0.0);
            let n_skip = if zero_row { 1 } else { 0 };
            let n_f = n_cells as f64;
            // 算子 M(rg)（scratch 与 ridge 均作参数 → 求解器/预条件子/粗装配共享只读捕获）
            let apply_m = |v: &[f64], out: &mut [f64], u: &mut [f64], rg: f64| {
                for e in u.iter_mut() {
                    *e = 0.0;
                }
                for k in 0..p {
                    let vk = &v[1 + k * n_cells..1 + (k + 1) * n_cells];
                    let xk = xs[k];
                    for i in 0..n_cells {
                        u[i] += xk[i] * vk[i];
                    }
                }
                out[0] = (n_f + rg) * v[0];
                for k in 0..p {
                    let vk = &v[1 + k * n_cells..1 + (k + 1) * n_cells];
                    let xk = xs[k];
                    let mut d = 0.0;
                    for i in 0..n_cells {
                        d += xk[i] * vk[i];
                    }
                    out[0] += d;
                }
                for k in 0..p {
                    let vk = &v[1 + k * n_cells..1 + (k + 1) * n_cells];
                    let xk = xs[k];
                    let base = 1 + k * n_cells;
                    for i in 0..n_cells {
                        let mut acc = 0.0;
                        for tt in l_row_ptr[i]..l_row_ptr[i + 1] {
                            acc += l_val[tt] * vk[l_col[tt] as usize];
                        }
                        out[base + i] = xk[i] * (u[i] + v[0]) + lambda * acc + rg * vk[i];
                    }
                }
            };
            // 粗算子 E = Zᵀ M(0) Z：每靶装配一次（预条件子不必复刻 ridge），所有 ridge 尝试复用
            let coarse: Option<(Vec<f64>, Vec<usize>, usize)> = mg_ctx.as_ref().and_then(|mgc| {
                let (nb, ref members) = *mgc;
                let cdim = 1 + p * nb;
                let mut e_mat = vec![0.0f64; cdim * cdim];
                let mut z = vec![0.0f64; dim];
                let mut mz = vec![0.0f64; dim];
                let mut ue = vec![0.0f64; n_cells];
                for j in 0..cdim {
                    for e in z.iter_mut() {
                        *e = 0.0;
                    }
                    if j == 0 {
                        z[0] = 1.0;
                    } else {
                        let kk = (j - 1) / nb;
                        let bb = (j - 1) % nb;
                        let base = 1 + kk * n_cells;
                        for &i in members[bb].iter() {
                            z[base + i as usize] = 1.0;
                        }
                    }
                    apply_m(&z, &mut mz, &mut ue, 0.0);
                    e_mat[j] = mz[0]; // 行 0（α）
                    for k in 0..p {
                        let base = 1 + k * n_cells;
                        for bb2 in 0..nb {
                            let mut s = 0.0;
                            for &i in members[bb2].iter() {
                                s += mz[base + i as usize];
                            }
                            e_mat[(1 + k * nb + bb2) * cdim + j] = s;
                        }
                    }
                }
                if mg_eps > 0.0 {
                    // 粗算子微小 ridge：抑制近零空间模态放大（fine 的 ridge 阶梯语义不变）
                    let md = e_mat
                        .iter()
                        .step_by(cdim + 1)
                        .fold(0.0f64, |m, v| m.max(v.abs()));
                    let er = mg_eps * md;
                    for i in 0..cdim {
                        e_mat[i * cdim + i] += er;
                    }
                }
                match lu_decompose(&mut e_mat, cdim) {
                    Some(perm) => Some((e_mat, perm, cdim)),
                    None => None,
                }
            });
            for (attempt, &ridge) in ridge_values[n_skip..].iter().enumerate() {
                ridge_used = ridge;
                let jac_inv: Vec<f64> = diag
                    .iter()
                    .map(|d| {
                        let dd = d + ridge;
                        1.0 / if dd < 1e-12 * dmax { 1e-12 * dmax } else { dd }
                    })
                    .collect();
                let mut mv_cnt_local = 0usize;
                {
                    let mut u = vec![0.0f64; n_cells];
                    let mut mv = |v: &[f64], out: &mut [f64]| apply_m(v, out, &mut u, ridge);
                    let ok = match (&coarse, mg_ctx.as_ref()) {
                        (Some((e_mat, perm, cdim)), Some(&(nb, ref members))) => {
                            let mut rc = vec![0.0f64; *cdim];
                            // 加法 Schwarz 预条件：out = Jacobi·r + prolong(E⁻¹ restrict(r))
                            // （不经过残差 → pc 内零 matvec，每次 GMRES 迭代只付 1 次 mv）
                            let mut pc = |r: &[f64], out: &mut [f64]| {
                                for i in 0..dim {
                                    out[i] = jac_inv[i] * r[i];
                                }
                                rc[0] = r[0];
                                for k in 0..p {
                                    let base = 1 + k * n_cells;
                                    for bb in 0..nb {
                                        let mut s = 0.0;
                                        for &i in members[bb].iter() {
                                            s += r[base + i as usize];
                                        }
                                        rc[1 + k * nb + bb] = s;
                                    }
                                }
                                lu_solve_inplace(e_mat, perm, &mut rc);
                                out[0] += rc[0];
                                for k in 0..p {
                                    let base = 1 + k * n_cells;
                                    for bb in 0..nb {
                                        let c = rc[1 + k * nb + bb];
                                        for &i in members[bb].iter() {
                                            out[base + i as usize] += c;
                                        }
                                    }
                                }
                            };
                            gmres(
                                &mut mv,
                                &mut pc,
                                &b,
                                &mut x,
                                bnorm,
                                gmres_restart,
                                3000,
                                gmres_tol,
                                &mut mv_cnt_local,
                            )
                        }
                        _ => {
                            let mut pc = |r: &[f64], out: &mut [f64]| {
                                for i in 0..dim {
                                    out[i] = jac_inv[i] * r[i];
                                }
                            };
                            gmres(
                                &mut mv,
                                &mut pc,
                                &b,
                                &mut x,
                                bnorm,
                                gmres_restart,
                                3000,
                                gmres_tol,
                                &mut mv_cnt_local,
                            )
                        }
                    };
                    mv_total.fetch_add(mv_cnt_local, std::sync::atomic::Ordering::Relaxed);
                    if ok {
                        // 真实残差复检
                        let mut av = vec![0.0f64; dim];
                        mv(&x, &mut av);
                        let rn: f64 = (0..dim)
                            .map(|i| {
                                let d = b[i] - av[i];
                                d * d
                            })
                            .sum::<f64>()
                            .sqrt();
                        residual = rn / bnorm.max(1.0);
                        if rn <= 1e-7 * bnorm.max(1.0) {
                            solved = true;
                            break;
                        }
                    }
                }
                if attempt < ridge_values.len() - 1 && !gmres_warm {
                    for e in x.iter_mut() {
                        *e = 0.0;
                    }
                }
            }
            if !solved {
                fail_count.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                for e in x.iter_mut() {
                    *e = f64::NAN;
                }
            }
            let mut out_t = TargetOut {
                edge_rows: t.edge_rows.clone(),
                alpha: x[0],
                betas: Vec::with_capacity(p),
                solved,
                ridge: ridge_used,
                residual,
            };
            for k in 0..p {
                let base = 1 + k * n_cells;
                out_t
                    .betas
                    .push(receivers.iter().map(|&r| x[base + r]).collect());
            }
            let d = done_count.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
            if d <= 3 || d % 10 == 0 || d == total_targets {
                println!(
                    "[{}] GRN progress {}/{} targets | last {:.1}s | mv={}",
                    el(t_grn),
                    d,
                    total_targets,
                    tt.elapsed().as_secs_f64(),
                    mv_total.load(std::sync::atomic::Ordering::Relaxed)
                );
            }
            out_t
        })
        .collect();

    let mut beta_mat = vec![0.0f64; n_edges * n_rec];
    for (ti, o) in outs.iter().enumerate() {
        for (k, &er) in o.edge_rows.iter().enumerate() {
            let row = er * n_rec;
            beta_mat[row..row + n_rec].copy_from_slice(&o.betas[k]);
        }
        let _ = ti;
    }
    let alpha_mat: Vec<f64> = {
        let mut m = vec![0.0f64; n_edges * n_rec];
        for o in &outs {
            for &er in &o.edge_rows {
                let row = er * n_rec;
                for j in 0..n_rec {
                    m[row + j] = o.alpha;
                }
            }
        }
        m
    };
    write_names(&format!("{}/grn_names_edge.txt", out), &edge_names);
    write_names(
        &format!("{}/grn_names_receiver.txt", out),
        &receivers
            .iter()
            .map(|&r| cells[r].clone())
            .collect::<Vec<_>>(),
    );
    write_f64(&format!("{}/grn_beta_values.f64", out), &beta_mat);
    write_f64(&format!("{}/grn_alpha_values.f64", out), &alpha_mat);
    let mut diagnostics =
        BufWriter::new(File::create(format!("{}/grn_diagnostics.tsv", out)).unwrap());
    writeln!(diagnostics, "target\tsolved\tridge\trelative_residual").unwrap();
    for (target, result) in targets.iter().zip(&outs) {
        writeln!(
            diagnostics,
            "{}\t{}\t{:.16e}\t{:.16e}",
            genes[target.to_gene], result.solved, result.ridge, result.residual
        )
        .unwrap();
    }
    println!(
        "[{}] GRN done: targets={} edges={} gmres_mv_total={} solve_failed={}",
        el(t_grn),
        targets.len(),
        n_edges,
        mv_total.load(std::sync::atomic::Ordering::Relaxed),
        fail_count.load(std::sync::atomic::Ordering::Relaxed)
    );
    println!("[{}] ALL DONE", el(t0));
}

// ---------------- 小工具 ----------------
fn csv_record(line: &str) -> Vec<String> {
    let mut fields=Vec::new();let mut value=String::new();let mut quoted=false;
    let mut chars=line.chars().peekable();
    while let Some(ch)=chars.next() {
        if ch=='"' {
            if quoted && chars.peek()==Some(&'"') {value.push('"');chars.next();}
            else {quoted=!quoted;}
        } else if ch==',' && !quoted {fields.push(value);value=String::new();}
        else {value.push(ch);}
    }
    assert!(!quoted,"Unclosed metadata CSV quote");fields.push(value);fields
}
fn read_lines(path: &str) -> Vec<String> {
    let f = BufReader::new(File::open(path).unwrap_or_else(|e| panic!("open {}: {}", path, e)));
    f.lines()
        .map(|l| l.unwrap())
        .filter(|l| !l.is_empty())
        .collect()
}

struct Tsv {
    rows: Vec<Vec<String>>,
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

fn read_tsv(path: &str) -> Tsv {
    let f = BufReader::new(File::open(path).unwrap_or_else(|e| panic!("open {}: {}", path, e)));
    let mut lines = f.lines();
    lines.next().unwrap().unwrap(); // header
    Tsv {
        rows: lines
            .map(|l| {
                l.unwrap()
                    .split('\t')
                    .map(|s| s.to_string())
                    .collect::<Vec<String>>()
            })
            .filter(|r| !r.is_empty() && r[0] != "")
            .collect(),
    }
}

fn write_names(path: &str, names: &[String]) {
    let mut f = BufWriter::new(File::create(path).unwrap());
    for n in names {
        writeln!(f, "{}", n).unwrap();
    }
}

fn write_f64(path: &str, v: &[f64]) {
    let mut f = BufWriter::new(File::create(path).unwrap());
    // 直接小端 f64 写出（R 端 readBin(endian="little")）
    let bytes: Vec<u8> = v.iter().flat_map(|x| x.to_le_bytes()).collect();
    f.write_all(&bytes).unwrap();
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn warm_start_uses_true_residual() {
        let mut mv = |x: &[f64], out: &mut [f64]| {
            out[0] = 2.0 * x[0];
            out[1] = 4.0 * x[1];
        };
        let mut pc = |r: &[f64], out: &mut [f64]| {
            out[0] = r[0] / 2.0;
            out[1] = r[1] / 4.0;
        };
        let mut x = vec![0.3, 0.8];
        let mut used = 0;
        assert!(gmres(
            &mut mv,
            &mut pc,
            &[2., 8.],
            &mut x,
            68.0f64.sqrt(),
            4,
            20,
            1e-12,
            &mut used
        ));
        assert!((x[0] - 1.0).abs() < 1e-12 && (x[1] - 2.0).abs() < 1e-12);
    }
}
