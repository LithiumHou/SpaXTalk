use std::fs::File;
use std::io::{BufRead, BufReader};

pub struct Csr {
    pub nrows: usize,
    pub ncols: usize,
    pub row_ptr: Vec<usize>,
    pub col: Vec<u32>,
    pub val: Vec<f64>,
}

/// MatrixMarket 三元组（列主序）→ 行主序 CSR（行内列升序）
pub fn read_mm(path: &str) -> Csr {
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
    Csr { nrows, ncols, row_ptr, col, val }
}

impl Csr {
    pub fn dense_row(&self, r: usize) -> Vec<f64> {
        let mut out = vec![0.0; self.ncols];
        for t in self.row_ptr[r]..self.row_ptr[r + 1] {
            out[self.col[t] as usize] = self.val[t];
        }
        out
    }
    /// 稀疏行取值
    pub fn get(&self, r: usize, c: usize) -> f64 {
        for t in self.row_ptr[r]..self.row_ptr[r + 1] {
            let cc = self.col[t] as usize;
            if cc == c {
                return self.val[t];
            }
            if cc > c {
                break;
            }
        }
        0.0
    }
}
