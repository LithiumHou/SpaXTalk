use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};

pub fn read_names(path: &str) -> Vec<String> {
    let f = File::open(path).unwrap_or_else(|e| panic!("open {}: {}", path, e));
    BufReader::new(f).lines().map(|l| l.unwrap()).collect()
}

/// 读行主序 LE f64（Rust core 的输出格式），reshape 成 nrow×ncol（行主序）。
pub fn read_f64(path: &str, nrow: usize, ncol: usize) -> Vec<f64> {
    let f = File::open(path).unwrap_or_else(|e| panic!("open {}: {}", path, e));
    let mut v: Vec<f64> = Vec::with_capacity(nrow * ncol);
    let mut buf = [0u8; 8];
    let mut r = BufReader::new(f);
    loop {
        match std::io::Read::read_exact(&mut r, &mut buf) {
            Ok(()) => v.push(f64::from_le_bytes(buf)),
            Err(_) => break,
        }
    }
    assert_eq!(
        v.len(),
        nrow * ncol,
        "{}: expect {} doubles, got {}",
        path,
        nrow * ncol,
        v.len()
    );
    v
}

pub struct Meta {
    pub cells: Vec<String>,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub ann: Vec<String>,
    pub ann_code: Vec<u32>,
    pub ann_levels: Vec<String>,
}

pub fn read_meta(path: &str) -> Meta {
    let csv = std::fs::read_to_string(path).unwrap();
    let rows = parse_csv(&csv);
    let (mut cells, mut x, mut y, mut ann) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for row in rows.iter().skip(1) {
        assert!(row.len() >= 4);
        let c = row[0].clone();
        let xx: f64 = row[1].parse().unwrap();
        let yy: f64 = row[2].parse().unwrap();
        let a = row[3].clone();
        cells.push(c);
        x.push(xx);
        y.push(yy);
        ann.push(a);
    }
    let mut levels: Vec<String> = ann.clone();
    levels.sort();
    levels.dedup();
    let idx: std::collections::HashMap<&str, u32> = levels
        .iter()
        .enumerate()
        .map(|(i, s)| (s.as_str(), i as u32))
        .collect();
    let ann_code = ann.iter().map(|a| idx[a.as_str()]).collect();
    Meta {
        cells,
        x,
        y,
        ann,
        ann_code,
        ann_levels: levels,
    }
}

pub struct Tsv {
    pub header: Vec<String>,
    pub rows: Vec<Vec<String>>,
}
pub fn read_tsv(path: &str) -> Tsv {
    let f = File::open(path).unwrap_or_else(|e| panic!("open {}: {}", path, e));
    let mut lines = BufReader::new(f).lines();
    let header = lines
        .next()
        .unwrap()
        .unwrap()
        .split('\t')
        .map(|s| s.to_string())
        .collect();
    let rows = lines
        .map(|l| l.unwrap().split('\t').map(|s| s.to_string()).collect())
        .collect();
    Tsv { header, rows }
}

pub fn write_names(path: &str, names: &[String]) {
    let f = File::create(path).unwrap();
    let mut w = BufWriter::new(f);
    for n in names {
        writeln!(w, "{}", n).unwrap();
    }
}

pub fn write_f64(path: &str, v: &[f64]) {
    let f = File::create(path).unwrap();
    let mut w = BufWriter::new(f);
    for &d in v {
        w.write_all(&d.to_le_bytes()).unwrap();
    }
}

pub struct CsvWriter {
    w: BufWriter<File>,
}
impl CsvWriter {
    pub fn new(path: &str) -> Self {
        CsvWriter {
            w: BufWriter::new(File::create(path).unwrap()),
        }
    }
    pub fn row<S: AsRef<str>>(&mut self, cols: &[S]) {
        let s: Vec<String> = cols
            .iter()
            .map(|c| {
                let s = c.as_ref();
                if s.contains([',', '"', '\n', '\r']) {
                    format!("\"{}\"", s.replace('"', "\"\""))
                } else {
                    s.to_string()
                }
            })
            .collect();
        writeln!(self.w, "{}", s.join(",")).unwrap();
    }
}

pub fn parse_csv(text: &str) -> Vec<Vec<String>> {
    let mut rows = Vec::new();
    let mut row = Vec::new();
    let mut field = String::new();
    let mut quoted = false;
    let mut chars = text.chars().peekable();
    while let Some(ch) = chars.next() {
        match ch {
            '"' if quoted && chars.peek() == Some(&'"') => {
                field.push('"');
                chars.next();
            }
            '"' => {
                quoted = !quoted;
            }
            ',' if !quoted => {
                row.push(std::mem::take(&mut field));
            }
            '\n' if !quoted => {
                row.push(std::mem::take(&mut field));
                rows.push(std::mem::take(&mut row));
            }
            '\r' if !quoted => {}
            _ => field.push(ch),
        }
    }
    assert!(!quoted, "unterminated CSV quotation");
    if !field.is_empty() || !row.is_empty() {
        row.push(field);
        rows.push(row);
    }
    rows
}
