// spax-spatial: path summaries (spax-paths) and cell-type-stratified interaction tests
// (spax-interaction). Each executable lives in src/bin/ and depends on this library.
pub mod corpus;
pub mod csr;
pub mod dist;
pub mod interaction;
pub mod io;
pub mod linalg;

pub use std::time::Instant;

pub fn el(t: Instant) -> String {
    format!("{:.2}s", t.elapsed().as_secs_f64())
}

/// 极简 CLI：--key value 形式
pub struct Args {
    m: std::collections::HashMap<String, String>,
}
impl Args {
    pub fn parse() -> Self {
        let a: Vec<String> = std::env::args().collect();
        let mut m = std::collections::HashMap::new();
        let mut i = 1;
        while i < a.len() {
            if a[i].starts_with("--") {
                if i + 1 < a.len() && !a[i + 1].starts_with("--") {
                    m.insert(a[i][2..].to_string(), a[i + 1].clone());
                    i += 2;
                } else {
                    m.insert(a[i][2..].to_string(), "1".to_string());
                    i += 1;
                }
            } else {
                i += 1;
            }
        }
        Args { m }
    }
    pub fn get(&self, k: &str, def: &str) -> String {
        self.m.get(k).cloned().unwrap_or(def.to_string())
    }
    pub fn f64(&self, k: &str, def: f64) -> f64 {
        self.m.get(k).map(|v| v.parse().unwrap()).unwrap_or(def)
    }
    pub fn usize(&self, k: &str, def: usize) -> usize {
        self.m.get(k).map(|v| v.parse().unwrap()).unwrap_or(def)
    }
    pub fn has(&self, k: &str) -> bool {
        self.m.contains_key(k)
    }
}

// ---------------- 可复现随机数（splitmix64） ----------------
pub struct Rng(pub u64);
impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(seed.wrapping_add(0x9E37_79B9_7F4A_7C15))
    }
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    pub fn f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
    pub fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % n as u64) as usize
    }
    pub fn shuffle<T>(&mut self, a: &mut [T]) {
        for i in (1..a.len()).rev() {
            let j = self.below(i + 1);
            a.swap(i, j);
        }
    }
}

/// Stable across processes, unlike string pointer addresses / randomized hashers.
pub fn stable_seed(s: &str) -> u64 {
    s.bytes().fold(0xcbf29ce484222325u64, |h, b| {
        (h ^ b as u64).wrapping_mul(0x100000001b3)
    })
}
