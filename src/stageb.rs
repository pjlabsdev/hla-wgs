//! Stage B: every gene read against every candidate (Rust kernel), genotype = best allele pair
//! under a read mixture model with priors. Also candidate padding (shared flanks) and decoys.
use crate::align::{aligner, best_mlen, map, Preset};
use crate::db::{Allele, Db};
use crate::kern;
use crate::names::{diff_level, fields, is_null_like, num_key, two};
use crate::panel::Reads;
use crate::prior::{Priors, PRIOR_IMPUTED, PRIOR_NULL};
use crate::stagea::np_sum;
use ahash::AHashMap;
use rayon::prelude::*;
static TFIT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static NFIT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static TNM: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static NNM: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
use std::sync::Mutex;

pub const LAM: f64 = 3.0;
pub const BG_EDITS: f64 = 3.0;
pub const TIE: f64 = 0.05;
/// an allele at least this much shorter than a relative is padded with the relative's flanks
static PAD_MIN: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| std::env::var("HLA_PAD_MIN").ok().and_then(|v| v.parse().ok()).unwrap_or(8));
/// pad from the first-field group when the two-field group has no longer allele (HLA_PADF1=0: off)
static PAD_F1: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| std::env::var("HLA_PADF1").map_or(true, |v| v != "0"));
const NEAR: f64 = 60.0;
const ALT2: usize = 3;

fn first(name: &str) -> String {
    name.split(':').next().unwrap_or("").to_string()
}

/// longest sequence of each two-field group of a gene over the whole database (not imputed, not
/// extended), computed once per gene
fn group_max(g: &str, al: &[Allele]) -> AHashMap<String, usize> {
    static M: std::sync::LazyLock<Mutex<AHashMap<String, AHashMap<String, usize>>>> = std::sync::LazyLock::new(|| Mutex::new(AHashMap::new()));
    if let Some(v) = M.lock().unwrap().get(g) {
        return v.clone();
    }
    let mut m: AHashMap<String, usize> = AHashMap::new();
    for a in al.iter().filter(|a| !a.imputed && !a.extended) {
        let e = m.entry(two(&a.name)).or_insert(0);
        *e = (*e).max(a.genomic.len());
    }
    M.lock().unwrap().insert(g.to_string(), m.clone());
    m
}

pub fn decoys(g: &str) -> &'static [&'static str] {
    match g {
        "A" | "B" | "C" => &["Y", "H", "J", "K", "L", "G", "E", "F"],
        "E" => &["A", "B", "C", "F", "G", "H", "J", "K", "L", "Y"],
        "F" => &["A", "B", "C", "E", "G", "H", "J", "K", "L", "Y"],
        "G" => &["A", "B", "C", "E", "F", "H", "J", "K", "L", "Y"],
        "H" => &["A", "B", "C", "E", "F", "G", "J", "K", "L", "Y"],
        "K" => &["A", "B", "C", "E", "F", "G", "H", "J", "L", "Y"],
        "V" => &["A", "B", "C", "E", "F", "G", "H", "J", "K", "L", "Y"],
        "DQA1" => &["DQA2"],
        "DQB1" => &["DQB2"],
        "DPA1" => &["DPA2"],
        "DPB1" => &["DPB2"],
        _ => &[],
    }
}

/// FNV-1a: a hash that stays the same between program versions (key of the padding cache)
fn fnv(b: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for &c in b {
        h ^= c as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}

/// the padding cache belongs to one database file: its size and modification time
fn cache_stamp(db: &str) -> String {
    let m = std::fs::metadata(db).ok();
    let len = m.as_ref().map_or(0, |m| m.len());
    let t = m.and_then(|m| m.modified().ok()).and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok()).map_or(0, |d| d.as_secs());
    format!("#hla-wgs pad cache 1\t{len}\t{t}")
}

pub struct Ctx<'a> {
    pub db: &'a Db,
    pub reads: &'a Reads,
    pub pri: Priors<'a>,
    pad: Mutex<AHashMap<(String, usize, usize), Vec<u8>>>,
    donor: Mutex<AHashMap<(String, usize, Vec<usize>), usize>>,
    /// differences of allele i against a longer allele j (gene, i, j), aligned once per run
    /// (gene, i, j names); kept between runs in the reference folder (pad_cache.tsv.gz)
    pair_nm: Mutex<AHashMap<(String, String, String), Option<i64>>>,
    /// where allele i lies in a donor sequence (gene, i name, hash of the donor sequence), aligned
    /// once and kept between runs like pair_nm
    fit: Mutex<AHashMap<(String, String, u64), Option<(usize, usize)>>>,
    /// entries aligned in this run, not yet in the cache file
    fresh: std::sync::atomic::AtomicUsize,
    decoy: Mutex<AHashMap<String, AHashMap<usize, f64>>>,
}

pub struct StageB {
    pub pair: (usize, usize),
    pub ties: Vec<(usize, usize)>,
    pub near: Vec<(usize, usize)>,
    pub alts: Vec<String>,
    /// per slot: margins at fields 2/3/4 and the alternative names
    pub bmargin: [([f64; 3], [String; 3]); 2],
    /// log likelihood of every candidate pair, by candidate index (smaller first)
    pub scores: AHashMap<(usize, usize), f64>,
    /// per slot whose allele the exon refinement replaced: lead at field 4 and the next sibling
    pub sib: [Option<(f64, String)>; 2],
    /// per slot: lead over a sibling with the bases of a site handed out the other way round (refine::swaps)
    pub swap: [Option<(f64, String)>; 2],
    pub ll: f64,
    pub gap: f64,
    pub nreads: usize,
    pub cand: Vec<usize>,
}

/// partly described rivals further behind than this need no look, every threshold is below
const PART_MAX: f64 = 12.0;

/// A rival pair that differs in both alleles counts when it is within this lead of the call
/// (HLA_PAIRALT=0: never). The reads mostly say nothing between such pairs, so the lead is what the
/// allele frequencies say, and the call was right in all 38 pairs at 0.4 or more on 148 genomes of
/// which the truth has both alleles.
pub fn pairalt() -> f64 {
    std::env::var("HLA_PAIRALT").ok().and_then(|v| v.parse().ok()).unwrap_or(0.5)
}

/// Closer than that, the pair stays without rival when assembled haplotypes carry its alleles clearly
/// more often than those of the other pair (E*01:01:01:03/01:03:01:01 against 01:01:01:01/01:03:01:04).
const SEEN_ODDS: f64 = 1.0;

impl<'a> Ctx<'a> {
    pub fn new(db: &'a Db, reads: &'a Reads) -> Self {
        Ctx { db, reads, pri: Priors::new(db), pad: Mutex::new(AHashMap::new()), donor: Mutex::new(AHashMap::new()), pair_nm: Mutex::new(AHashMap::new()), fit: Mutex::new(AHashMap::new()), fresh: std::sync::atomic::AtomicUsize::new(0), decoy: Mutex::new(AHashMap::new()) }
    }

    /// the padding cache next to the database (HLA_PAD_CACHE=FILE elsewhere, =0 off). Its entries
    /// are alignments of database alleles against each other, so a run with the cache gives the same
    /// result as one without; it only saves the alignments the first run on this database made.
    fn cache_path(db: &str) -> Option<String> {
        match std::env::var("HLA_PAD_CACHE") {
            Ok(v) if v == "0" => None,
            Ok(v) => Some(v),
            Err(_) => Some(std::path::Path::new(db).with_file_name("pad_cache.tsv.gz").to_string_lossy().into_owned()),
        }
    }

    fn read_cache(path: &str, stamp: &str) -> (Vec<((String, String, String), Option<i64>)>, Vec<((String, String, u64), Option<(usize, usize)>)>) {
        let (mut nm, mut fit) = (vec![], vec![]);
        let Ok(f) = std::fs::File::open(path) else { return (nm, fit) };
        let mut t = String::new();
        if std::io::Read::read_to_string(&mut flate2::read::GzDecoder::new(f), &mut t).is_err() {
            return (nm, fit);
        }
        let mut lines = t.lines();
        if lines.next() != Some(stamp) {
            return (nm, fit);
        }
        for l in lines {
            let r: Vec<&str> = l.split('\t').collect();
            match (r.first().copied(), r.len()) {
                (Some("N"), 5) => nm.push(((r[1].into(), r[2].into(), r[3].into()), r[4].parse().ok())),
                (Some("F"), 6) => {
                    if let Ok(h) = r[3].parse() {
                        fit.push(((r[1].into(), r[2].into(), h), r[4].parse().ok().zip(r[5].parse().ok())));
                    }
                }
                _ => {}
            }
        }
        (nm, fit)
    }

    pub fn load_cache(&self, db: &str) {
        let Some(p) = Self::cache_path(db) else { return };
        let (nm, fit) = Self::read_cache(&p, &cache_stamp(db));
        self.pair_nm.lock().unwrap().extend(nm);
        self.fit.lock().unwrap().extend(fit);
    }

    /// add this run's alignments to the cache file; a file another run wrote meanwhile is merged,
    /// and a folder without write access is left alone
    pub fn save_cache(&self, db: &str) {
        if self.fresh.load(std::sync::atomic::Ordering::Relaxed) == 0 {
            return;
        }
        let Some(p) = Self::cache_path(db) else { return };
        let stamp = cache_stamp(db);
        let (nm0, fit0) = Self::read_cache(&p, &stamp);
        let mut nm = self.pair_nm.lock().unwrap().clone();
        let mut fit = self.fit.lock().unwrap().clone();
        nm.extend(nm0);
        fit.extend(fit0);
        let mut o = String::with_capacity(64 * (nm.len() + fit.len()));
        o.push_str(&stamp);
        o.push('\n');
        let mut nk: Vec<_> = nm.into_iter().collect();
        nk.sort();
        for ((g, a, b), v) in nk {
            o.push_str(&format!("N\t{g}\t{a}\t{b}\t{}\n", v.map_or("-".to_string(), |x| x.to_string())));
        }
        let mut fk: Vec<_> = fit.into_iter().collect();
        fk.sort();
        for ((g, a, h), v) in fk {
            let (x, y) = v.map_or(("-".to_string(), "-".to_string()), |(x, y)| (x.to_string(), y.to_string()));
            o.push_str(&format!("F\t{g}\t{a}\t{h}\t{x}\t{y}\n"));
        }
        let tmp = format!("{p}.{}.tmp", std::process::id());
        let ok = std::fs::File::create(&tmp).ok().and_then(|f| {
            let mut z = flate2::write::GzEncoder::new(f, flate2::Compression::fast());
            std::io::Write::write_all(&mut z, o.as_bytes()).ok()?;
            z.finish().ok()
        });
        if ok.is_some() {
            let _ = std::fs::rename(&tmp, &p);
        } else {
            let _ = std::fs::remove_file(&tmp);
        }
    }

    pub fn al(&self, g: &str) -> &'a [Allele] {
        &self.db.ref_[g]
    }

    fn orig_seq(&self, g: &str, i: usize) -> &'a [u8] {
        let a = &self.al(g)[i];
        if a.extended {
            if let Some(o) = &a.orig {
                return o;
            }
        }
        &a.genomic
    }

    /// candidate sequence with the flanks of its nearest longer allele; the donor is padded the same
    /// way first, so every member of a group ends up spanning the longest member's extent. Without
    /// that, a slightly shorter allele loses every read pair with one mate beyond its last base.
    fn padded(&self, g: &str, i: usize, pool: &[usize], depth: usize) -> Vec<u8> {
        use std::hash::{Hash, Hasher};
        let mut h = std::collections::hash_map::DefaultHasher::new();
        pool.hash(&mut h);
        let key = (g.to_string(), i, h.finish() as usize);
        if let Some(v) = self.pad.lock().unwrap().get(&key) {
            return v.clone();
        }
        let al = self.al(g);
        let donor = self.best_donor(g, i, pool);
        let s_ = self.orig_seq(g, i);
        let mut out = al[i].genomic.clone();
        if donor != i {
            let d: Vec<u8> = if depth < 6 && std::env::var("HLA_PAD1").is_err() { self.padded(g, donor, pool, depth + 1) } else { al[donor].genomic.clone() };
            if d.len() > s_.len() + *PAD_MIN {
                let fk = (g.to_string(), al[i].name.clone(), fnv(&d));
                let cached = self.fit.lock().unwrap().get(&fk).copied();
                let fit = cached.unwrap_or_else(|| {
                    let tt = std::time::Instant::now();
                    let a = aligner(&d, Preset::Asm10);
                    let hs = map(&a, s_);
                    TFIT.fetch_add(tt.elapsed().as_micros() as u64, std::sync::atomic::Ordering::Relaxed);
                    NFIT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let f = best_mlen(&hs).and_then(|h| {
                        let ls = s_.len() as i64;
                        (h.fwd && h.q_st < 30 && ls - h.q_en < 30).then(|| ((h.r_st - h.q_st).max(0) as usize, ((d.len() as i64).min(h.r_en + (ls - h.q_en))) as usize))
                    });
                    self.fit.lock().unwrap().insert(fk, f);
                    self.fresh.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    f
                });
                if let Some((a0, b0)) = fit {
                    let mut o = d[..a0].to_vec();
                    o.extend_from_slice(s_);
                    o.extend_from_slice(&d[b0.min(d.len())..]);
                    out = o;
                }
            }
        }
        self.pad.lock().unwrap().insert(key, out.clone());
        out
    }

    fn best_donor(&self, g: &str, i: usize, pool: &[usize]) -> usize {
        let key = (g.to_string(), i, pool.to_vec());
        if let Some(&v) = self.donor.lock().unwrap().get(&key) {
            return v;
        }
        let al = self.al(g);
        let s_ = self.orig_seq(g, i);
        let mut best = (i64::MAX, i);
        let longer: Vec<usize> = pool.iter().copied().filter(|&j| !al[j].extended && al[j].genomic.len() > s_.len() + *PAD_MIN).collect();
        let mut a = None;
        for j in longer {
            let ck = (g.to_string(), al[i].name.clone(), al[j].name.clone());
            let nm = match self.db.donor_nm.get(&ck) {
                Some(v) => *v,
                None => {
                    let pk = ck.clone();
                    let cached = self.pair_nm.lock().unwrap().get(&pk).copied();
                    match cached {
                        Some(v) => v,
                        None => {
                            let tt = std::time::Instant::now();
                            let a = a.get_or_insert_with(|| aligner(s_, Preset::Asm10));
                            let hs = map(a, &al[j].genomic);
                            TNM.fetch_add(tt.elapsed().as_micros() as u64, std::sync::atomic::Ordering::Relaxed);
                            NNM.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            let v = best_mlen(&hs).map(|h| h.nm + (s_.len() as i64 - (h.r_en - h.r_st)));
                            self.pair_nm.lock().unwrap().insert(pk, v);
                            self.fresh.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            v
                        }
                    }
                }
            };
            if let Some(nm) = nm {
                if nm < best.0 {
                    best = (nm, j);
                }
            }
        }
        self.donor.lock().unwrap().insert(key, best.1);
        best.1
    }

    pub fn pad_stat() -> String {
        let l = |x: &std::sync::atomic::AtomicU64| x.load(std::sync::atomic::Ordering::Relaxed);
        format!("fit {} {:.2}s nm {} {:.2}s", l(&NFIT), l(&TFIT) as f64 / 1e6, l(&NNM), l(&TNM) as f64 / 1e6)
    }
    pub fn cand_seqs(&self, g: &str, cand: &[usize]) -> Vec<Vec<u8>> {
        let al = self.al(g);
        let mut grp: AHashMap<String, Vec<usize>> = AHashMap::new();
        for &i in cand {
            if !al[i].imputed {
                grp.entry(two(&al[i].name)).or_default().push(i);
            }
        }
        // each candidate's padding aligns it against longer alleles of its group: in parallel, as
        // the results are cached and do not depend on the order
        // an allele whose two-field group has no longer member in the whole database (A*30:207
        // starts at exon 1 and is its group's only allele) borrows the flanks of the longer alleles
        // of its first field; unpadded, reads of a paralog that run past its start fit it at no
        // cost (HG01891, HLA-Y reads). Only genes with paralogs among the decoys: elsewhere
        // (TAP1, TAP2) the borrowed flanks made the fourth field worse
        let mut grp1: AHashMap<String, Vec<usize>> = AHashMap::new();
        let gmax = if *PAD_F1 { group_max(g, al) } else { AHashMap::new() };
        if *PAD_F1 {
            for &i in cand {
                if !al[i].imputed && !al[i].extended {
                    grp1.entry(first(&al[i].name)).or_default().push(i);
                }
            }
            for v in grp1.values_mut() {
                v.sort_by_key(|&j| std::cmp::Reverse(al[j].genomic.len()));
            }
        }
        cand.par_iter()
            .map(|&i| {
                let mut pool = grp.get(&two(&al[i].name)).map(|v| &v[..v.len().min(60)]).unwrap_or(&[]);
                if *PAD_F1 && al[i].extended && !decoys(g).is_empty() && gmax.get(&two(&al[i].name)).copied().unwrap_or(0) <= self.orig_seq(g, i).len() + *PAD_MIN {
                    if let Some(v) = grp1.get(&first(&al[i].name)) {
                        pool = &v[..v.len().min(60)];
                    }
                }
                self.padded(g, i, pool, 0)
            })
            .collect()
    }

    /// Allele `k` is described only in part, and that part stands base for base in allele `x`: DQA1*03:100N
    /// (2,371 bases) in DQA1*03:01:01:01. Reads can never speak for `k` against `x`, and an assembly gets
    /// the name of `x` too, so `k` is no rival of `x`. HLA_PARTRIVAL=1: it is one (old behaviour)
    pub fn part_of(&self, g: &str, k: usize, x: usize) -> bool {
        let al = self.al(g);
        if al[k].imputed || al[x].imputed || std::env::var("HLA_PARTRIVAL").map_or(false, |v| v != "0") {
            return false;
        }
        let (a, b) = (self.orig_seq(g, k), self.orig_seq(g, x));
        a.len() + *PAD_MIN < b.len() && a.len() >= 21 && b.windows(a.len()).any(|w| w[..21] == a[..21] && w == a)
    }

    /// per read: best pair edit distance to any decoy allele (computed once per gene)
    pub fn decoy_min(&self, g: &str, qnames: &[usize]) -> AHashMap<usize, f64> {
        if let Some(v) = self.decoy.lock().unwrap().get(g) {
            return v.clone();
        }
        let mut seqs: Vec<&[u8]> = vec![];
        for dg in decoys(g) {
            if let Some(al) = self.db.ref_.get(*dg) {
                let al: Vec<&Allele> = al.iter().filter(|a| !a.imputed).collect();
                let step = (al.len() / 25).max(1);
                seqs.extend(al.iter().step_by(step).map(|a| a.genomic.as_slice()));
            }
        }
        if let Some(gd) = self.db.genome_decoy.get(g) {
            seqs.extend(gd.iter().map(|x| x.as_slice()));
        }
        let mut d = AHashMap::new();
        if !seqs.is_empty() {
            if let Some((e, used)) = kern::edit_matrix(self.reads, qnames, &seqs) {
                for (row, q) in e.iter().zip(used) {
                    d.insert(q, row.iter().cloned().fold(f64::INFINITY, f64::min));
                }
            }
        }
        self.decoy.lock().unwrap().insert(g.to_string(), d.clone());
        d
    }

    pub fn allele_prior(&self, g: &str, a: &Allele) -> f64 {
        (if is_null_like(&a.name) { -PRIOR_NULL } else { 0.0 })
            + (if a.imputed { -PRIOR_IMPUTED } else { 0.0 })
            + (if a.extended { -0.3 } else { 0.0 })
            + self.pri.freq_prior(g, &a.name)
            + self.pri.sub_prior(g, &a.name)
            + self.pri.f4_prior(&a.name)
            + crate::prior::pseudo_prior(&a.name)
    }

    /// does the pair (k, l), d behind the pair (x, y), both alleles different, count as a rival?
    pub fn pair_rival(&self, g: &str, d: f64, call: (usize, usize), other: (usize, usize)) -> bool {
        if d >= pairalt() {
            return false;
        }
        let al = self.al(g);
        let nm = |i: usize| al[i].name.as_str();
        let f4 = |p: (usize, usize)| self.pri.f4_prior(nm(p.0)) + self.pri.f4_prior(nm(p.1));
        match Priors::seen_odds([nm(call.0), nm(call.1)], [nm(other.0), nm(other.1)]) {
            // the counts replace the weak prior that only knows the number in the fourth field
            Some(o) => d - (f4(call) - f4(other)) + o < SEEN_ODDS,
            None => true,
        }
    }

    /// reads kept for scoring: best cell <= 10 edits and not explained better by a decoy
    pub fn keep_rows(&self, g: &str, qnames: &[usize], e: &[Vec<f64>], used: &[usize]) -> Vec<bool> {
        let mut keep: Vec<bool> = e.iter().map(|r| r.iter().cloned().fold(f64::INFINITY, f64::min) <= 10.0).collect();
        if !decoys(g).is_empty() || self.db.genome_decoy.contains_key(g) {
            let dm = self.decoy_min(g, qnames);
            for (k, (r, q)) in e.iter().zip(used).enumerate() {
                let m = r.iter().cloned().fold(f64::INFINITY, f64::min);
                if dm.get(q).copied().unwrap_or(999.0) < m {
                    keep[k] = false;
                }
            }
        }
        keep
    }

    pub fn stage_b(&self, g: &str, qnames: &[usize], cand: &[usize]) -> Option<StageB> {
        let al = self.al(g);
        let seqs = self.cand_seqs(g, cand);
        let sr: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let t0 = std::time::Instant::now();
        let (e, used) = kern::edit_matrix(self.reads, qnames, &sr)?;
        let t1 = t0.elapsed().as_secs_f64();
        let keep = self.keep_rows(g, qnames, &e, &used);
        if std::env::var("HLA_TDBG").is_ok() { eprintln!("TDBG {g} cand {} edit {:.2}s keep {:.2}s lens {}", cand.len(), t1, t0.elapsed().as_secs_f64() - t1, sr.iter().map(|x| x.len()).max().unwrap_or(0)); }
        // debugging aid: HLA_CMP="GENE|alleleA|alleleB" lists the reads that tell two candidates apart
        if let Ok(v) = std::env::var("HLA_CMP") {
            let f: Vec<&str> = v.split('|').collect();
            if f.len() == 3 && f[0] == g {
                let pos = |n: &str| cand.iter().position(|&i| al[i].name == n);
                if let (Some(x), Some(y)) = (pos(f[1]), pos(f[2])) {
                    eprintln!("HLACMPLEN\t{}\t{}\t{}\t{}", seqs[x].len(), seqs[y].len(), al[cand[x]].genomic.len(), al[cand[y]].genomic.len());
                    let n = seqs[x].len().min(seqs[y].len());
                    eprintln!("HLACMPEND\t{}\t{}", String::from_utf8_lossy(&seqs[x][seqs[x].len() - 80..]), String::from_utf8_lossy(&seqs[y][seqs[y].len() - 80..]));
                    eprintln!("HLACMPSTART\t{}\t{}\t{}", String::from_utf8_lossy(&seqs[x][..60]), String::from_utf8_lossy(&seqs[y][..60]), n);
                    let z = std::env::var("HLA_CMPZ").ok().and_then(|n| pos(&n));
                    eprintln!("HLACMPPRI\t{}\t{}", self.allele_prior(g, &al[cand[x]]), self.allele_prior(g, &al[cand[y]]));
                    for ((row, q), k) in e.iter().zip(used.iter()).zip(keep.iter()) {
                        if row[x] != row[y] {
                            eprintln!("HLACMP\t{}\t{}\t{}\t{}\t{}\t{}\t{}", g, self.reads.names[*q], row[x], row[y], k, cand.len(), z.map_or(-1.0, |z| row[z]));
                        }
                    }
                } else {
                    eprintln!("HLACMP\t{}\tnot both candidates ({} cands)", g, cand.len());
                }
            }
        }
        let e: Vec<&Vec<f64>> = e.iter().zip(keep.iter()).filter(|x| *x.1).map(|x| x.0).collect();
        let nc = cand.len();
        let nr = e.len();
        // P column-major for the pair loop
        let mut p = vec![0.0f64; nc * nr];
        for (r, row) in e.iter().enumerate() {
            for c in 0..nc {
                p[c * nr + r] = (-LAM * row[c].min(12.0)).exp();
            }
        }
        let t2 = std::time::Instant::now();
        let bg = (-LAM * BG_EDITS).exp();
        let prior: Vec<f64> = cand.iter().map(|&i| self.allele_prior(g, &al[i])).collect();
        let pairs: Vec<(usize, usize)> = (0..nc).flat_map(|i| (i..nc).map(move |j| (i, j))).collect();
        let lls: Vec<f64> = pairs
            .par_iter()
            .map_init(
                || vec![0.0f64; nr],
                |buf, &(i, j)| {
                    let (pi, pj) = (&p[i * nr..(i + 1) * nr], &p[j * nr..(j + 1) * nr]);
                    for r in 0..nr {
                        buf[r] = (0.5 * pi[r] + 0.5 * pj[r] + bg).ln();
                    }
                    np_sum(buf.iter().copied()) + prior[i] + prior[j]
                },
            )
            .collect();
        if std::env::var("HLA_TDBG").is_ok() { eprintln!("TDBG {g} pairs {} nr {} {:.2}s", pairs.len(), nr, t2.elapsed().as_secs_f64()); }
        let mut scores: AHashMap<(usize, usize), f64> = AHashMap::with_capacity(pairs.len());
        for (k, &pr) in pairs.iter().enumerate() {
            scores.insert(pr, lls[k]);
        }
        let mut ranked: Vec<usize> = (0..pairs.len()).collect();
        ranked.sort_by(|&a, &b| lls[b].partial_cmp(&lls[a]).unwrap());
        let ll0 = lls[ranked[0]];
        let mut ties: Vec<(usize, usize)> = ranked.iter().filter(|&&k| lls[k] >= ll0 - TIE).map(|&k| pairs[k]).collect();
        let simple = |i: usize| {
            let a = &al[cand[i]];
            let f = fields(&a.name);
            (a.imputed, f.len() < 4, num_key(&a.name))
        };
        ties.sort_by(|x, y| (simple(x.0), simple(x.1)).cmp(&(simple(y.0), simple(y.1))));
        let best = ties[0];
        let second = ranked.iter().map(|&k| lls[k]).find(|&v| v < ll0 - TIE).unwrap_or(ll0 - 99.0);
        let near: Vec<(usize, usize)> = ranked.iter().take(200).filter(|&&k| lls[k] >= ll0 - NEAR).map(|&k| pairs[k]).collect();
        let sc = |a: usize, b: usize| scores[&(a.min(b), a.max(b))];
        let mut bmargin: [([f64; 3], [String; 3]); 2] = Default::default();
        for sl in 0..2 {
            let (x, y) = if sl == 0 { (best.0, best.1) } else { (best.1, best.0) };
            let mut m = [999.0f64; 3];
            let mut alt: [String; 3] = Default::default();
            for k in 0..nc {
                if k == x {
                    continue;
                }
                let lv = diff_level(&al[cand[k]].name, &al[cand[x]].name);
                if lv == 9 {
                    continue;
                }
                let d = ll0 - sc(k, y);
                if d < PART_MAX && self.part_of(g, cand[k], cand[x]) {
                    continue;
                }
                for (ni, n) in [2u32, 3, 4].iter().enumerate() {
                    if lv <= *n && d < m[ni] {
                        m[ni] = d;
                        alt[ni] = al[cand[k]].name.clone();
                    }
                }
            }
            bmargin[sl] = (m, alt);
        }
        // rivals that differ in both alleles: two sites further apart than a read pair, and the same bases
        // handed out the other way round (HG00731 DQA1*05:05:01:01/05:05:01:15 against :09/:06). Up to
        // 1.4 only one allele at a time was exchanged, so such a pair had a high lead and could be wrong
        // in both. HLA_PAIRALT=0: off
        if pairalt() > 0.0 {
            let (x, y) = best;
            let nm = |k: usize| &al[cand[k]].name;
            for (q, &(k, l)) in pairs.iter().enumerate() {
                let d = ll0 - lls[q];
                if k == x || k == y || l == x || l == y || !self.pair_rival(g, d, (cand[x], cand[y]), (cand[k], cand[l])) {
                    continue;
                }
                let lv = |a: usize, b: usize| diff_level(nm(a), nm(b));
                let (o1, o2) = ((lv(k, x), lv(l, y)), (lv(l, x), lv(k, y)));
                let (a, b, l1, l2) = if o1.0 + o1.1 >= o2.0 + o2.1 { (k, l, o1.0, o1.1) } else { (l, k, o2.0, o2.1) };
                let part = |k: usize, x: usize| k == x || self.part_of(g, cand[k], cand[x]);
                if part(a, x) && part(b, y) {
                    continue;
                }
                for (sl, w, lv) in [(0, a, l1), (1, b, l2)] {
                    for (ni, n) in [2u32, 3, 4].iter().enumerate() {
                        if lv <= *n && d < bmargin[sl].0[ni] {
                            bmargin[sl].0[ni] = d;
                            bmargin[sl].1[ni] = nm(w).clone();
                        }
                    }
                }
            }
        }
        let mut alts = vec![];
        for sl in 0..2 {
            let y = if sl == 0 { best.1 } else { best.0 };
            let mut order: Vec<usize> = (0..nc).collect();
            order.sort_by(|&a, &b| sc(b, y).partial_cmp(&sc(a, y)).unwrap());
            let mut seen: Vec<String> = vec![];
            for k in order {
                let f2 = two(&al[cand[k]].name);
                if !seen.contains(&f2) {
                    seen.push(f2);
                }
                if seen.len() >= ALT2 {
                    break;
                }
            }
            alts.extend(seen);
        }
        if std::env::var("HLA_TDBG").is_ok() { eprintln!("TDBG {g} rest {:.2}s", t2.elapsed().as_secs_f64()); }
        Some(StageB { pair: best, ties, near, alts, bmargin, ll: ll0, gap: ll0 - second, nreads: nr, cand: cand.to_vec(), scores, sib: [None, None], swap: [None, None] })
    }
}
