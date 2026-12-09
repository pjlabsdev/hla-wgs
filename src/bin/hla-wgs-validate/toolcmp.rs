//! `toolcmp`: the comparison with four other HLA typers (validation/results/tool_comparison_2026_12).
//! Reads the raw output of every program per sample (`out/SAMPLE/TOOL/`), turns it into two allele
//! calls per gene by the rules fixed before scoring (PROTOKOLL, 2 December 2026, 07:44), scores them
//! against the assembly truth and writes `score_final_20.tsv` and, with `--exact4`,
//! `score_final_20_exact4.tsv`. It replaces `conv.py`, `score.py` and `final20.py` and gives the same
//! tables byte for byte (tested on the committed result folder).
//!
//! Rules, as in the scripts:
//! - hla-wgs best candidate: `allele1`/`allele2` of `SAMPLE.tsv`; released calls: `safe_call` of
//!   `SAMPLE.conf.tsv` (as many fields as hla-wgs releases, fewer count as "not released").
//! - T1K: first listed allele of each copy; OptiType: its two alleles of A, B, C; HISAT-genotype:
//!   first two alleles of its EM ranking ("ranked" lines of the report); Kourami: its first two
//!   G groups of a gene (a gene with one group is not reported), not scored at four fields.
//! - A call is right at k fields if it agrees in the first k fields with one of the truth names that
//!   have at least k fields; with no such name the haplotype is not judged at k. With `--exact4` a
//!   four-field name is right only if the haplotype is identical to that database allele (distance 0).
//!   The two calls of a gene are paired with the two haplotypes so that most calls agree by name.
//! - G level: names mapped with `hla_nom_g.txt` of IPD-IMGT/HLA 3.66.
use std::collections::{BTreeMap, HashMap, HashSet};

const GENES: [&str; 8] = ["A", "B", "C", "DRB1", "DQA1", "DQB1", "DPA1", "DPB1"];
const LEVELS: [&str; 5] = ["1", "2", "3", "4", "G"];

fn read(p: &str) -> String {
    std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{p}: {e}"))
}

/// number of fields of an allele name (suffix letters G, N, L, S, Q ignored)
fn nf(a: &str) -> usize {
    match a.split_once('*') {
        Some((_, r)) => r.trim_end_matches(['G', 'N', 'L', 'S', 'Q']).split(':').count(),
        None => 0,
    }
}

/// the name cut to k fields (suffix letters kept, as the scripts did)
fn cut(a: &str, k: usize) -> String {
    let (g, r) = a.split_once('*').unwrap();
    format!("{g}*{}", r.split(':').take(k).collect::<Vec<_>>().join(":"))
}

struct GGroups {
    map: HashMap<String, String>,
    names: HashSet<String>,
}

impl GGroups {
    fn load(p: &str) -> Self {
        let (mut map, mut names) = (HashMap::new(), HashSet::new());
        for l in read(p).lines() {
            if l.starts_with('#') {
                continue;
            }
            let f: Vec<&str> = l.trim().split(';').collect();
            if f.len() < 3 || f[2].is_empty() {
                continue;
            }
            let g = format!("{}{}", f[0], f[2]);
            names.insert(g.clone());
            for a in f[1].split('/') {
                map.insert(format!("{}{a}", f[0]), g.clone());
            }
        }
        GGroups { map, names }
    }

    /// G group of a name; "?NAME" for a G name not in 3.66; None if not decidable
    fn of(&self, a: &str) -> Option<String> {
        if a.ends_with('G') {
            return Some(if self.names.contains(a) { a.to_string() } else { format!("?{a}") });
        }
        let a = a.trim_end_matches(['N', 'L', 'S', 'Q']);
        if let Some(g) = self.map.get(a) {
            return Some(g.clone());
        }
        let p = format!("{a}:");
        let c: HashSet<&String> = self.map.iter().filter(|(x, _)| x.starts_with(&p)).map(|(_, g)| g).collect();
        match c.len() {
            1 => c.into_iter().next().cloned(),
            0 => (nf(a) >= 3).then(|| cut(a, 3)),
            _ => None,
        }
    }
}

/// truth: (sample, gene) -> haplotype -> (names, distance to the nearest database allele)
type Truth = HashMap<(String, String), BTreeMap<String, (Vec<String>, i64)>>;

fn load_truth(p: &str) -> Truth {
    let mut t: Truth = HashMap::new();
    for l in read(p).lines() {
        let r: Vec<&str> = l.split('\t').collect();
        if r.len() < 5 || r[2] == "_done" || r[3] == "-" {
            continue;
        }
        let names = r[4].split(',').filter(|x| !x.is_empty()).map(String::from).collect();
        t.entry((r[0].into(), r[2].into())).or_default().insert(r[1].into(), (names, r[3].parse().unwrap()));
    }
    t
}

type Calls = HashMap<String, Vec<String>>;

fn tsv_rows(p: &str) -> Vec<HashMap<String, String>> {
    let t = read(p);
    let mut ls = t.lines();
    let h: Vec<&str> = ls.next().unwrap_or("").split('\t').collect();
    ls.map(|l| h.iter().zip(l.split('\t')).map(|(k, v)| (k.to_string(), v.to_string())).collect()).collect()
}

fn hlawgs_best(dir: &str, s: &str) -> Calls {
    let mut c = Calls::new();
    for r in tsv_rows(&format!("{dir}/{s}/hla-wgs/{s}.tsv")) {
        if GENES.contains(&r["gene"].as_str()) {
            c.insert(r["gene"].clone(), vec![r["allele1"].clone(), r["allele2"].clone()]);
        }
    }
    c
}

fn hlawgs_released(dir: &str, s: &str) -> Calls {
    let mut c = Calls::new();
    for l in read(&format!("{dir}/{s}/hla-wgs/{s}.conf.tsv")).lines().skip(1) {
        let r: Vec<&str> = l.split('\t').collect();
        c.entry(r[0].into()).or_default().push(r[3].into());
    }
    c
}

fn t1k(dir: &str, s: &str) -> Calls {
    let strip = |a: &str| a.replace("HLA-", "").trim().to_string();
    let mut c = Calls::new();
    for l in read(&format!("{dir}/{s}/t1k/{s}_genotype.tsv")).lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let g = strip(f[0]);
        if !GENES.contains(&g.as_str()) {
            continue;
        }
        let a1 = strip(f[2]);
        let a2 = if f.len() > 5 && f[5] != "." { strip(f[5]) } else { a1.clone() };
        if a1 == "." || a1.is_empty() {
            continue;
        }
        let first = |x: &str| x.split(',').next().unwrap().to_string();
        c.insert(g, vec![first(&a1), first(&a2)]);
    }
    c
}

fn optitype(dir: &str, s: &str) -> Calls {
    let r = &tsv_rows(&format!("{dir}/{s}/optitype/{s}_result.tsv"))[0];
    let mut c = Calls::new();
    for g in ["A", "B", "C"] {
        if r.get(&format!("{g}1")).is_some_and(|x| !x.is_empty()) {
            c.insert(g.into(), vec![r[&format!("{g}1")].clone(), r[&format!("{g}2")].clone()]);
        }
    }
    c
}

/// HISAT-genotype: the EM ranking of each gene ("N ranked NAME (abundance: X%)"), first two names
fn hisat(dir: &str, s: &str) -> Calls {
    let d = format!("{dir}/{s}/hisatgenotype");
    let rep = std::fs::read_dir(&d).unwrap().filter_map(|e| e.ok()).map(|e| e.path()).find(|p| p.extension().is_some_and(|x| x == "report")).unwrap_or_else(|| panic!("{d}: no report"));
    let mut ranked: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for l in read(rep.to_str().unwrap()).lines() {
        let w: Vec<&str> = l.split_whitespace().collect();
        if w.len() >= 3 && w[1] == "ranked" {
            let g = w[2].split('*').next().unwrap();
            ranked.entry(g.into()).or_default().push(w[2].into());
        }
    }
    let mut c = Calls::new();
    for (g, v) in ranked {
        if GENES.contains(&g.as_str()) {
            c.insert(g, vec![v[0].clone(), v.get(1).unwrap_or(&v[0]).clone()]);
        }
    }
    c
}

fn kourami(dir: &str, s: &str) -> Calls {
    let mut seen: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for l in read(&format!("{dir}/{s}/kourami/{s}.result")).lines() {
        let a = l.split('\t').next().unwrap().trim();
        if !a.is_empty() {
            seen.entry(a.split('*').next().unwrap().into()).or_default().push(a.into());
        }
    }
    seen.into_iter().filter(|(g, v)| GENES.contains(&g.as_str()) && v.len() >= 2).map(|(g, v)| (g, v[..2].to_vec())).collect()
}

#[derive(PartialEq, Clone, Copy)]
enum V {
    Right,
    Wrong,
    Unjudged,
    Held,
    OldG,
}

struct Ctx<'a> {
    gg: &'a GGroups,
    kourami: bool,
    released: bool,
}

/// the verdict of call n against the haplotype names at level k
fn judge(cx: &Ctx, n: &str, names: &[String], dist: i64, k: &str, exact: bool) -> V {
    if k == "G" {
        // without hla_nom_g.txt the G level is not judged at all (a three-field cut is not a G group)
        if cx.gg.map.is_empty() {
            return V::Unjudged;
        }
        let tg: HashSet<String> = names.iter().filter_map(|x| cx.gg.of(x)).collect();
        let Some(cg) = cx.gg.of(n) else { return V::Unjudged };
        if tg.is_empty() {
            return V::Unjudged;
        }
        if cg.starts_with('?') {
            return V::OldG;
        }
        return if tg.contains(&cg) { V::Right } else { V::Wrong };
    }
    let k: usize = k.parse().unwrap();
    if cx.kourami && k == 4 {
        return V::Unjudged;
    }
    let nn = n.strip_suffix('G').unwrap_or(n);
    if nf(nn) < k {
        return if cx.released { V::Held } else if k <= 2 { V::Wrong } else { V::Unjudged };
    }
    let deep: Vec<&String> = names.iter().filter(|x| nf(x) >= k).collect();
    if deep.is_empty() {
        return V::Unjudged;
    }
    if exact && k == 4 && dist > 0 {
        return V::Wrong;
    }
    if deep.iter().any(|x| cut(x, k) == cut(nn, k)) { V::Right } else { V::Wrong }
}

fn permutations(n: usize) -> Vec<Vec<usize>> {
    // in the order of Python's itertools.permutations, which decides ties
    if n == 0 {
        return vec![vec![]];
    }
    let mut out = vec![];
    for i in 0..n {
        for mut p in permutations(n - 1) {
            for x in p.iter_mut() {
                if *x >= i {
                    *x += 1;
                }
            }
            p.insert(0, i);
            out.push(p);
        }
    }
    out
}

#[derive(Default)]
struct Count(HashMap<String, i64>);

impl Count {
    fn add(&mut self, k: &str, v: i64) {
        *self.0.entry(k.into()).or_default() += v;
    }
    fn get(&self, k: &str) -> i64 {
        self.0.get(k).copied().unwrap_or(0)
    }
}

/// 95 % Wilson interval in percent, in the order of operations of the script
fn wilson(k: i64, n: i64) -> (f64, f64) {
    if n == 0 {
        return (f64::NAN, f64::NAN);
    }
    let z = 1.96f64;
    let nf = n as f64;
    let p = k as f64 / nf;
    let d = 1.0 + z * z / nf;
    let c = (p + z * z / (2 * n) as f64) / d;
    let h = z * (p * (1.0 - p) / nf + z * z / (4 * n * n) as f64).sqrt() / d;
    (100.0 * (c - h), 100.0 * (c + h))
}

fn f1(x: f64) -> String {
    if x.is_nan() { "nan".into() } else { format!("{x:.1}") }
}

fn score(truth: &Truth, samples: &[String], calls: &dyn Fn(&str) -> Calls, cx: &Ctx, exact: bool) -> HashMap<&'static str, Count> {
    let mut st: HashMap<&'static str, Count> = HashMap::new();
    for s in samples {
        let all = calls(s);
        for g in GENES {
            let Some(th) = truth.get(&(s.clone(), g.to_string())) else { continue };
            let hh: Vec<&String> = th.keys().collect();
            if hh.is_empty() {
                continue;
            }
            let mut c = all.get(g).cloned().unwrap_or_default();
            let e = st.entry(g).or_default();
            e.add("expected", hh.len() as i64);
            if c.len() == 1 && hh.len() == 2 {
                c.push(c[0].clone());
            }
            if c.is_empty() || c.iter().any(|x| x == "-" || x.is_empty()) {
                e.add("not_covered", hh.len() as i64);
                continue;
            }
            if c.len() != hh.len() {
                e.add("count_mismatch", hh.len() as i64);
                continue;
            }
            for k in LEVELS {
                let mut best: Option<Vec<usize>> = None;
                let mut bs = -1i64;
                for pm in permutations(c.len()) {
                    let v = pm.iter().zip(&hh).filter(|(i, h)| judge(cx, &c[**i], &th[**h].0, th[**h].1, k, false) == V::Right).count() as i64;
                    if v > bs {
                        bs = v;
                        best = Some(pm);
                    }
                }
                for (i, h) in best.unwrap().iter().zip(&hh) {
                    match judge(cx, &c[*i], &th[*h].0, th[*h].1, k, exact) {
                        V::Unjudged => e.add(&format!("unjudged{k}"), 1),
                        V::Held => e.add(&format!("held{k}"), 1),
                        V::OldG => e.add("oldG", 1),
                        v => {
                            e.add(&format!("n{k}"), 1);
                            e.add(&format!("ok{k}"), (v == V::Right) as i64);
                        }
                    }
                }
            }
        }
    }
    st
}

/// `toolcmp DIR [--exact4]`: DIR is the result folder (with out/, the truth and the sample list
/// given by TRUTH, SAMPLES and NOM_G or the defaults below); writes the table to standard output
pub fn run(a: &[&str]) {
    let dir = a.first().copied().unwrap_or_else(|| panic!("toolcmp DIR [--exact4]"));
    let exact = a.contains(&"--exact4");
    let root = env!("CARGO_MANIFEST_DIR");
    let env = |k: &str, d: String| std::env::var(k).unwrap_or(d);
    let truth = load_truth(&env("TRUTH", format!("{root}/validation/results/check30/truth4.tsv")));
    let samples: Vec<String> = read(&env("SAMPLES", format!("{root}/validation/hprc/samples_check30.txt"))).split_whitespace().take(20).map(String::from).collect();
    // hla_nom_g.txt is IPD-IMGT/HLA data (CC BY-ND) and not in the repository; without it the G level
    // is not scored (every G row then counts the calls as not judged)
    let gg = match std::env::var("NOM_G") {
        Ok(p) => GGroups::load(&p),
        Err(_) => {
            eprintln!("toolcmp: NOM_G not set, G groups are not scored");
            GGroups { map: HashMap::new(), names: HashSet::new() }
        }
    };
    let out = format!("{dir}/out");
    type F<'a> = Box<dyn Fn(&str) -> Calls + 'a>;
    let variants: Vec<(&str, bool, bool, F)> = vec![
        ("hla-wgs (bester Kandidat)", false, false, Box::new(|s: &str| hlawgs_best(&out, s))),
        ("hla-wgs (nur freigegeben)", false, true, Box::new(|s: &str| hlawgs_released(&out, s))),
        ("T1K", false, false, Box::new(|s: &str| t1k(&out, s))),
        ("OptiType", false, false, Box::new(|s: &str| optitype(&out, s))),
        ("HISAT-genotype", false, false, Box::new(|s: &str| hisat(&out, s))),
        ("Kourami", true, false, Box::new(|s: &str| kourami(&out, s))),
    ];
    let mut o = String::from("variant\tgene\texpected\tnot_covered\tlevel\tright\tscored\tpct\twilson_lo\twilson_hi\treleased_or_unjudged\n");
    for (name, kour, rel, f) in &variants {
        let cx = Ctx { gg: &gg, kourami: *kour, released: *rel };
        let st = score(&truth, &samples, f.as_ref(), &cx, exact);
        for g in GENES {
            let empty = Count::default();
            let e = st.get(g).unwrap_or(&empty);
            for k in LEVELS {
                let (n, ok) = (e.get(&format!("n{k}")), e.get(&format!("ok{k}")));
                let (lo, hi) = wilson(ok, n);
                let pct = if n > 0 { 100.0 * ok as f64 / n as f64 } else { f64::NAN };
                let last = if *rel { e.get(&format!("held{k}")) } else { e.get(&format!("unjudged{k}")) };
                o.push_str(&format!("{name}\t{g}\t{}\t{}\t{k}\t{ok}\t{n}\t{}\t{}\t{}\t{last}\n", e.get("expected"), e.get("not_covered"), f1(pct), f1(lo), f1(hi)));
            }
        }
    }
    print!("{o}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fields_and_cut() {
        assert_eq!(nf("DRB1*13:01:01:10"), 4);
        assert_eq!(nf("A*01:52:02N"), 3);
        assert_eq!(nf("A*01:01:01G"), 3);
        assert_eq!(cut("A*01:52:02N", 3), "A*01:52:02N");
        assert_eq!(cut("A*01:52:02N", 2), "A*01:52");
    }

    #[test]
    fn permutation_order_as_itertools() {
        assert_eq!(permutations(2), vec![vec![0, 1], vec![1, 0]]);
        assert_eq!(permutations(3)[..3], [vec![0, 1, 2], vec![0, 2, 1], vec![1, 0, 2]]);
    }

    #[test]
    fn wilson_matches_the_table() {
        let (lo, hi) = wilson(40, 40);
        assert_eq!((f1(lo), f1(hi)), ("91.2".into(), "100.0".into()));
        let (lo, hi) = wilson(275, 314);
        assert_eq!((f1(lo), f1(hi)), ("83.5".into(), "90.8".into()));
    }
}
