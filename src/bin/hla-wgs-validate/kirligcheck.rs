//! `kir-ligands-check DBDIR HLATRUTH KIRTRUTH OUTDIR SET=SAMPLES.txt:HLARUNDIR:KIRCALLDIR ...`:
//! the receptor-ligand pairs of `hla-wgs kir-ligands` from the calls of hla-wgs and kir-wgs
//! against the same pairs from the assembled haplotypes of both regions.
//!
//! Truth: per haplotype the HLA-A, -B and -C allele of the exon projection
//! (`HLATRUTH/S.H.exon.tsv`, core row; the ligand is read from an allele whose exons equal the
//! assembly's, columns 5 and 6, and is unknown when no allele has the same exons) and the KIR gene copies
//! of `kir-wgs-validate truth` (`KIRTRUTH/S.H.tsv`, one line per copy). Both are put into the result
//! formats and given to the same `combine` as the calls (`HLARUNDIR/S.json`, `KIRCALLDIR/S.json`).
//! Output: `pairs.tsv` (per set and pair: same state, call says unknown, call wrong, truth
//! unknown), `licensing.tsv` (inhibitory KIR with or without a strong ligand), `errors.tsv`,
//! `receptor_presence.tsv` (the seven receptors present or absent as in the truth, by whether
//! kir-wgs calls the copy number of the gene certain).
use crate::db::Db;
use crate::{groups, kirlig};
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::io::Write;

fn read(p: &str) -> Option<String> {
    std::fs::read_to_string(p).ok()
}

/// truth in the hla-wgs result format, genes A, B, C
fn hla_truth(db: &Db, dir: &str, s: &str) -> Option<Value> {
    let mut per: BTreeMap<String, Vec<Value>> = BTreeMap::new();
    let mut haps = 0;
    for h in ["h1", "h2", "mat", "pat"] {
        let Some(t) = read(&format!("{dir}/{s}.{h}.exon.tsv")) else { continue };
        haps += 1;
        let mut seen: Vec<String> = vec![];
        for l in t.lines() {
            let r: Vec<&str> = l.split('\t').collect();
            if r.len() < 9 || r[7] != "1" || !matches!(r[0], "A" | "B" | "C") || seen.iter().any(|x| x == r[0]) {
                continue;
            }
            seen.push(r[0].to_string());
            let g = r[0];
            // an allele with the same exons as the assembly and exons 1 to 3 in the database, if any
            let found = r[4].split(',').chain(r[5].split(',')).filter(|x| !x.is_empty() && *x != "-").find_map(|n| {
                let a = db.ref_[g].iter().find(|a| a.name == n)?;
                let c = (1..=3).map(|k| a.exon(k).map(|e| e.to_vec())).collect::<Option<Vec<_>>>()?.concat();
                Some((n, c))
            });
            let (same, cds) = match found {
                Some((n, c)) => (Some(n), Some(c)),
                None => (None, None),
            };
            let (res, lig, lead) = match (&same, &cds) {
                (Some(_), Some(c)) => (4, groups::ligand(g, c), groups::leader21(g, c).map(|x| x.to_string())),
                _ => (0, None, None),
            };
            let name = same.unwrap_or(r[3]).to_string();
            per.entry(g.into()).or_default().push(json!({"allele": name, "safe_call": name, "resolution": res, "ligand": lig, "leader_m21": lead}));
        }
    }
    if haps != 2 {
        return None;
    }
    let genes: Vec<Value> = per.into_iter().filter(|(_, v)| v.len() == 2).map(|(g, v)| json!({"gene": g, "copies": 2, "alleles": v})).collect();
    Some(json!({"sample": s, "genes": genes}))
}

/// truth in the kir-wgs result format
fn kir_truth(dir: &str, s: &str) -> Option<Value> {
    let mut copies = vec![];
    let mut haps = 0;
    for h in ["h1", "h2", "mat", "pat"] {
        let Some(t) = read(&format!("{dir}/{s}.{h}.tsv")) else { continue };
        haps += 1;
        for l in t.lines() {
            let r: Vec<&str> = l.split('\t').collect();
            if r.len() >= 15 {
                copies.push(json!({"gene": r[6], "certain": r[14].split(',').next().unwrap_or("")}));
            }
        }
    }
    (haps == 2).then(|| json!({"schema": "genome.kir.v1", "sample": s, "copies": copies}))
}

/// keep only HLA genes A, B, C of a result, as in the truth
fn hla_calls(p: &str) -> Option<Value> {
    let mut h: Value = serde_json::from_str(&read(p)?).ok()?;
    let g: Vec<Value> = h["genes"].as_array()?.iter().filter(|g| matches!(g["gene"].as_str(), Some("A" | "B" | "C"))).cloned().collect();
    h["genes"] = json!(g);
    Some(h)
}

fn definite(s: &str) -> bool {
    !s.contains("unknown")
}

pub fn run(dbdir: &str, hla_truth_dir: &str, kir_truth_dir: &str, out: &str, sets: &[&str]) {
    let db = Db::load(&format!("{dbdir}/hladb.json.gz"));
    std::fs::create_dir_all(out).unwrap();
    let mut err = std::fs::File::create(format!("{out}/errors.tsv")).unwrap();
    writeln!(err, "set\tsample\treceptor\tligand\ttruth\tcall").unwrap();
    // (set, receptor, ligand) -> [same, call unknown, wrong, truth unknown]
    let mut cnt: BTreeMap<(String, String, String), [usize; 4]> = BTreeMap::new();
    // set -> [same, call unknown, wrong, truth unknown] for the licensing statement per inhibitory KIR
    let mut lic: BTreeMap<String, [usize; 4]> = BTreeMap::new();
    let mut b21: BTreeMap<String, [usize; 3]> = BTreeMap::new();
    let mut genomes: BTreeMap<String, usize> = BTreeMap::new();
    // (set, copy number called certain by kir-wgs) -> [receptor present or absent as in the truth, not]
    let mut pres: BTreeMap<(String, &str), [usize; 2]> = BTreeMap::new();
    for set in sets {
        let (name, rest) = set.split_once('=').expect("SET=SAMPLES.txt:HLARUNDIR:KIRCALLDIR");
        let p: Vec<&str> = rest.split(':').collect();
        assert!(p.len() == 3, "SET=SAMPLES.txt:HLARUNDIR:KIRCALLDIR");
        for s in read(p[0]).expect("sample list").split_whitespace() {
            let (Some(ht), Some(kt), Some(hc), Some(kc)) = (
                hla_truth(&db, hla_truth_dir, s),
                kir_truth(kir_truth_dir, s),
                hla_calls(&format!("{}/{s}.json", p[1])),
                read(&format!("{}/{s}.json", p[2])).and_then(|x| serde_json::from_str::<Value>(&x).ok()),
            ) else {
                continue;
            };
            *genomes.entry(name.into()).or_default() += 1;
            for r in ["KIR2DL1", "KIR2DS1", "KIR2DL2", "KIR2DL3", "KIR3DL1", "KIR3DL2", "KIR2DS2"] {
                let has = |x: &Value| x["copies"].as_array().is_some_and(|v| v.iter().any(|c| c["gene"] == r));
                let cert = match kc["copy_number"].as_array().and_then(|v| v.iter().find(|c| c["gene"] == r)).and_then(|c| c["certain"].as_bool()) {
                    Some(true) => "yes",
                    Some(false) => "no",
                    None => "not given",
                };
                pres.entry((name.to_string(), cert)).or_default()[(has(&kt) != has(&kc)) as usize] += 1;
            }
            let t = kirlig::combine(&ht, &kt);
            let c = kirlig::combine(&hc, &kc);
            for (a, b) in t["pairs"].as_array().unwrap().iter().zip(c["pairs"].as_array().unwrap()) {
                let (ts, cs) = (a["state"].as_str().unwrap(), b["state"].as_str().unwrap());
                let (rec, li) = (a["receptor"].as_str().unwrap().to_string(), a["ligand"].as_str().unwrap().to_string());
                let e = cnt.entry((name.to_string(), rec.clone(), li.clone())).or_default();
                let k = if !definite(ts) {
                    3
                } else if ts == cs {
                    0
                } else if !definite(cs) {
                    1
                } else {
                    writeln!(err, "{name}\t{s}\t{rec}\t{li}\t{ts}\t{cs}").unwrap();
                    2
                };
                e[k] += 1;
            }
            let l = lic.entry(name.into()).or_default();
            for r in ["KIR2DL1", "KIR2DL2", "KIR2DL3", "KIR3DL1", "KIR3DL2"] {
                let st = |x: &Value| {
                    let has = |k: &str| x[k].as_array().is_some_and(|v| v.iter().any(|y| y == r));
                    if has("inhibitory_kir_with_strong_ligand") {
                        "with"
                    } else if has("inhibitory_kir_without_strong_ligand") {
                        "without"
                    } else if has("inhibitory_kir_ligand_unknown") {
                        "unknown"
                    } else {
                        "absent"
                    }
                };
                let (ts, cs) = (st(&t), st(&c));
                let k = if ts == "unknown" {
                    3
                } else if ts == cs {
                    0
                } else if cs == "unknown" {
                    1
                } else {
                    writeln!(err, "{name}\t{s}\t{r}\tlicensing\t{ts}\t{cs}").unwrap();
                    2
                };
                l[k] += 1;
            }
            let bb = b21.entry(name.into()).or_default();
            let (tb, cb) = (t["hla_b_m21"].as_str().unwrap_or(""), c["hla_b_m21"].as_str().unwrap_or(""));
            if tb != "unknown" {
                if tb == cb {
                    bb[0] += 1;
                } else if cb == "unknown" {
                    bb[1] += 1;
                } else {
                    bb[2] += 1;
                    writeln!(err, "{name}\t{s}\tHLA-B\t-21\t{tb}\t{cb}").unwrap();
                }
            }
        }
    }
    let mut pf = std::fs::File::create(format!("{out}/pairs.tsv")).unwrap();
    writeln!(pf, "set\tgenomes\treceptor\tligand\tsame\tcall_unknown\twrong\ttruth_unknown").unwrap();
    for ((set, r, l), [a, b, c, d]) in &cnt {
        writeln!(pf, "{set}\t{}\t{r}\t{l}\t{a}\t{b}\t{c}\t{d}", genomes[set]).unwrap();
    }
    let mut rf = std::fs::File::create(format!("{out}/receptor_presence.tsv")).unwrap();
    writeln!(rf, "set\tgenomes\tcopy_number_certain\treceptors\tsame\twrong").unwrap();
    for ((set, c), [a, b]) in &pres {
        writeln!(rf, "{set}\t{}\t{c}\t{}\t{a}\t{b}", genomes[set], a + b).unwrap();
    }
    let mut lf = std::fs::File::create(format!("{out}/licensing.tsv")).unwrap();
    writeln!(lf, "set\tgenomes\twhat\tsame\tcall_unknown\twrong\ttruth_unknown").unwrap();
    for (set, [a, b, c, d]) in &lic {
        writeln!(lf, "{set}\t{}\tinhibitory KIR with or without a strong ligand (5 receptors per genome)\t{a}\t{b}\t{c}\t{d}", genomes[set]).unwrap();
    }
    for (set, [a, b, c]) in &b21 {
        writeln!(lf, "{set}\t{}\tHLA-B -21 M/T of both copies\t{a}\t{b}\t{c}\t-", genomes[set]).unwrap();
    }
}
