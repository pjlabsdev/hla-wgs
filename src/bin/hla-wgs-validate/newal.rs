//! `new-alleles DBDIR SET=SAMPLES.txt:TRUTH4.tsv ...`: full-length gene sequences in the assembled
//! haplotypes that no database allele has, grouped by what the database knows of them.
//!
//! For every haplotype and gene with a truth (`truth4`) at edit distance > 0 to the nearest
//! full-length allele, the exon projection (`S.hap.exon*.tsv`, column 5: full alleles whose exons
//! equal the assembly's) tells what kind of novelty it is:
//! - `first_full_gene`: the coding sequence equals alleles that the database holds without introns
//!   only (imputed); the assembly gives their first full gene;
//! - `new_noncoding`: the coding sequence equals a full-length allele, the gene differs in introns or
//!   untranslated regions, a new allele at the fourth field;
//! - `new_coding`: no allele has the same exons.
//! Output (stdout): one line per kind, gene and nearest name with the number of haplotypes and sets;
//! then totals. Only allele names are written, no sequences.
use crate::common::*;
use std::collections::{BTreeMap, BTreeSet, HashMap};

pub fn run(dbdir: &str, sets: &[&str]) {
    let d = db(&format!("{dbdir}/hladb.json.gz"));
    let imp: HashMap<String, bool> = genes(&d).iter().flat_map(|g| alleles(g).iter()).map(|a| (s(a, "name").to_string(), b(a, "imputed"))).collect();
    // (kind, gene, names) -> (haplotypes, sets)
    let mut out: BTreeMap<(String, String, String), (usize, BTreeSet<String>)> = BTreeMap::new();
    let mut judged = 0;
    let mut novel = 0;
    for set in sets {
        let (name, rest) = set.split_once('=').expect("SET=SAMPLES.txt:TRUTH4.tsv");
        let (sl, tf) = rest.split_once(':').expect("SET=SAMPLES.txt:TRUTH4.tsv");
        let samples: BTreeSet<String> = read(sl).split_whitespace().map(String::from).collect();
        let mut t4: HashMap<(String, String, String), i64> = HashMap::new();
        for l in read(tf).lines() {
            let r: Vec<&str> = l.split('\t').collect();
            if r.len() >= 5 && r[2] != "_done" {
                if let Ok(x) = r[3].parse() {
                    t4.insert((r[0].into(), r[1].into(), r[2].into()), x);
                }
            }
        }
        let dir = std::path::Path::new(tf).parent().map(|p| p.to_string_lossy().into_owned()).unwrap_or(".".into());
        let mut files: Vec<String> = std::fs::read_dir(&dir).unwrap().filter_map(|e| e.ok().map(|e| e.file_name().to_string_lossy().into_owned())).filter(|f| f.contains(".exon") && f.ends_with(".tsv")).collect();
        files.sort();
        let mut seen: BTreeSet<(String, String, String)> = BTreeSet::new();
        for f in files {
            let p: Vec<&str> = f.split('.').collect();
            if p.len() < 3 || !samples.contains(p[0]) {
                continue;
            }
            for l in read(&format!("{dir}/{f}")).lines() {
                let r: Vec<&str> = l.split('\t').collect();
                // column 8: the core exons were found on the haplotype
                if r.len() < 9 || r[7] != "1" {
                    continue;
                }
                let key = (p[0].to_string(), p[1].to_string(), r[0].to_string());
                let Some(dist) = t4.get(&key).copied() else { continue };
                if !seen.insert(key) {
                    continue;
                }
                judged += 1;
                if dist == 0 {
                    continue;
                }
                novel += 1;
                let cds: Vec<&str> = if r[4] == "-" { vec![] } else { r[4].split(',').collect() };
                let (kind, names) = if cds.is_empty() {
                    ("new_coding", r[3].to_string())
                } else if cds.iter().all(|x| imp.get(*x).copied().unwrap_or(false)) {
                    ("first_full_gene", cds.join(","))
                } else {
                    ("new_noncoding", cds.iter().filter(|x| !imp.get(**x).copied().unwrap_or(false)).take(3).cloned().collect::<Vec<_>>().join(","))
                };
                let e = out.entry((kind.into(), r[0].into(), names)).or_insert((0, BTreeSet::new()));
                e.0 += 1;
                e.1.insert(name.to_string());
            }
        }
    }
    println!("kind\tgene\tnearest\thaplotypes\tsets");
    let mut tot: BTreeMap<String, (usize, usize)> = BTreeMap::new();
    for ((k, g, n), (c, ss)) in &out {
        println!("{k}\t{g}\t{n}\t{c}\t{}", ss.iter().cloned().collect::<Vec<_>>().join(","));
        let t = tot.entry(k.clone()).or_default();
        t.0 += 1;
        t.1 += c;
    }
    println!("\n# haplotype-genes judged {judged}, without an identical full-length allele {novel}");
    for (k, (n, c)) in tot {
        println!("# {k}: {n} distinct, {c} haplotypes");
    }
}
