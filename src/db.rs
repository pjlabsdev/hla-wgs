//! Reference package: IMGT alleles per gene (genomic, exons), population 2-field frequencies,
//! precomputed donor edit distances.
use ahash::AHashMap;
use serde::Deserialize;
use std::io::Read;

#[derive(Deserialize)]
pub struct AlleleJ {
    pub name: String,
    pub genomic: String,
    pub exons: Vec<(u32, String)>,
    pub imputed: bool,
    pub partial: bool,
    pub extended: bool,
    pub imputed_from: Option<String>,
    pub orig: Option<String>,
}

#[derive(Deserialize)]
struct GeneJ {
    gene: String,
    alleles: Vec<AlleleJ>,
}

#[derive(Deserialize)]
struct DbJ {
    genes: Vec<GeneJ>,
    freq: serde_json::Map<String, serde_json::Value>,
    donor_nm: Vec<(String, String, String, Option<i64>)>,
}

pub struct Allele {
    pub name: String,
    pub genomic: Vec<u8>,
    /// exon number -> sequence, sorted by number
    pub exons: Vec<(u32, Vec<u8>)>,
    pub imputed: bool,
    pub partial: bool,
    pub extended: bool,
    pub imputed_from: Option<String>,
    /// sequence before flank extension (extended alleles only)
    pub orig: Option<Vec<u8>>,
}

impl Allele {
    pub fn exon(&self, k: u32) -> Option<&[u8]> {
        self.exons.iter().find(|e| e.0 == k).map(|e| e.1.as_slice())
    }
}

pub struct Db {
    /// genes in package order
    pub genes: Vec<String>,
    pub ref_: AHashMap<String, Vec<Allele>>,
    /// gene -> ordered (2-field, freq)
    pub freq: AHashMap<String, Vec<(String, f64)>>,
    pub donor_nm: AHashMap<(String, String, String), Option<i64>>,
    /// gene -> copies of dispersed repeats elsewhere in the reference genome that resemble
    /// repeat elements inside the gene (repeat_decoys.fa next to the database, optional)
    pub genome_decoy: AHashMap<String, Vec<Vec<u8>>>,
}

/// The bases of GRCh38 around the class I genes, 600 beyond each end of the allele record and 100
/// inside. No allele record holds them, so a read from there looks like a read of a related gene
/// whose record reaches further: next to HLA-B*07 it gave C*07 two new sites (184:C>G, 200:T>G).
/// Every gene but the own one has them as decoys. HLA_FLANKS=0: off.
const FLANKS: &str = include_str!("../data/flanks_class1.fa");
pub const FLANK_GENES: [&str; 9] = ["A", "B", "C", "E", "F", "G", "H", "K", "V"];

fn add_flanks(out: &mut AHashMap<String, Vec<Vec<u8>>>) {
    if std::env::var("HLA_FLANKS").map_or(false, |v| v == "0") {
        return;
    }
    for rec in FLANKS.split('>').skip(1) {
        let (h, sq) = rec.split_once('\n').unwrap();
        let own = h.split('|').next().unwrap();
        let sq: Vec<u8> = sq.bytes().filter(|b| b.is_ascii_alphabetic()).collect();
        for g in FLANK_GENES.iter().filter(|g| **g != own) {
            out.entry(g.to_string()).or_default().push(sq.clone());
        }
    }
}

/// FASTA with headers ">GENE|location"
fn load_genome_decoys(dbpath: &str) -> AHashMap<String, Vec<Vec<u8>>> {
    let mut out: AHashMap<String, Vec<Vec<u8>>> = AHashMap::new();
    add_flanks(&mut out);
    let p = std::env::var("HLA_DECOYS").unwrap_or_else(|_| {
        std::path::Path::new(dbpath).with_file_name("repeat_decoys.fa").to_string_lossy().into_owned()
    });
    let Ok(txt) = std::fs::read_to_string(&p) else { return out };
    let mut cur: Option<String> = None;
    for line in txt.lines() {
        if let Some(h) = line.strip_prefix('>') {
            let g = h.split('|').next().unwrap().to_string();
            out.entry(g.clone()).or_default().push(vec![]);
            cur = Some(g);
        } else if let Some(g) = &cur {
            out.get_mut(g).unwrap().last_mut().unwrap().extend(line.trim().bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    out
}

impl Db {
    pub fn load(path: &str) -> Db {
        let f = std::fs::File::open(path).unwrap_or_else(|e| crate::errors::fail("HW-E003", &format!("{path}: {e}")));
        let mut s = String::new();
        if path.ends_with(".gz") {
            flate2::read::GzDecoder::new(f).read_to_string(&mut s).unwrap_or_else(|e| crate::errors::fail("HW-E003", &format!("{path}: {e}")));
        } else {
            std::io::BufReader::new(f).read_to_string(&mut s).unwrap_or_else(|e| crate::errors::fail("HW-E003", &format!("{path}: {e}")));
        }
        let j: DbJ = serde_json::from_str(&s).unwrap_or_else(|e| crate::errors::fail("HW-E003", &format!("{path}: not a hla-wgs database ({e})")));
        let mut genes = vec![];
        let mut ref_ = AHashMap::new();
        // hla.dat keeps deleted and renamed names as records without sequence ("Sequence shown to
        // be in error and renamed ..."). build-db before 1.3 imputed each of them from the first
        // full allele of its gene (no exon to compare, so every full allele was "closest"): 198
        // such entries in IPD-IMGT/HLA 3.66, e.g. C*15:05:02:02 = C*01:02:01:01 and DQA1*03:01:01:02
        // = DQA1*01:01:01:01. A carrier of that first allele then had a rival of another group with
        // the same sequence and lost its second field. They are dropped here, so older databases
        // need no rebuild. HLA_KEEP_DELETED=1 keeps them (the behaviour of 1.2).
        let keep_deleted = std::env::var("HLA_KEEP_DELETED").is_ok_and(|v| v == "1");
        let mut dropped = 0usize;
        for g in j.genes {
            genes.push(g.gene.clone());
            let n0 = g.alleles.len();
            let al: Vec<Allele> = g
                .alleles
                .into_iter()
                .filter(|a| keep_deleted || !(a.genomic.is_empty() || (a.imputed && a.exons.is_empty())))
                .map(|a| Allele {
                    name: a.name,
                    genomic: a.genomic.into_bytes(),
                    exons: a.exons.into_iter().map(|(k, v)| (k, v.into_bytes())).collect(),
                    imputed: a.imputed,
                    partial: a.partial,
                    extended: a.extended,
                    imputed_from: a.imputed_from,
                    orig: a.orig.map(|x| x.into_bytes()),
                })
                .collect();
            dropped += n0 - al.len();
            ref_.insert(g.gene, al);
        }
        let mut freq = AHashMap::new();
        for (g, v) in j.freq {
            let m = v.as_object().expect("freq");
            freq.insert(g, m.iter().map(|(k, x)| (k.clone(), x.as_f64().unwrap())).collect());
        }
        let donor_nm = j.donor_nm.into_iter().map(|(g, a, b, v)| ((g, a, b), v)).collect();
        if dropped > 0 {
            eprintln!("[db] {dropped} names without sequence (deleted or renamed in hla.dat) left out");
        }
        Db { genes, ref_, freq, donor_nm, genome_decoy: load_genome_decoys(path) }
    }
}

#[cfg(test)]
mod tests {
    /// a name kept in hla.dat without sequence (deleted or renamed) is not an allele, also in a
    /// database built before 1.3 that imputed it from the first full allele of its gene
    #[test]
    fn names_without_sequence_are_dropped() {
        let dir = std::env::temp_dir().join(format!("hla-wgs-dbtest-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("hladb.json");
        let al = |n: &str, g: &str, ex: &str, imp: bool| serde_json::json!({"name": n, "genomic": g, "exons": if ex.is_empty() { vec![] } else { vec![(2, ex)] }, "imputed": imp, "partial": false, "extended": false, "imputed_from": if imp { Some("C*01:02:01:01") } else { None }, "orig": null});
        let j = serde_json::json!({"genes": [{"gene": "C", "alleles": [
            al("C*01:02:01:01", "ACGTACGTAC", "GTAC", false),
            al("C*15:05:02:02", "ACGTACGTAC", "", true),
            al("C*15:02:01", "ACGTTCGTAC", "TCGT", true),
            al("Cw*0101", "", "", false),
        ]}], "freq": {}, "donor_nm": []});
        std::fs::write(&p, j.to_string()).unwrap();
        let db = super::Db::load(p.to_str().unwrap());
        let names: Vec<&str> = db.ref_["C"].iter().map(|a| a.name.as_str()).collect();
        assert_eq!(names, ["C*01:02:01:01", "C*15:02:01"]);
        std::fs::remove_dir_all(&dir).ok();
    }
}
