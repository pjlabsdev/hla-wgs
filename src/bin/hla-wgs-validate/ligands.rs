//! `ligand-rules DBDIR PROTDIR OUTDIR`: checks the KIR ligand and HLA-B leader rules of
//! `src/groups.rs` (`ligand`, `leader21`) against independent sources.
//!
//! 1. `protein.tsv`: for every HLA-A, -B and -C allele of the database with exons 1 to 3, the
//!    result of the rules (read from the coding sequence) against the residues of the translation
//!    that IPD-IMGT/HLA publishes (`PROTDIR/{A,B,C}_prot.fasta`, leader of 24 residues; entries
//!    that do not start with the leader are skipped): residue 80 for C1 (N) and C2 (K), residues
//!    77 to 83 for Bw4 (82 L and 83 R) and Bw6 (83 G), leader residue -21 (fourth).
//! 2. `serology.tsv`: the Bw4 or Bw6 group from the sequence against the serological antigen that
//!    the WMDA assigns to the allele (`DBDIR/rel_dna_ser.txt`, unambiguous antigen) and the list
//!    of Bw4- and Bw6-associated antigens of hla.alleles.org ("Bw4 and Bw6 associated
//!    specificities", 14 Oct 2026).
//! 3. `leader_groups.tsv`: per first field of HLA-B the share of alleles with -21M, against the
//!    statements of Horowitz et al. 2016 (Sci Immunol 1:eaag1672): nine Bw6 groups and one Bw4
//!    group (B*38) carry -21M, all other groups -21T; -21M named for B*07, B*08, B*73:01, B*81:01.
//!    Only allele names and counts are written.
use crate::db::Db;
use crate::groups;
use std::collections::{BTreeMap, HashMap};
use std::io::Write;

const BW4_B: &[&str] = &["5", "5102", "5103", "13", "17", "27", "37", "38", "44", "47", "49", "51", "52", "53", "57", "58", "59", "63", "77"];
const BW4_A: &[&str] = &["9", "23", "24", "2403", "25", "32"];
const BW6_B: &[&str] = &[
    "7", "703", "8", "14", "18", "22", "2708", "35", "39", "3901", "3902", "40", "4005", "41", "42", "45", "46", "48", "50", "54", "55", "56", "60", "61", "62", "64", "65", "67", "70", "71", "72", "73",
    "75", "76", "78", "81", "82",
];

fn prot(p: &str) -> HashMap<String, Vec<u8>> {
    let mut m = HashMap::new();
    let mut name = String::new();
    let mut seq = vec![];
    for l in std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{p}: {e}")).lines() {
        if let Some(h) = l.strip_prefix('>') {
            if !name.is_empty() {
                m.insert(std::mem::take(&mut name), std::mem::take(&mut seq));
            }
            name = h.split_whitespace().nth(1).unwrap_or("").to_string();
        } else {
            seq.extend(l.trim().bytes());
        }
    }
    if !name.is_empty() {
        m.insert(name, seq);
    }
    m
}

/// the antigen of a WMDA serology value in `list`: the value itself, else its first two digits
/// (rel_dna_ser.txt writes some antigens with four digits, e.g. 2301 for A23)
fn in_list(v: &str, list: &[&str]) -> bool {
    list.contains(&v) || (v.len() == 4 && list.contains(&&v[..2]))
}

pub fn run(dbdir: &str, protdir: &str, out: &str) {
    let db = Db::load(&format!("{dbdir}/hladb.json.gz"));
    std::fs::create_dir_all(out).unwrap();
    // 1. rules against the published translation
    let mut pf = std::fs::File::create(format!("{out}/protein.tsv")).unwrap();
    writeln!(pf, "gene\trule\talleles_compared\tsame\tdifferent\tdifferent_alleles").unwrap();
    let mut ours: BTreeMap<String, (Option<String>, Option<char>)> = BTreeMap::new();
    for g in ["A", "B", "C"] {
        let pr = prot(&format!("{protdir}/{g}_prot.fasta"));
        let (mut lig, mut lead) = ((0, 0, vec![]), (0, 0, vec![]));
        for a in &db.ref_[g] {
            let ex: Option<Vec<u8>> = (1..=3).map(|k| a.exon(k).map(|e| e.to_vec())).collect::<Option<Vec<_>>>().map(|v| v.concat());
            let Some(cds) = ex else { continue };
            let l = groups::ligand(g, &cds);
            let m = groups::leader21(g, &cds);
            ours.insert(a.name.clone(), (l.clone(), m));
            let Some(p) = pr.get(&a.name) else { continue };
            if p.first() != Some(&b'M') || p.len() < 24 + 83 {
                continue;
            }
            let r = |i: usize| p[24 + i - 1];
            let want = match g {
                "C" => match r(80) {
                    b'N' => Some("C1".to_string()),
                    b'K' => Some("C2".to_string()),
                    _ => None,
                },
                _ if r(82) == b'L' && r(83) == b'R' => matches!(r(80), b'I' | b'T').then(|| format!("Bw4-80{}", r(80) as char)),
                "B" if r(83) == b'G' => Some("Bw6".to_string()),
                _ => None,
            };
            if want == l {
                lig.0 += 1;
            } else {
                lig.1 += 1;
                lig.2.push(a.name.clone());
            }
            if g == "B" {
                let wm = match p[3] {
                    b'M' => Some('M'),
                    b'T' => Some('T'),
                    _ => None,
                };
                if wm == m {
                    lead.0 += 1;
                } else {
                    lead.1 += 1;
                    lead.2.push(a.name.clone());
                }
            }
        }
        let list = |v: &Vec<String>| if v.is_empty() { "-".to_string() } else { v.join(",") };
        writeln!(pf, "{g}\tligand\t{}\t{}\t{}\t{}", lig.0 + lig.1, lig.0, lig.1, list(&lig.2)).unwrap();
        if g == "B" {
            writeln!(pf, "{g}\tleader_m21\t{}\t{}\t{}\t{}", lead.0 + lead.1, lead.0, lead.1, list(&lead.2)).unwrap();
        }
    }
    // 2. serology
    let mut sf = std::fs::File::create(format!("{out}/serology.tsv")).unwrap();
    writeln!(sf, "gene\tserology_group\tsequence_group\talleles\texamples").unwrap();
    let mut cnt: BTreeMap<(String, String, String), Vec<String>> = BTreeMap::new();
    for l in std::fs::read_to_string(format!("{dbdir}/rel_dna_ser.txt")).unwrap().lines() {
        if l.starts_with('#') {
            continue;
        }
        let r: Vec<&str> = l.split(';').collect();
        if r.len() < 3 || !(r[0] == "A*" || r[0] == "B*") || r[2].is_empty() || r[2] == "0" || r[2] == "?" {
            continue;
        }
        let g = &r[0][..1];
        let name = format!("{g}*{}", r[1]);
        let Some((Some(l), _)) = ours.get(&name) else { continue };
        // an antigen named in a list as it stands wins over its broad two-digit antigen (B2708 is Bw6)
        let v = r[2];
        let exact = |l: &[&str]| l.contains(&v);
        let broad = |l: &[&str]| v.len() == 4 && l.contains(&&v[..2]);
        let sero = if g == "A" {
            if in_list(v, BW4_A) { "Bw4" } else { "not Bw4" }
        } else if exact(BW4_B) {
            "Bw4"
        } else if exact(BW6_B) {
            "Bw6"
        } else if broad(BW4_B) {
            "Bw4"
        } else if broad(BW6_B) {
            "Bw6"
        } else {
            continue;
        };
        let seq = if l.starts_with("Bw4") { "Bw4" } else { l.as_str() };
        cnt.entry((g.to_string(), sero.to_string(), seq.to_string())).or_default().push(name);
    }
    // alleles of A without Bw4 have no ligand from the sequence (None): count them too
    for l in std::fs::read_to_string(format!("{dbdir}/rel_dna_ser.txt")).unwrap().lines() {
        let r: Vec<&str> = l.split(';').collect();
        if r.len() >= 3 && r[0] == "A*" && !r[2].is_empty() && r[2] != "0" && r[2] != "?" && !in_list(r[2], BW4_A) {
            let name = format!("A*{}", r[1]);
            if let Some((None, _)) = ours.get(&name) {
                cnt.entry(("A".into(), "not Bw4".into(), "none".into())).or_default().push(name);
            }
        }
    }
    for ((g, s, q), v) in &cnt {
        let ex = if s.starts_with(q.as_str()) || (s == "not Bw4" && q == "none") { "-".to_string() } else { v.join(",") };
        writeln!(sf, "{g}\t{s}\t{q}\t{}\t{ex}", v.len()).unwrap();
    }
    // 3. leader -21 per first field of HLA-B
    let mut lf = std::fs::File::create(format!("{out}/leader_groups.tsv")).unwrap();
    writeln!(lf, "group\talleles\tm21\tt21\tmajority\tbw_majority").unwrap();
    let mut grp: BTreeMap<String, (usize, usize, BTreeMap<String, usize>)> = BTreeMap::new();
    for (n, (l, m)) in ours.iter().filter(|(n, _)| n.starts_with("B*")) {
        let f1 = n.split(':').next().unwrap().to_string();
        let e = grp.entry(f1).or_default();
        match m {
            Some('M') => e.0 += 1,
            Some('T') => e.1 += 1,
            _ => {}
        }
        if let Some(l) = l {
            *e.2.entry(if l.starts_with("Bw4") { "Bw4".into() } else { l.clone() }).or_default() += 1;
        }
    }
    for (g, (m, t, bw)) in &grp {
        let bwm = bw.iter().max_by_key(|x| x.1).map(|x| x.0.clone()).unwrap_or("-".into());
        writeln!(lf, "{g}\t{}\t{m}\t{t}\t{}\t{bwm}", m + t, if m > t { "M" } else { "T" }).unwrap();
    }
}
