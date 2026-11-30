//! `expression DBDIR TRUTHDIR OUTDIR SET=SAMPLES.txt:RUNDIR ...`: checks the expression markers
//! of `src/expr.rs` against assembled haplotypes.
//!
//! For every haplotype `TRUTHDIR/S.H.mhc.fa` with an exon projection `S.H.exon.tsv`, the marker
//! is located within 60 kb of the haplotype's HLA-C or HLA-DPB1 gene (core row of the projection)
//! on both strands, and the state is read there (`haplotypes.tsv`). Then:
//! 1. `allele_sequence.tsv`: the state that `hla-wgs` gives for the haplotype's true allele
//!    (allele sequence, else same three or two fields) against the assembly;
//! 2. `rs2395471_by_allele.tsv` (and the same for rs9264942, which `hla-wgs` does not report):
//!    state per two-field allele where all haplotypes agree and there are at least two, and a
//!    leave-one-genome-out check (`table_logo.tsv`);
//! 4. `literature.tsv`: states of all database alleles of the allele groups that the original
//!    papers name for each state (Kulkarni 2011 for rs67384697, Petersdorf 2015 for rs9277534).
//! 3. `calls.tsv`: genotype (both copies) from the alleles `hla-wgs` called with at least two
//!    fields (RUNDIR/S.conf.tsv)
//!    against the genotype of the two assembled haplotypes; table markers leave the genome out.
use crate::db::Db;
use crate::expr::{self, Marker, Source};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;

/// marker that `hla-wgs` does not report: linked to HLA-C, checked here only
const RS9264942: Marker = Marker {
    rs: "rs9264942",
    gene: "C",
    grch38: "chr6:31306603",
    left: "TAAGAATCTGAAAGAGAAAGACCTGAGAATTTTTGTCCCACAAGAGACAGACCCACTTCC",
    ref_allele: "T",
    right: "AGGCACTGTGGGACTTTCTGAGCCCCATGTGGCCCTGCTCCTGGAAGCTCATGGAGGAGC",
    minus: true,
    states: &[],
    source: Source::AssemblyTable,
    reference: "",
};

fn fasta(p: &str) -> BTreeMap<String, Vec<u8>> {
    let mut m = BTreeMap::new();
    let mut name = String::new();
    let mut seq = vec![];
    for l in std::fs::read_to_string(p).unwrap().lines() {
        if let Some(h) = l.strip_prefix('>') {
            if !name.is_empty() {
                m.insert(std::mem::take(&mut name), std::mem::take(&mut seq));
            }
            name = h.split_whitespace().next().unwrap_or("").to_string();
        } else {
            seq.extend(l.trim().bytes().map(|c| c.to_ascii_uppercase()));
        }
    }
    if !name.is_empty() {
        m.insert(name, seq);
    }
    m
}

fn two(a: &str) -> String {
    a.split(':').take(2).collect::<Vec<_>>().join(":")
}

struct Hap {
    sample: String,
    hap: String,
    /// gene -> true allele
    allele: BTreeMap<String, String>,
    /// rs -> state
    state: BTreeMap<String, String>,
}

/// table per two-field allele from the haplotypes, leaving out one sample
fn table(haps: &[Hap], rs: &str, gene: &str, leave: Option<&str>) -> BTreeMap<String, String> {
    let mut c: BTreeMap<String, BTreeMap<String, usize>> = BTreeMap::new();
    for h in haps.iter().filter(|h| Some(h.sample.as_str()) != leave) {
        if let (Some(a), Some(s)) = (h.allele.get(gene), h.state.get(rs)) {
            *c.entry(two(a)).or_default().entry(s.clone()).or_default() += 1;
        }
    }
    c.into_iter()
        .filter(|(_, v)| v.len() == 1 && v.values().sum::<usize>() >= 2)
        .map(|(k, v)| (k, v.into_keys().next().unwrap()))
        .collect()
}

pub fn run(dbdir: &str, truthdir: &str, out: &str, sets: &[&str]) {
    let db = Db::load(&format!("{dbdir}/hladb.json.gz"));
    std::fs::create_dir_all(out).unwrap();
    let all: Vec<&Marker> = expr::MARKERS.iter().chain(std::iter::once(&RS9264942)).collect();
    let mut set_of: BTreeMap<String, String> = BTreeMap::new();
    let mut run_of: BTreeMap<String, String> = BTreeMap::new();
    for s in sets {
        let (name, rest) = s.split_once('=').expect("SET=SAMPLES.txt:RUNDIR");
        let (sl, rd) = rest.split_once(':').expect("SET=SAMPLES.txt:RUNDIR");
        for x in std::fs::read_to_string(sl).unwrap().split_whitespace() {
            set_of.insert(x.to_string(), name.to_string());
            run_of.insert(x.to_string(), rd.to_string());
        }
    }
    // 0. haplotypes
    let mut files: Vec<String> = std::fs::read_dir(truthdir)
        .unwrap()
        .filter_map(|e| e.ok().map(|e| e.file_name().to_string_lossy().into_owned()))
        .filter(|f| f.ends_with(".mhc.fa"))
        .collect();
    files.sort();
    let mut haps: Vec<Hap> = vec![];
    let mut ht = std::fs::File::create(format!("{out}/haplotypes.tsv")).unwrap();
    writeln!(ht, "sample\thaplotype\tset\tgene\ttrue_allele\tmarker\tstate\tedit_distance").unwrap();
    for f in &files {
        let stem = &f[..f.len() - ".mhc.fa".len()];
        let Some((sample, hap)) = stem.split_once('.') else { continue };
        if !set_of.contains_key(sample) {
            continue;
        }
        let ex = format!("{truthdir}/{stem}.exon.tsv");
        let Ok(ext) = std::fs::read_to_string(&ex) else { continue };
        let seqs = fasta(&format!("{truthdir}/{f}"));
        let mut h = Hap { sample: sample.into(), hap: hap.into(), allele: BTreeMap::new(), state: BTreeMap::new() };
        let mut loc: BTreeMap<String, (String, usize)> = BTreeMap::new();
        for l in ext.lines() {
            let r: Vec<&str> = l.split('\t').collect();
            if r.len() >= 9 && r[7] == "1" && (r[0] == "C" || r[0] == "DPB1") && !loc.contains_key(r[0]) {
                if let Some((c, p)) = r[1].rsplit_once(':') {
                    loc.insert(r[0].into(), (c.into(), p.parse().unwrap_or(0)));
                    h.allele.insert(r[0].into(), r[3].into());
                }
            }
        }
        for m in &all {
            let Some((ctg, pos)) = loc.get(m.gene) else { continue };
            let Some(s) = seqs.get(ctg) else { continue };
            let w = &s[pos.saturating_sub(60_000)..(pos + 60_000).min(s.len())];
            let rc = expr::revcomp(w);
            let best = [expr::state_plus(m, w), expr::state_plus(m, &rc)].into_iter().flatten().min_by_key(|x| x.1);
            if let Some((st, ed)) = best {
                writeln!(ht, "{sample}\t{hap}\t{}\t{}\t{}\t{}\t{st}\t{ed}", set_of[sample], m.gene, h.allele[m.gene], m.rs).unwrap();
                h.state.insert(m.rs.into(), st);
            }
        }
        haps.push(h);
    }
    // 1. allele sequence against the assembly
    let mut a1 = std::fs::File::create(format!("{out}/allele_sequence.tsv")).unwrap();
    writeln!(a1, "marker\tfrom\thaplotypes\tright\twrong").unwrap();
    for m in expr::MARKERS.iter().filter(|m| m.source == Source::AlleleSequence) {
        let mut c: BTreeMap<String, (usize, usize)> = BTreeMap::new();
        let mut n = 0;
        for h in &haps {
            let (Some(a), Some(t)) = (h.allele.get(m.gene), h.state.get(m.rs)) else { continue };
            n += 1;
            let p = expr::state_for(m, a, &db.ref_[m.gene]);
            let k = p.as_ref().map_or("none".to_string(), |x| x.1.to_string());
            let e = c.entry(k).or_default();
            if let Some((s, _)) = p {
                if s == *t {
                    e.0 += 1;
                } else {
                    e.1 += 1;
                    eprintln!("allele sequence wrong: {} {} {} {a} assembly {t} predicted {s}", m.rs, h.sample, h.hap);
                }
            }
        }
        for (k, (r, w)) in c {
            writeln!(a1, "{}\t{k}\t{n}\t{r}\t{w}", m.rs).unwrap();
        }
    }
    // 2. tables from the haplotypes, leave one genome out
    let samples: BTreeSet<String> = haps.iter().map(|h| h.sample.clone()).collect();
    let mut tl = std::fs::File::create(format!("{out}/table_logo.tsv")).unwrap();
    writeln!(tl, "marker\thaplotypes\tpredicted\tright\twrong").unwrap();
    for m in all.iter().filter(|m| m.source == Source::AssemblyTable) {
        let t = table(&haps, m.rs, m.gene, None);
        let mut f = std::fs::File::create(format!("{out}/{}_by_allele.tsv", m.rs)).unwrap();
        writeln!(f, "# marker\ttwo_field_allele\tstate_plus_strand\thaplotypes (all agree; {} haplotypes, {} genomes)", haps.len(), samples.len()).unwrap();
        let mut cnt: BTreeMap<String, usize> = BTreeMap::new();
        for h in &haps {
            if let (Some(a), Some(_)) = (h.allele.get(m.gene), h.state.get(m.rs)) {
                *cnt.entry(two(a)).or_default() += 1;
            }
        }
        for (k, v) in &t {
            writeln!(f, "{}\t{k}\t{v}\t{}", m.rs, cnt[k]).unwrap();
        }
        let (mut n, mut p, mut r, mut w) = (0, 0, 0, 0);
        for s in &samples {
            let tt = table(&haps, m.rs, m.gene, Some(s));
            for h in haps.iter().filter(|h| &h.sample == s) {
                let (Some(a), Some(st)) = (h.allele.get(m.gene), h.state.get(m.rs)) else { continue };
                n += 1;
                if let Some(x) = tt.get(&two(a)) {
                    p += 1;
                    if x == st {
                        r += 1;
                    } else {
                        w += 1;
                    }
                }
            }
        }
        writeln!(tl, "{}\t{n}\t{p}\t{r}\t{w}", m.rs).unwrap();
    }
    // 4. allele groups named in the papers
    let lit: &[(&str, &str, &[&str])] = &[
        ("rs67384697", "CC", &["C*03:03", "C*04:01", "C*07:01", "C*07:02"]),
        ("rs67384697", "C", &["C*06:02", "C*08:02", "C*12:03", "C*15:02"]),
        ("rs9277534", "A", &["DPB1*02", "DPB1*04", "DPB1*17"]),
        ("rs9277534", "G", &["DPB1*01", "DPB1*03", "DPB1*05", "DPB1*06", "DPB1*10", "DPB1*11", "DPB1*13", "DPB1*15", "DPB1*16", "DPB1*19"]),
    ];
    let mut lf = std::fs::File::create(format!("{out}/literature.tsv")).unwrap();
    writeln!(lf, "marker	group	state_in_paper	database_alleles_with_sequence	same_state	other_state	other_alleles").unwrap();
    for (rs, want, groups) in lit {
        let m = expr::MARKERS.iter().find(|m| m.rs == *rs).unwrap();
        for gp in *groups {
            let (mut n, mut same, mut other) = (0, 0, vec![]);
            for a in db.ref_[m.gene].iter().filter(|a| a.name.starts_with(&format!("{gp}:"))) {
                if let Some(st) = expr::own_sequence(a).and_then(|q| expr::state_in_allele(m, q)) {
                    n += 1;
                    if st == *want {
                        same += 1;
                    } else {
                        other.push(a.name.clone());
                    }
                }
            }
            writeln!(lf, "{rs}\t{gp}\t{want}\t{n}\t{same}\t{}\t{}", other.len(), if other.is_empty() { "-".into() } else { other.join(",") }).unwrap();
        }
    }
    // 3. from the calls of hla-wgs, both copies
    let mut cf = std::fs::File::create(format!("{out}/calls.tsv")).unwrap();
    writeln!(cf, "set\tmarker\tgenomes\tright\twrong\tunknown").unwrap();
    let mut res: BTreeMap<(String, String), [usize; 3]> = BTreeMap::new();
    for s in &samples {
        let hs: Vec<&Hap> = haps.iter().filter(|h| &h.sample == s).collect();
        if hs.len() != 2 {
            continue;
        }
        let Ok(conf) = std::fs::read_to_string(format!("{}/{s}.conf.tsv", run_of[s])) else { continue };
        let mut calls: BTreeMap<String, Vec<String>> = BTreeMap::new();
        for l in conf.lines().skip(1) {
            let r: Vec<&str> = l.split('\t').collect();
            if r.len() > 4 {
                // the allele behind a call of at least two fields, as hla-wgs reports markers
                let a = if r[4].parse::<usize>().unwrap_or(0) >= 2 { r[2] } else { "-" };
                calls.entry(r[0].into()).or_default().push(a.into());
            }
        }
        for m in expr::MARKERS {
            let truth: Option<Vec<String>> = hs.iter().map(|h| h.state.get(m.rs).cloned()).collect();
            let Some(mut truth) = truth else { continue };
            let Some(c) = calls.get(m.gene).filter(|c| c.len() == 2) else { continue };
            let tt = table(&haps, m.rs, m.gene, Some(s));
            let pred: Option<Vec<String>> = c
                .iter()
                .map(|a| match m.source {
                    Source::AlleleSequence => expr::state_for(m, a, &db.ref_[m.gene]).map(|x| x.0),
                    Source::AssemblyTable => tt.get(&two(a)).cloned(),
                })
                .collect();
            let e = res.entry((set_of[s].clone(), m.rs.into())).or_default();
            match pred {
                None => e[2] += 1,
                Some(mut p) => {
                    p.sort();
                    truth.sort();
                    if p == truth {
                        e[0] += 1;
                    } else {
                        e[1] += 1;
                        eprintln!("call wrong: {} {s} calls {c:?} predicted {p:?} assembly {truth:?}", m.rs);
                    }
                }
            }
        }
    }
    for ((set, rs), [r, w, u]) in res {
        writeln!(cf, "{set}\t{rs}\t{}\t{r}\t{w}\t{u}", r + w + u).unwrap();
    }
}
