//! `fourfield`: the four-field calls of chosen genes (default DRB1 and DQA1), judged two ways and
//! diagnosed case by case.
//!
//! Judging (same truth and pairing as `eval23`):
//! - best candidate (`allele`), the way other typers are usually scored;
//! - released calls only (`safe_call` with four fields), with the release rate;
//! - haplotypes that carry no database allele (`new`) are counted apart: no four-field name can be
//!   right there, a released one is wrong.
//!
//! Diagnosis: for every haplotype where the candidate is not the truth, the candidate allele is
//! aligned to the assembled haplotype and every difference gets its region, its repeat context,
//! whether the nearest database allele covers it at all, whether a paralogous gene carries the
//! same sequence, and how many reads span it with the haplotype's or the candidate's version.
use crate::aln::{Index, Opts};
use crate::bench::{pair, parse_conf, parse_truth, ref_at, right, At, CallRow, Ref};
use crate::calib::wilson;
use crate::common::*;
use crate::eval::{tandem_at, variants, Var};
use rayon::prelude::*;
use std::collections::HashMap;
use std::fmt::Write as _;

/// bases on both sides of a difference (or of the repeat it lies in) that a read must cover
const FLANK: usize = 12;
/// fewer spanning reads than this: the site counts as thin
const THIN: usize = 5;

struct Allele {
    seq: Vec<u8>,
    /// exon number and [start, end) on `seq`
    exons: Vec<(i64, usize, usize)>,
}

fn exon_list(raw: &serde_json::Value, seq: &[u8]) -> Vec<(i64, usize, usize)> {
    // the database keeps the exons as [[number, sequence], ...]
    let mut out = vec![];
    let mut from = 0usize;
    for e in raw.as_array().map(|v| v.as_slice()).unwrap_or(&[]) {
        let Some(n) = e.get(0).and_then(|x| x.as_i64()) else { continue };
        let ex = e.get(1).and_then(|x| x.as_str()).unwrap_or("").as_bytes().to_ascii_uppercase();
        if ex.is_empty() {
            continue;
        }
        if let Some(p) = find(&seq[from.min(seq.len())..], &ex) {
            out.push((n, from + p, from + p + ex.len()));
            from += p + ex.len();
        }
    }
    out
}

fn find(h: &[u8], n: &[u8]) -> Option<usize> {
    if n.is_empty() || n.len() > h.len() {
        return None;
    }
    h.windows(n.len()).position(|w| w == n)
}

fn rc(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            x => *x,
        })
        .collect()
}

fn region(a: &Allele, p: usize) -> String {
    let Some(first) = a.exons.first() else { return "?".into() };
    if p < first.1 {
        return "5'UTR".into();
    }
    for (i, e) in a.exons.iter().enumerate() {
        if p >= e.1 && p < e.2 {
            return format!("exon{}", e.0);
        }
        if let Some(n) = a.exons.get(i + 1) {
            if p >= e.2 && p < n.1 {
                return format!("intron{}", e.0);
            }
        }
    }
    "3'UTR".into()
}

/// the tandem repeat (unit of 1 to 6 bases, at least 2 copies and 4 bases) that contains the
/// change [p, q); an insertion (p == q) may also sit right after the repeat
fn repeat_around(a: &[u8], p: usize, q: usize) -> Option<(usize, usize, usize)> {
    let mut best: Option<(usize, usize, usize)> = None;
    for s in p.saturating_sub(60)..=p.min(a.len().saturating_sub(1)) {
        if let Some((u, e)) = tandem_at(a, s) {
            if e >= q && (e > p || p == q) && e - s >= 4 && best.map_or(true, |b| e - s > b.2 - b.1) {
                best = Some((u, s, e));
            }
        }
    }
    best
}

/// repeats of an allele whose length short reads can get wrong: a run of one base of at least
/// 10, or a unit of 2 to 6 bases over at least 16 bases (maximal, not overlapping)
fn long_repeats(a: &[u8]) -> Vec<(usize, usize, usize)> {
    let mut out = vec![];
    let mut p = 0;
    while p < a.len() {
        match tandem_at(a, p) {
            Some((u, e)) if (u == 1 && e - p >= 10) || (u > 1 && e - p >= 16) => {
                out.push((u, p, e));
                p = e;
            }
            _ => p += 1,
        }
    }
    out
}

/// reads that span the repeat [s0, e0) with FLANK bases on both sides: with the allele's length,
/// and with any length (both flanks in the read, the left one first)
fn span_reads(rd: &[Vec<u8>], a: &[u8], s0: usize, e0: usize) -> (usize, usize) {
    if s0 < FLANK || e0 + FLANK > a.len() {
        return (0, 0);
    }
    let l = a[s0 - FLANK..s0].to_vec();
    let r = a[e0..e0 + FLANK].to_vec();
    let w = a[s0 - FLANK..e0 + FLANK].to_vec();
    let (lr, rr, wr) = (rc(&r), rc(&l), rc(&w));
    let res: Vec<(bool, bool)> = rd
        .par_iter()
        .map(|x| {
            let same = find(x, &w).is_some() || find(x, &wr).is_some();
            let any = |a: &[u8], b: &[u8]| find(x, a).map_or(false, |i| find(&x[i + a.len()..], b).is_some());
            (same, same || any(&l, &r) || any(&lr, &rr))
        })
        .collect();
    (res.iter().filter(|x| x.0).count(), res.iter().filter(|x| x.1).count())
}

/// the candidate window [lo, hi) with every difference inside applied: the haplotype's version
fn hap_window(c: &[u8], lo: usize, hi: usize, vars: &[Var]) -> Vec<u8> {
    let mut o = vec![];
    let mut at = lo;
    for v in vars.iter().filter(|v| v.pos >= lo && v.pos + v.del <= hi) {
        if v.pos < at {
            continue;
        }
        o.extend_from_slice(&c[at..v.pos]);
        o.extend_from_slice(&v.ins);
        at = v.pos + v.del;
    }
    o.extend_from_slice(&c[at..hi]);
    o
}

fn reads(prefix: &str) -> Vec<Vec<u8>> {
    let mut out = vec![];
    for m in ["R1", "R2"] {
        let f = format!("{prefix}.{m}.fq.gz");
        if !exists(&f) {
            continue;
        }
        let mut n = 0usize;
        for l in crate::util::open_reader(&f).lines().map_while(Result::ok) {
            if n % 4 == 1 {
                out.push(l.into_bytes().to_ascii_uppercase());
            }
            n += 1;
        }
    }
    out
}

use std::io::BufRead;

fn count(rd: &[Vec<u8>], w: &[u8]) -> usize {
    if w.is_empty() {
        return 0;
    }
    let r = rc(w);
    rd.par_iter().filter(|x| find(x, w).is_some() || find(x, &r).is_some()).count()
}

struct Set {
    name: String,
    samples: Vec<String>,
    truth: String,
    calls: String,
    reads: Option<String>,
    asm: Option<String>,
}

pub fn run(out: &str, args: &[&str]) {
    let genes: Vec<String> = env_or("GENES", "DRB1,DQA1").split(',').map(String::from).collect();
    let j = db(&env_or("HLA_DB", "db/hladb.json.gz"));
    let mut al: HashMap<String, Allele> = HashMap::new();
    let mut by_gene: HashMap<String, Vec<String>> = HashMap::new();
    for g in crate::common::genes(&j) {
        for a in alleles(g) {
            let seq = own_seq(a).as_bytes().to_ascii_uppercase();
            let n = s(a, "name").to_string();
            let ex = exon_list(&a["exons"], &seq);
            by_gene.entry(s(g, "gene").to_string()).or_default().push(n.clone());
            al.insert(n, Allele { seq, exons: ex });
        }
    }
    let family = |g: &str| g.trim_end_matches(|c: char| c.is_ascii_digit()).to_string();
    let sets: Vec<Set> = args
        .iter()
        .map(|a| {
            let (n, rest) = a.split_once('=').expect("SET=SAMPLES:TRUTH4:CALLDIR[:READDIR[:ASMDIR]]");
            let p: Vec<&str> = rest.split(':').collect();
            Set {
                name: n.to_string(),
                samples: read(p[0]).split_whitespace().map(String::from).collect(),
                truth: p[1].to_string(),
                calls: p[2].to_string(),
                reads: p.get(3).filter(|x| !x.is_empty()).map(|x| x.to_string()),
                asm: p.get(4).filter(|x| !x.is_empty()).map(|x| x.to_string()),
            }
        })
        .collect();
    std::fs::create_dir_all(out).unwrap();
    let mut cases = String::from("set\tsample\tgene\thap\ttruth\ttruth_d\tnearest\tcandidate\talt4\tsafe_call\tresolution\tmargin4\tcandidate_right4\talt4_right4\tcandidate_right3\treleased4\treleased_right4\tcase_class\tdiffs\n");
    let mut reps = String::from("set\tsample\tgene\thap\ttruth\tcandidate\treleased_right4\tpos\tregion\trepeat\tlength\treads_same_length\treads_spanning\n");
    let mut diffs = String::from("set\tsample\tgene\thap\tcandidate\tpos\tregion\tkind\tchange\trepeat\tnearest_covers\thap_version_in_db\tparalog_cand\tparalog_hap\treads_hap\treads_cand\tclass\n");
    // (set, gene) -> counter
    let mut st: OMap<(String, String), Counter> = OMap::default();
    for set in &sets {
        let truth = parse_truth(&read(&set.truth));
        for smp in &set.samples {
            let Some(h) = truth.haps.get(smp).filter(|h| h.len() == 2) else { continue };
            let mut haps = h.clone();
            haps.sort();
            let cf = format!("{}/{smp}.conf.tsv", set.calls);
            let conf = if exists(&cf) { Some(parse_conf(&read(&cf))) } else { None };
            let mut rd: Option<Vec<Vec<u8>>> = None;
            let mut ix: HashMap<String, Option<Index>> = HashMap::new();
            for g in &genes {
                let mut exp: Vec<(String, Option<(i64, Vec<String>)>)> = vec![];
                for hp in &haps {
                    match truth.refs.get(&(smp.clone(), g.clone(), hp.clone())) {
                        Some(Ref::Alleles { d, names }) => exp.push((hp.clone(), Some((*d, names.clone())))),
                        Some(Ref::Unresolved) => exp.push((hp.clone(), None)),
                        None => {}
                    }
                }
                let none: Vec<CallRow> = vec![];
                let c: &Vec<CallRow> = conf.as_ref().and_then(|m| m.get(g)).unwrap_or(&none);
                let best = pair(c, &exp);
                for (ci, ei) in best.iter().enumerate() {
                    let Some((hp, tr)) = exp.get(*ei) else { continue };
                    let cr = c.get(ci);
                    let key = (set.name.clone(), g.clone());
                    let cnt = st.entry(key);
                    cnt.add("haplotypes", 1);
                    let Some((d, names)) = tr else {
                        cnt.add("truth_unresolved", 1);
                        continue;
                    };
                    let at4 = ref_at(*d, names, 4);
                    let kind = match at4 {
                        At::Name(_) => "name",
                        At::New => "new",
                        At::Ambiguous => "ambiguous",
                        At::Short => "short",
                    };
                    cnt.add(&format!("truth_{kind}"), 1);
                    let Some(cr) = cr else {
                        cnt.add("no_call", 1);
                        continue;
                    };
                    let c4 = right(&cr.allele, 4, &at4);
                    let a4 = !cr.alt4.is_empty() && right(&cr.alt4, 4, &at4);
                    let c3 = right(&cr.allele, 3, &ref_at(*d, names, 3));
                    let rel = cr.res >= 4;
                    let rok = rel && right(&cr.safe, 4, &at4);
                    let near = names.iter().any(|n| *n == cr.allele);
                    match at4 {
                        At::Name(_) => {
                            cnt.add("cand_right", c4 as i64);
                            cnt.add("cand_wrong_alt4_right", (!c4 && a4) as i64);
                            cnt.add("cand_wrong_3f_right", (!c4 && c3) as i64);
                            cnt.add("released", rel as i64);
                            cnt.add("released_right", rok as i64);
                        }
                        At::New => {
                            cnt.add("new_cand_is_nearest", near as i64);
                            cnt.add("released_on_new", rel as i64);
                        }
                        _ => cnt.add("released_unjudged", rel as i64),
                    }
                    // diagnosis: the candidate against the assembled haplotype
                    let mut cls = String::from("-");
                    let mut nd = String::from("-");
                    // every long repeat of a released four-field call: do reads span it, and with which length
                    if rel && !matches!(at4, At::Ambiguous | At::Short) {
                        if let (Some(rdir), Some(ca)) = (&set.reads, al.get(&cr.allele)) {
                            if rd.is_none() {
                                rd = Some(reads(&format!("{rdir}/{smp}")));
                            }
                            for (u, s0, e0) in long_repeats(&ca.seq) {
                                let (same, any) = span_reads(rd.as_ref().unwrap(), &ca.seq, s0, e0);
                                writeln!(reps, "{}\t{smp}\t{g}\t{hp}\t{kind}\t{}\t{}\t{}\t{}\t{}x{}\t{}\t{same}\t{any}", set.name, cr.allele, rok as u8, s0 + 1, region(ca, s0), String::from_utf8_lossy(&ca.seq[s0..s0 + u]), (e0 - s0) / u, e0 - s0).unwrap();
                            }
                        }
                    }
                    let wrong = matches!(at4, At::New) || (matches!(at4, At::Name(_)) && (!c4 || (rel && !rok)));
                    if wrong {
                        if let (Some(asm), Some(ca)) = (&set.asm, al.get(&cr.allele)) {
                            let fa = format!("{asm}/{smp}.{hp}.mhc.fa");
                            let index = ix.entry(hp.clone()).or_insert_with(|| if exists(&fa) { Some(Index::from_fasta(&fa, Opts::asm5())) } else { None });
                            if let Some(index) = index.as_ref() {
                                if rd.is_none() {
                                    rd = Some(set.reads.as_ref().map(|r| reads(&format!("{r}/{smp}"))).unwrap_or_default());
                                }
                                let (rows, c) = diagnose(&cr.allele, ca, index, &names[0], &al, &by_gene, &family(g), g, rd.as_ref().unwrap(), matches!(at4, At::New));
                                nd = rows.len().to_string();
                                cls = c;
                                for r in rows {
                                    writeln!(diffs, "{}\t{smp}\t{g}\t{hp}\t{}\t{r}", set.name, cr.allele).unwrap();
                                }
                            }
                        }
                        if cls == "-" {
                            cls = "no_assembly".into();
                        }
                        cnt.add(&format!("class_{cls}"), 1);
                    }
                    writeln!(
                        cases,
                        "{}\t{smp}\t{g}\t{hp}\t{kind}\t{d}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{cls}\t{nd}",
                        set.name,
                        names.iter().take(3).cloned().collect::<Vec<_>>().join(","),
                        cr.allele,
                        if cr.alt4.is_empty() { "-" } else { &cr.alt4 },
                        cr.safe,
                        cr.res,
                        cr.margin[2],
                        c4 as u8,
                        a4 as u8,
                        c3 as u8,
                        rel as u8,
                        rok as u8
                    )
                    .unwrap();
                }
            }
        }
    }
    std::fs::write(format!("{out}/cases.tsv"), cases).unwrap();
    std::fs::write(format!("{out}/diffs.tsv"), diffs).unwrap();
    std::fs::write(format!("{out}/repeats.tsv"), reps).unwrap();
    std::fs::write(format!("{out}/summary.tsv"), summary(&st, &sets, &genes)).unwrap();
    print!("{}", read(&format!("{out}/summary.tsv")));
}

fn summary(st: &OMap<(String, String), Counter>, sets: &[Set], genes: &[String]) -> String {
    let mut o = String::from("set\tgene\thaplotypes\ttruth_db_allele\ttruth_new\ttruth_ambiguous_or_short\tcandidate_right\tcandidate_right_pct\tcand_wrong_alt4_right\tcand_wrong_3f_right\treleased\trelease_rate_pct\treleased_right\treleased_on_new\tprecision_pct\tprecision_low_pct\tprecision_high_pct\tnew_cand_is_nearest\n");
    let mut all: OMap<String, Counter> = OMap::default();
    let mut rows: Vec<(String, String, Counter)> = vec![];
    for set in sets {
        for g in genes {
            let mut c = Counter::default();
            if let Some(x) = st.get(&(set.name.clone(), g.clone())) {
                c.update(x);
            }
            all.entry(g.clone()).update(&c);
            rows.push((set.name.clone(), g.clone(), c));
        }
    }
    for g in genes {
        rows.push(("all".into(), g.clone(), all.get(g).map(|c| { let mut x = Counter::default(); x.update(c); x }).unwrap_or_default()));
    }
    for (set, g, c) in rows {
        let name = c.get("truth_name");
        let new = c.get("truth_new");
        let rel = c.get("released");
        let rn = c.get("released_on_new");
        let rok = c.get("released_right");
        let n = rel + rn;
        let (lo, hi) = wilson(rok as u64, n as u64);
        let pct = |a: i64, b: i64| if b == 0 { "n/a".to_string() } else { format!("{:.1}", 100.0 * a as f64 / b as f64) };
        writeln!(
            o,
            "{set}\t{g}\t{}\t{name}\t{new}\t{}\t{}\t{}\t{}\t{}\t{rel}\t{}\t{rok}\t{rn}\t{}\t{}\t{}\t{}",
            c.get("haplotypes"),
            c.get("truth_ambiguous") + c.get("truth_short"),
            c.get("cand_right"),
            pct(c.get("cand_right"), name),
            c.get("cand_wrong_alt4_right"),
            c.get("cand_wrong_3f_right"),
            pct(n, name + new),
            pct(rok, n),
            if n == 0 { "n/a".into() } else { format!("{:.1}", 100.0 * lo) },
            if n == 0 { "n/a".into() } else { format!("{:.1}", 100.0 * hi) },
            c.get("new_cand_is_nearest"),
        )
        .unwrap();
    }
    o += "\nset\tgene\tcase_class\tcases\n";
    for ((set, g), c) in st.iter() {
        let mut ks: Vec<(&String, &i64)> = c.0.iter().filter(|(k, _)| k.starts_with("class_")).collect();
        ks.sort();
        for (k, v) in ks {
            writeln!(o, "{set}\t{g}\t{}\t{v}", &k[6..]).unwrap();
        }
    }
    o
}

/// differences of the candidate against the assembled haplotype, one row each, and the class of
/// the case
#[allow(clippy::too_many_arguments)]
fn diagnose(
    cand: &str,
    ca: &Allele,
    ix: &Index,
    nearest: &str,
    al: &HashMap<String, Allele>,
    by_gene: &HashMap<String, Vec<String>>,
    fam: &str,
    gene: &str,
    rd: &[Vec<u8>],
    new: bool,
) -> (Vec<String>, String) {
    let c = &ca.seq;
    let qs = std::str::from_utf8(c).unwrap();
    let Some(p) = map_primary(ix, qs, cand).into_iter().max_by_key(|p| p.qe - p.qs) else {
        return (vec![], "unaligned".into());
    };
    let mut vars = variants(&p);
    // unaligned ends of the candidate count as one difference each
    if p.qs > 0 {
        vars.insert(0, Var { pos: 0, del: p.qs, ins: vec![] });
    }
    if p.qe < c.len() {
        vars.push(Var { pos: p.qe, del: c.len() - p.qe, ins: vec![] });
    }
    // the stretch of the candidate that the nearest database allele covers
    let cover = al.get(nearest).and_then(|na| {
        let one = Index::new(vec![cand.to_string()], vec![c.clone()], Opts::asm5());
        map_primary(&one, std::str::from_utf8(&na.seq).unwrap(), nearest).into_iter().max_by_key(|p| p.te - p.ts).map(|p| (p.ts, p.te))
    });
    let same_gene: Vec<&Allele> = by_gene.get(gene).map(|v| v.iter().filter_map(|n| al.get(n)).collect()).unwrap_or_default();
    let para: Vec<&Allele> = by_gene.iter().filter(|(g, _)| g.as_str() != gene && g.trim_end_matches(|x: char| x.is_ascii_digit()) == fam).flat_map(|(_, v)| v.iter().filter_map(|n| al.get(n))).collect();
    let in_any = |set: &[&Allele], w: &[u8]| -> bool {
        let r = rc(w);
        set.par_iter().any(|a| find(&a.seq, w).is_some() || find(&a.seq, &r).is_some())
    };
    let mut rows = vec![];
    let mut classes: Vec<&str> = vec![];
    for v in &vars {
        let end = v.pos + v.del;
        let end_piece = (v.pos == 0 && v.del == p.qs && p.qs > 0) || (v.pos == p.qe && end == c.len() && p.qe < c.len());
        let rep = if v.del + v.ins.len() > 0 && !(v.del == 1 && v.ins.len() == 1) { repeat_around(c, v.pos.min(c.len() - 1), end.min(c.len())) } else { None };
        let (lo, hi) = match rep {
            Some((_, s0, e0)) => (s0.saturating_sub(FLANK), (e0 + FLANK).min(c.len())),
            None => (v.pos.saturating_sub(FLANK), (end + FLANK).min(c.len())),
        };
        let cw = c[lo..hi].to_vec();
        let hw = hap_window(c, lo, hi, &vars);
        let kind = if end_piece {
            "end"
        } else if v.del == 1 && v.ins.len() == 1 {
            "snv"
        } else if rep.is_some() {
            "indel_repeat"
        } else {
            "indel"
        };
        let covers = cover.map_or(false, |(a, b)| v.pos >= a && end <= b);
        let hap_db = !end_piece && in_any(&same_gene, &hw);
        let pc = !end_piece && in_any(&para, &cw);
        let ph = !end_piece && in_any(&para, &hw);
        let (nh, nc) = if end_piece || rd.is_empty() { (0, 0) } else { (count(rd, &hw), count(rd, &cw)) };
        let class = if end_piece {
            "end_unaligned"
        } else if !covers {
            "db_span"
        } else if new && !hap_db {
            "new_variant"
        } else if kind == "indel_repeat" {
            "repeat_length"
        } else if pc || ph {
            "paralog"
        } else if nh + nc < THIN {
            "thin"
        } else if nc > nh {
            "reads_for_candidate"
        } else {
            "reads_for_haplotype"
        };
        classes.push(class);
        let change = format!("{}>{}", if v.del <= 12 { String::from_utf8_lossy(&c[v.pos..end]).to_string() } else { format!("{}bp", v.del) }, if v.ins.len() <= 12 { String::from_utf8_lossy(&v.ins).to_string() } else { format!("{}bp", v.ins.len()) });
        rows.push(format!(
            "{}\t{}\t{kind}\t{change}\t{}\t{}\t{}\t{}\t{}\t{nh}\t{nc}\t{class}",
            v.pos + 1,
            region(ca, v.pos),
            rep.map_or("-".to_string(), |(u, s0, e0)| format!("{}x{}", String::from_utf8_lossy(&c[s0..s0 + u]), (e0 - s0) / u)),
            covers as u8,
            hap_db as u8,
            pc as u8,
            ph as u8,
        ));
    }
    // the case: new haplotype first, then the weakest reason over its differences
    let order = ["new_variant", "db_span", "end_unaligned", "repeat_length", "paralog", "thin", "reads_for_candidate", "reads_for_haplotype"];
    let cls = if vars.is_empty() {
        "no_difference".to_string()
    } else if new {
        format!("new_allele:{}", order.iter().find(|o| classes.contains(o)).unwrap_or(&"other"))
    } else {
        order.iter().find(|o| classes.contains(o)).unwrap_or(&"other").to_string()
    };
    (rows, cls)
}
