//! paper: the software report as PDF, typeset with Typst inside the program, from the files under
//! validation/results, so that the text cannot drift from the data.
//!
//!     cargo build --release --features paper
//!     hla-wgs-validate paper [--version V] [--date D] [--doi DOI] [--typ OUT.typ] > docs/paper/hla-wgs-report.pdf
//!
//! The text lives in report/main.typ; «key» marks a value computed here. The figures are SVG drawn
//! here. Fonts: IBM Plex Mono from docs/paper/fonts, compiled in.

use crate::common::{pyfloat, read};
use serde_json::{json, Map, Value};
use std::collections::HashMap;

const INK: &str = "#141413";
const SUB: &str = "#56544C";
const LINE: &str = "#D8D5CC";
const GOLD: &str = "#a88600";
const GREY: &str = "#9A978E";
const MONO: &str = "IBM Plex Mono";
const SANS: &str = "IBM Plex Mono";

const MAIN: &str = include_str!("report/main.typ");

const TITLE: &str = "hla-wgs: HLA typing from whole-genome sequencing that states how many fields of each allele are certain";

const GENES: [&str; 18] = ["A", "B", "C", "DRB1", "DRB3", "DRB4", "DRB5", "DQA1", "DQB1", "DPA1", "DPB1", "DRA", "E", "F", "G", "H", "K", "V"];

/// a number as Python's str() prints it: whole numbers given as int literals stay ints
#[derive(Clone, Copy)]
enum N {
    I(i64),
    F(f64),
}

impl N {
    fn s(self) -> String {
        match self {
            N::I(i) => i.to_string(),
            N::F(f) => pyfloat(f),
        }
    }
}

fn f1(v: f64) -> String {
    format!("{v:.1}")
}

struct T<'a> {
    anchor: &'a str,
    fill: &'a str,
    mono: bool,
    weight: u32,
}

const T0: T = T { anchor: "start", fill: INK, mono: false, weight: 400 };

fn text(x: f64, y: f64, s: &str, size: N, t: &T) -> String {
    let style = format!("font-family:{};font-size:{}px;font-weight:{};", if t.mono { MONO } else { SANS }, size.s(), t.weight);
    format!(r#"<text x="{}" y="{}" text-anchor="{}" fill="{}" style="{style}">{}</text>"#, f1(x), f1(y), t.anchor, t.fill, esc(s))
}

fn svg(w: i64, h: i64, body: &[String]) -> String {
    format!(r#"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="100%" role="img">{}</svg>"#, body.concat())
}


/// text for SVG
fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

const REFS: &[(&str, &str)] = &[
    ("imgt", "Barker DJ, Maccari G, Georgiou X, et al. The IPD-IMGT/HLA Database. Nucleic Acids Res. 2023;51(D1):D1053–D1060."),
    ("nomen", "Marsh SGE, Albert ED, Bodmer WF, et al. Nomenclature for factors of the HLA system, 2010. Tissue Antigens. 2010;75(4):291–455."),
    ("optitype", "Szolek A, Schubert B, Mohr C, Sturm M, Feldhahn M, Kohlbacher O. OptiType: precision HLA typing from next-generation sequencing data. Bioinformatics. 2014;30(23):3310–3316."),
    ("hlahd", "Kawaguchi S, Higasa K, Shimizu M, Yamada R, Matsuda F. HLA-HD: an accurate HLA typing algorithm for next-generation sequencing data. Hum Mutat. 2017;38(7):788–797."),
    ("xhla", "Xie C, Yeo ZX, Wong M, et al. Fast and accurate HLA typing from short-read next-generation sequence data with xHLA. Proc Natl Acad Sci USA. 2017;114(30):8059–8064."),
    ("kourami", "Lee H, Kingsford C. Kourami: graph-guided assembly for novel human leukocyte antigen allele discovery. Genome Biol. 2018;19:16."),
    ("hlala", "Dilthey AT, Mentzer AJ, Carapito R, et al. HLA*LA: HLA typing from linearly projected graph alignments. Bioinformatics. 2019;35(21):4394–4396."),
    ("spechla", "Wang S, Wang M, Chen L, Li G, Zeng Y, Wang S, et al. SpecHLA enables full-resolution HLA typing from sequencing data. Cell Rep Methods. 2023;3(9):100589."),
    ("hisatgenotype", "Kim D, Paggi JM, Park C, et al. Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype. Nat Biotechnol. 2019;37:907–915."),
    ("t1k", "Song L, Bai G, Liu XS, Li B, Li H. Efficient and accurate KIR and HLA genotyping with massively parallel sequencing data. Genome Res. 2023;33(6):923–931."),
    ("hprc", "Liao WW, Asri M, Ebler J, et al. A draft human pangenome reference. Nature. 2023;617:312–324."),
    ("kgp", "Byrska-Bishop M, Evani US, Zhao X, et al. High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. Cell. 2022;185(18):3426–3440."),
    ("gourraud", "Gourraud PA, Khankhanian P, Cereb N, et al. HLA diversity in the 1000 Genomes dataset. PLoS One. 2014;9(7):e97282."),
    ("abirached", "Abi-Rached L, Gouret P, Yeh JH, et al. Immune diversity sheds light on missing variation in worldwide genetic diversity panels. PLoS One. 2018;13(10):e0206512."),
    ("giabdata", "Zook JM, Catoe D, McDaniel J, et al. Extensive sequencing of seven human genomes to characterize benchmark reference materials. Sci Data. 2016;3:160025."),
    ("hgsvc3", "Logsdon GA, Ebert P, Audano PA, et al. Complex genetic variation in nearly complete human genomes. Nature. 2025;644:430–441."),
    ("minimap2", "Li H. Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics. 2018;34(18):3094–3100."),
    ("dendrou2018", "Dendrou CA, Petersen J, Rossjohn J, Fugger L. HLA variation and disease. Nat Rev Immunol. 2018;18:325–339."),
    ("mallal2008", "Mallal S, Phillips E, Carosi G, et al. HLA-B*5701 screening for hypersensitivity to abacavir. N Engl J Med. 2008;358(6):568–579."),
    ("polysolver", "Shukla SA, Rooney MS, Rajasagi M, et al. Comprehensive analysis of cancer-associated somatic mutations in class I HLA genes. Nat Biotechnol. 2015;33(11):1152–1158."),
    ("thuesen2022", "Thuesen NH, Klausen MS, Gopalakrishnan S, Trolle T, Renaud G. Benchmarking freely available HLA typing algorithms across varying genes, coverages and typing resolutions. Front Immunol. 2022;13:987655."),
    ("claeys2023", "Claeys A, Merseburger P, Staut J, Marchal K, Van den Eynden J. Benchmark of tools for in silico prediction of MHC class I and class II genotypes from NGS data. BMC Genomics. 2023;24:247."),
    ("roberts2004", "Roberts M, Hayes W, Hunt BR, Mount SM, Yorke JA. Reducing storage requirements for biological sequence comparison. Bioinformatics. 2004;20(18):3363–3369."),
    ("wenger2019", "Wenger AM, Peluso P, Rowell WJ, et al. Accurate circular consensus long-read sequencing improves variant detection and assembly of a human genome. Nat Biotechnol. 2019;37(10):1155–1162."),
    ("gnomad", "Chen S, Francioli LC, Goodrich JK, et al. A genomic mutational constraint map using variation in 76,156 human genomes. Nature. 2024;625:92–100."),
    ("wilson", "Wilson EB. Probable inference, the law of succession, and statistical inference. J Am Stat Assoc. 1927;22(158):209–212."),
    ("petersdorf2015", "Petersdorf EW, Malkki M, O'hUigin C, et al. High HLA-DP expression and graft-versus-host disease. N Engl J Med. 2015;373(7):599–609."),
    ("kulkarni2011", "Kulkarni S, Savan R, Qi Y, et al. Differential microRNA regulation of HLA-C expression and its association with HIV control. Nature. 2011;472(7344):495–498."),
    ("vince2016", "Vince N, Li H, Ramsuran V, et al. HLA-C level is regulated by a polymorphic Oct1 binding site in the HLA-C promoter region. Am J Hum Genet. 2016;99(6):1353–1358."),
    ("horowitz2016", "Horowitz A, Djaoud Z, Nemat-Gorgani N, et al. Class I HLA haplotypes form two schools that educate NK cells in different ways. Sci Immunol. 2016;1(3):eaag1672."),
    ("gumperz1997", "Gumperz JE, Barber LD, Valiante NM, et al. Conserved and variable residues within the Bw4 motif of HLA-B make separable contributions to recognition by the NKB1 killer cell-inhibitory receptor. J Immunol. 1997;158(11):5237–5241."),
    ("pende2019", "Pende D, Falco M, Vitale M, et al. Killer Ig-like receptors (KIRs): their role in NK cell modulation and developments leading to their clinical exploitation. Front Immunol. 2019;10:1179."),
    ("parham2005", "Parham P. MHC class I molecules and KIRs in human history, health and survival. Nat Rev Immunol. 2005;5(3):201–214."),
];


fn rows(path: &str) -> Vec<HashMap<String, String>> {
    let txt = read(path);
    let lines: Vec<Vec<&str>> = txt.lines().filter(|l| !l.trim().is_empty()).map(|l| l.split('\t').collect()).collect();
    let head = &lines[0];
    lines[1..].iter().filter(|l| l.len() == head.len()).map(|l| head.iter().zip(l).map(|(a, b)| (a.to_string(), b.to_string())).collect()).collect()
}

/// rows of a TSV whose header is the first line not starting with '#'
fn trows(path: &str) -> Vec<HashMap<String, String>> {
    let txt = read(path);
    let lines: Vec<Vec<&str>> = txt.lines().filter(|l| !l.trim().is_empty() && !l.starts_with('#')).map(|l| l.split('\t').collect()).collect();
    let head = &lines[0];
    lines[1..].iter().filter(|l| l.len() == head.len()).map(|l| head.iter().zip(l).map(|(a, b)| (a.to_string(), b.to_string())).collect()).collect()
}

fn iv(r: &HashMap<String, String>, k: &str) -> i64 {
    r[k].parse().unwrap_or_else(|_| panic!("{k}: {}", r[k]))
}

fn frac(s: &str) -> (i64, i64) {
    let (a, b) = s.split_once('/').unwrap();
    (a.parse().unwrap(), b.parse().unwrap())
}

/// gene -> column -> int, as a JSON object (keeps the evaluator uniform)
fn gene_cols(path: &str) -> Value {
    let mut m = Map::new();
    let head = read(path).lines().next().unwrap().to_string();
    for r in rows(path) {
        let mut o = Map::new();
        for k in head.split('\t').filter(|k| *k != "gene") {
            o.insert(k.to_string(), json!(r[k].parse::<i64>().unwrap()));
        }
        m.insert(r["gene"].clone(), Value::Object(o));
    }
    Value::Object(m)
}

fn gi(v: &Value, g: &str, k: &str) -> i64 {
    v[g][k].as_i64().unwrap_or_else(|| panic!("missing {g} {k}"))
}

struct Data {
    s: Value,
    /// eval23 rows of the 30 held-out samples per tool (current program, T1K, SpecHLA)
    tools: HashMap<String, Vec<HashMap<String, String>>>,
    /// eval23 of the 59 HGSVC samples with and without the frequency prior
    prior: [Vec<HashMap<String, String>>; 2],
    strata: Vec<HashMap<String, String>>,
    dev6: Value,
    dev23: Value,
    un6: Value,
    un23: Value,
    one: i64,
    many: i64,
    l18: Lab,
    l14: Lab,
    long: HashMap<String, (i64, i64)>,
    depth: HashMap<String, [(i64, i64); 2]>,
    /// the results folder
    res: String,
}

/// eval24 output: samples, samples with T1K, ours, ours on the T1K subset, T1K, differing sample-gene lines
#[derive(Default)]
struct Lab {
    samples: i64,
    t1k_samples: i64,
    ours: (i64, i64),
    sub: (i64, i64),
    t1k: (i64, i64),
}

/// "[9051, 9090]" -> (9051, 9090)
fn br(s: &str) -> (i64, i64) {
    let v: Vec<i64> = s.trim_matches(|c| c == '[' || c == ']').split(',').map(|x| x.trim().parse().unwrap()).collect();
    (v[0], v[1])
}

fn lab(path: &str) -> Lab {
    let mut l = Lab::default();
    for line in read(path).lines() {
        let w: Vec<&str> = line.split_whitespace().collect();
        if line.starts_with("samples ") {
            l.samples = w[1].parse().unwrap();
            l.t1k_samples = w[4].parse().unwrap();
        } else if line.starts_with("total ours ") {
            let t = line.trim_start_matches("total ours ");
            let (a, rest) = t.split_once(" T1K subset ours ").unwrap();
            let (b, c) = rest.split_once(" T1K ").unwrap();
            l.ours = br(a);
            l.sub = br(b);
            l.t1k = br(c);
        }
    }
    l
}

/// "name ... K / N" or "name ... K" lines of `hla-wgs-validate long`
fn long(path: &str) -> HashMap<String, (i64, i64)> {
    let mut m = HashMap::new();
    for line in read(path).lines() {
        let w: Vec<&str> = line.split_whitespace().collect();
        if line.starts_with("consensus ALL") {
            m.insert("cons".into(), (w[2].parse().unwrap(), w[4].parse().unwrap()));
        } else if line.starts_with("assembly haplotypes reproduced") {
            m.insert("hap".into(), (w[4].parse().unwrap(), w[6].parse().unwrap()));
        } else if line.starts_with("exact calls ALL") {
            m.insert("exact".into(), (w[3].parse().unwrap(), w[5].parse().unwrap()));
        } else if line.starts_with("nearest-allele calls") {
            m.insert("near".into(), (w[6].parse().unwrap(), w[8].parse().unwrap()));
        }
    }
    m
}

/// eval-res lines "DIR 2:k/n 3:k/n"
fn depth(path: &str) -> HashMap<String, [(i64, i64); 2]> {
    let mut m = HashMap::new();
    for line in read(path).lines() {
        let w: Vec<&str> = line.split_whitespace().collect();
        if w.len() == 3 {
            m.insert(w[0].to_string(), [frac(&w[1][2..]), frac(&w[2][2..])]);
        }
    }
    m
}

impl Data {
    fn new(res: &str) -> Data {
        let s: Value = serde_json::from_str(&read(&format!("{res}/summary.json"))).expect("summary.json");
        let strata = rows(&format!("{res}/heldout_vs_t1k/strata.tsv"));
        let mut nd = vec![];
        for l in read(&format!("{res}/dev80/truth4.tsv")).lines() {
            let r: Vec<&str> = l.split('\t').collect();
            if r.len() >= 6 && r[2] != "_done" && !r[3].is_empty() && r[3].chars().all(|c| c.is_ascii_digit()) {
                let x: i64 = r[3].parse().unwrap();
                if x > 0 {
                    nd.push(x);
                }
            }
        }
        let tools = ["hla-wgs", "t1k", "spechla"].iter().map(|t| (t.to_string(), rows(&format!("{res}/ho30_tools/{t}.tsv")))).collect();
        let prior = [rows(&format!("{res}/hgsvc59_main/eval23_fields.tsv")), rows(&format!("{res}/hgsvc59_main/eval23_fields_noprior.tsv"))];
        Data {
            res: res.to_string(),
            tools,
            prior,
            dev6: gene_cols(&format!("{res}/dev80_main/eval6.tsv")),
            dev23: gene_cols(&format!("{res}/dev80_main/eval23.tsv")),
            un6: gene_cols(&format!("{res}/hgsvc59_main/eval6.tsv")),
            un23: gene_cols(&format!("{res}/hgsvc59_main/eval23.tsv")),
            one: nd.iter().filter(|&&x| x == 1).count() as i64,
            many: nd.iter().filter(|&&x| x >= 10).count() as i64,
            l18: lab(&format!("{res}/lab1000g/eval24_2018.txt")),
            l14: lab(&format!("{res}/lab1000g/eval24_2014.txt")),
            long: long(&format!("{res}/long26_main/long.txt")),
            depth: depth(&format!("{res}/depth_lead4/eval_res.txt")),
            s,
            strata,
        }
    }

    fn st(&self, group: &str, tool: &str, col: &str) -> (i64, i64) {
        let r = self.strata.iter().find(|r| r["group"] == group && r["tool"] == tool).unwrap_or_else(|| panic!("no stratum {group} {tool}"));
        frac(&r[col])
    }

    /// 150 samples of rounds 1 to 3 plus the 34 of round 4
    fn total(&self, tool: &str, col: &str) -> (i64, i64) {
        let (k, n) = self.st("all", tool, col);
        let r4 = &self.s["heldout_round4"][col][tool];
        (k + r4[0].as_i64().unwrap(), n + r4[1].as_i64().unwrap())
    }
}

// ------------------------------------------------------------------ data figures: shared parts
// sizes in units of a 760 wide drawing, the same as in the lpa-wgs and kir-wgs reports
const W: i64 = 760;
const S_TITLE: N = N::I(12);
const S_LAB: N = N::F(10.5);
// the smallest text of the figures: 10 of 760 units, 6.7 pt in the printed report (510 pt wide)
const S_TICK: N = N::I(10);
const S_LEG: N = N::I(10);
const PALE: &str = "#D9D6CC";
const T_HEAD: T = T { anchor: "start", fill: INK, mono: true, weight: 500 };
const T_MID: T = T { anchor: "middle", fill: INK, mono: true, weight: 400 };
const T_END: T = T { anchor: "end", fill: INK, mono: true, weight: 400 };
const T_TICK: T = T { anchor: "middle", fill: SUB, mono: true, weight: 400 };
const T_TICKE: T = T { anchor: "end", fill: SUB, mono: true, weight: 400 };
const T_SUB: T = T { anchor: "start", fill: SUB, mono: true, weight: 400 };

fn ln(x1: f64, y1: f64, x2: f64, y2: f64, c: &str, w: f64) -> String {
    format!(r#"<line x1="{x1:.1}" y1="{y1:.1}" x2="{x2:.1}" y2="{y2:.1}" stroke="{c}" stroke-width="{w}"/>"#)
}

fn bar(x: f64, y: f64, w: f64, h: f64, c: &str) -> String {
    format!(r#"<rect x="{x:.1}" y="{y:.1}" width="{:.1}" height="{:.1}" fill="{c}"/>"#, w.max(0.0), h.max(0.0))
}

/// the title of a vertical axis, read from bottom to top
fn vtext(x: f64, y: f64, s: &str) -> String {
    format!(r#"<text x="{x:.1}" y="{y:.1}" transform="rotate(-90 {x:.1} {y:.1})" text-anchor="middle" fill="{SUB}" style="font-family:{MONO};font-size:{}px;">{}</text>"#, S_LEG.s(), esc(s))
}

/// round axis values from 0 to the first one at or above top: steps of 1, 2 or 5 times a power of ten
fn ticks(top: f64) -> Vec<f64> {
    let raw = (top / 4.0).max(1e-9);
    let p = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0].iter().map(|m| m * p).find(|s| *s >= raw).unwrap();
    let n = (top / step).ceil() as usize;
    (0..=n).map(|i| i as f64 * step).collect()
}

/// one row of a box plot, drawn the same way in every figure: box 25 % to 75 %, line at the median,
/// whiskers to the furthest value within 1.5 interquartile ranges, every value as a dot
fn boxrow(b: &mut Vec<String>, x: &dyn Fn(f64) -> f64, cy: f64, v: &[f64], c: &str) {
    if v.is_empty() {
        return;
    }
    let (q1, md, q3, w0, w1) = box_stats(v);
    b.push(ln(x(w0), cy, x(w1), cy, c, 1.2));
    b.push(ln(x(w0), cy - 4.0, x(w0), cy + 4.0, c, 1.2));
    b.push(ln(x(w1), cy - 4.0, x(w1), cy + 4.0, c, 1.2));
    b.push(format!(r#"<rect x="{:.1}" y="{:.1}" width="{:.1}" height="12" fill="{c}" fill-opacity="0.35" stroke="{c}" stroke-width="1.2"/>"#, x(q1), cy - 6.0, (x(q3) - x(q1)).max(1.0)));
    for a in v {
        b.push(format!(r#"<circle cx="{:.1}" cy="{cy:.1}" r="1.6" fill="{c}"/>"#, x(*a)));
    }
    b.push(ln(x(md), cy - 6.0, x(md), cy + 6.0, INK, 1.8));
}

/// a logarithmic axis from 10^e0 to 10^e1 below a plot: line, a label at every power of ten, short
/// marks at 2 to 9 times each, grid lines up to `top`
fn logaxis(b: &mut Vec<String>, x: &dyn Fn(f64) -> f64, e0: i32, e1: i32, top: f64, bottom: f64) {
    b.push(ln(x(10f64.powi(e0)), bottom, x(10f64.powi(e1)), bottom, LINE, 1.0));
    for e in e0..=e1 {
        let xx = x(10f64.powi(e));
        b.push(ln(xx, top, xx, bottom + 4.0, LINE, 1.0));
        b.push(text(xx, bottom + 15.0, &format!("{:.0}", 10f64.powi(e)), S_TICK, &T_TICK));
        if e < e1 {
            for m in 2..10 {
                let xm = x(m as f64 * 10f64.powi(e));
                b.push(ln(xm, bottom, xm, bottom + 2.5, LINE, 1.0));
            }
        }
    }
}

fn legend(b: &mut Vec<String>, x: f64, y: f64, items: &[(&str, &str)]) -> f64 {
    let mut x = x;
    for (label, col) in items {
        b.push(bar(x, y - 8.0, 10.0, 8.0, col));
        b.push(text(x + 15.0, y, label, S_LEG, &T { mono: true, ..T0 }));
        x += 33.0 + 6.0 * label.chars().count() as f64;
    }
    x
}

// ------------------------------------------------------------------ figure 2: held-out comparison
fn fig_heldout(d: &Data) -> String {
    let mut b: Vec<String> = vec![];
    let genes = ["A", "B", "C", "DRB1", "DQA1", "DQB1", "DPA1", "DPB1"];
    let tools = [("hla-wgs", GOLD), ("T1K", GREY)];
    let errs: Vec<Vec<(i64, i64)>> = tools
        .iter()
        .map(|(t, _)| genes.iter().map(|g| frac(&d.strata.iter().find(|r| r["group"] == format!("gene {g}") && r["tool"] == *t).unwrap()["two_field"])).collect())
        .collect();
    let (y0, ph, pw) = (200.0, 150.0, 300.0);
    // A: counts
    let x0 = 52.0;
    let n_all = errs[0][0].1;
    let each = if errs.iter().flatten().all(|e| e.1 == n_all) { format!(", {n_all} alleles each") } else { String::new() };
    b.push(text(0.0, 14.0, &format!("A  Wrong two-field calls per gene{each}"), S_TITLE, &T_HEAD));
    let tk = ticks(errs.iter().flatten().map(|(k, n)| n - k).max().unwrap().max(1) as f64);
    let top = tk[tk.len() - 1];
    for v in &tk {
        let y = y0 - ph * v / top;
        b.push(ln(x0 - 4.0, y, x0 + pw, y, LINE, if *v == 0.0 { 1.0 } else { 0.6 }));
        b.push(text(x0 - 8.0, y + 3.5, &format!("{v:.0}"), S_TICK, &T_TICKE));
    }
    b.push(ln(x0, y0 - ph, x0, y0, LINE, 1.0));
    b.push(vtext(12.0, y0 - ph / 2.0, "wrong two-field calls"));
    for (i, g) in genes.iter().enumerate() {
        let gx = x0 + 5.0 + i as f64 * 37.0;
        for (j, (_, col)) in tools.iter().enumerate() {
            let e = (errs[j][i].1 - errs[j][i].0) as f64;
            let bh = ph * e / top;
            let bx = gx + j as f64 * 14.0;
            // a count of 0 shows as a short mark
            b.push(bar(bx, y0 - bh.max(1.5), 13.0, bh.max(1.5), col));
            b.push(text(bx + 6.5, y0 - bh.max(1.5) - 3.0, &format!("{e:.0}"), S_TICK, &T_MID));
        }
        b.push(text(gx + 13.5, y0 + 14.0, g, S_TICK, &T_MID));
    }
    // B: shares with their 95 % Wilson interval
    let x1 = 448.0;
    b.push(text(x1 - 52.0, 14.0, "B  DRB3/4/5 copy number correct", S_TITLE, &T_HEAD));
    for v in [0.0, 25.0, 50.0, 75.0, 100.0] {
        let y = y0 - ph * v / 100.0;
        b.push(ln(x1 - 4.0, y, x1 + pw, y, LINE, if v == 0.0 { 1.0 } else { 0.6 }));
        b.push(text(x1 - 8.0, y + 3.5, &format!("{v:.0}"), S_TICK, &T_TICKE));
    }
    b.push(ln(x1, y0 - ph, x1, y0, LINE, 1.0));
    b.push(vtext(x1 - 40.0, y0 - ph / 2.0, "correct copy numbers, %"));
    for (i, p) in ["EUR", "AFR", "EAS", "SAS", "AMR"].iter().enumerate() {
        let gx = x1 + 10.0 + i as f64 * 58.0;
        for (j, (t, col)) in tools.iter().enumerate() {
            let (k, n) = d.st(p, t, "copy_number");
            let bx = gx + j as f64 * 21.0;
            b.push(bar(bx, y0 - ph * k as f64 / n as f64, 20.0, ph * k as f64 / n as f64, col));
            let (lo, hi) = wilson(k, n);
            let (ylo, yhi) = (y0 - ph * lo, y0 - ph * hi);
            b.push(ln(bx + 10.0, ylo, bx + 10.0, yhi, INK, 1.0));
            b.push(ln(bx + 6.0, ylo, bx + 14.0, ylo, INK, 1.0));
            b.push(ln(bx + 6.0, yhi, bx + 14.0, yhi, INK, 1.0));
            b.push(text(bx + 10.0, yhi - 4.0, &format!("{:.0}", (100 * k) as f64 / n as f64), S_TICK, &T_MID));
        }
        b.push(text(gx + 20.5, y0 + 14.0, p, S_TICK, &T_MID));
        // the denominator of the share, so that a percentage is never shown without its count
        let (_, n) = d.st(p, "hla-wgs", "copy_number");
        b.push(text(gx + 20.5, y0 + 26.0, &format!("n = {n}"), S_TICK, &T_TICK));
    }
    let x = legend(&mut b, x0, y0 + 48.0, &[("hla-wgs", GOLD), ("T1K 1.0.10", GREY)]);
    b.push(text(x + 10.0, y0 + 48.0, "bar in B: 95 % interval", S_LEG, &T_SUB));
    svg(W, (y0 + 58.0) as i64, &b)
}

// ------------------------------------------------------------------ figure 3: four-field statements
fn fig_four(e6: &Value, title: &str) -> String {
    let rh = 16.0;
    let top = 28.0;
    let yb = top + rh * GENES.len() as f64 + 2.0;
    let mut b = vec![text(0.0, 14.0, title, S_TITLE, &T_HEAD)];
    let (x0, bw) = (70.0, 500.0);
    // told apart by lightness, not by red against green
    let cols = [("certain 4F, exact", GOLD), ("certain 4F, not exact", INK), ("not certain, exact", GREY), ("not certain, new or different", PALE)];
    for (i, g) in GENES.iter().enumerate() {
        let y = top + i as f64 * rh;
        let n = gi(e6, g, "n");
        let (s4e, s4, ex) = (gi(e6, g, "safe4_exact"), gi(e6, g, "safe4"), gi(e6, g, "exact"));
        let mut parts = vec![s4e, s4 - s4e, ex - s4e];
        parts.push(n - parts.iter().sum::<i64>());
        b.push(text(x0 - 8.0, y + 11.0, g, S_LAB, &T_END));
        let mut x = x0;
        for (v, (_, col)) in parts.iter().zip(cols.iter()) {
            let ww = if n != 0 { bw * *v as f64 / n as f64 } else { 0.0 };
            b.push(bar(x, y + 2.0, ww, rh - 4.0, col));
            x += ww;
        }
        b.push(text(x0 + bw + 8.0, y + 11.0, &format!("n = {n}"), S_TICK, &T_SUB));
    }
    b.push(ln(x0, top - 2.0, x0, yb, LINE, 1.0));
    b.push(ln(x0, yb, x0 + bw, yb, LINE, 1.0));
    for v in [0.0, 25.0, 50.0, 75.0, 100.0] {
        let xx = x0 + bw * v / 100.0;
        b.push(ln(xx, yb, xx, yb + 4.0, LINE, 1.0));
        b.push(text(xx, yb + 15.0, &format!("{v:.0}"), S_TICK, &T_TICK));
    }
    b.push(text(x0 + bw / 2.0, yb + 31.0, "share of the assembled copies of the gene, %", S_LEG, &T_TICK));
    legend(&mut b, x0, yb + 52.0, &cols);
    svg(W, (yb + 62.0) as i64, &b)
}

/// run time and memory of hla-wgs and T1K (validation/results/timing_main.tsv): sorted values of a
/// column (2 wall time, 3 CPU time, 4 peak memory) for one tool
fn timing_col(res: &str, tool: &str, i: usize) -> Vec<f64> {
    let raw = std::fs::read_to_string(format!("{res}/timing_main.tsv")).expect("timing_main.tsv");
    let mut v: Vec<f64> = raw.lines().skip(1).map(|l| l.split('\t').collect::<Vec<_>>()).filter(|c| c.len() >= 5 && c[0] == tool).map(|c| c[i].parse().unwrap()).collect();
    v.sort_by(|a, b| a.total_cmp(b));
    v
}

/// box plots of wall time, CPU time and peak memory of every sample; the times on a logarithmic
/// axis, because the two programs differ by a factor of ten
fn fig_time(res: &str) -> String {
    let panels = [("wall time, s", 2usize, true), ("CPU time, s", 3, true), ("peak memory, MB", 4, false)];
    let (top, ph, x0, pw) = (30.0, 66.0, 150.0, 580.0);
    let h = top + ph * panels.len() as f64 + 22.0;
    let mut b = vec![text(0.0, 14.0, "Run time and memory of every sample", S_TITLE, &T_HEAD)];
    for (pi, (lab, i, log)) in panels.iter().enumerate() {
        let y = top + ph * pi as f64;
        let (a, t) = (timing_col(res, "hla-wgs", *i), timing_col(res, "T1K", *i));
        b.push(text(x0 - 12.0, y + 12.0, lab, S_LAB, &T_END));
        b.push(text(x0 - 12.0, y + 24.0, if *log { "logarithmic axis" } else { "linear axis" }, S_TICK, &T_TICKE));
        b.push(text(x0 - 12.0, y + 36.0, &format!("n = {} samples each", a.len()), S_TICK, &T_TICKE));
        let (lo, hi) = (a.iter().chain(&t).cloned().fold(f64::MAX, f64::min), a.iter().chain(&t).cloned().fold(0.0, f64::max));
        let x: Box<dyn Fn(f64) -> f64> = if *log {
            let (e0, e1) = (lo.log10().floor() as i32, hi.log10().ceil() as i32);
            let x = move |v: f64| x0 + pw * (v.log10() - e0 as f64) / (e1 - e0) as f64;
            logaxis(&mut b, &x, e0, e1, y, y + 36.0);
            Box::new(x)
        } else {
            let tk = ticks(hi);
            let max = tk[tk.len() - 1];
            let x = move |v: f64| x0 + v / max * pw;
            b.push(ln(x0, y + 36.0, x0 + pw, y + 36.0, LINE, 1.0));
            for v in tk {
                b.push(ln(x(v), y, x(v), y + 40.0, LINE, 1.0));
                b.push(text(x(v), y + 51.0, &format!("{v:.0}"), S_TICK, &T_TICK));
            }
            Box::new(x)
        };
        boxrow(&mut b, &*x, y + 9.0, &a, GOLD);
        boxrow(&mut b, &*x, y + 27.0, &t, GREY);
    }
    let ly = h - 6.0;
    let x = legend(&mut b, x0, ly, &[("hla-wgs", GOLD), ("T1K", GREY)]);
    b.push(text(x + 10.0, ly, "box 25-75 %, line median, whiskers within 1.5 x box, dots samples", S_LEG, &T_SUB));
    svg(W, h as i64, &b)
}

// ------------------------------------------------------------------ figure 1: how hla-wgs works
/// figure 1 is 720 units wide, so its smallest text (9.5 units) is 6.7 pt in the printed report, as
/// in the other figures; a box holds 22 characters of it (0.6 em each)
const S_SMALL: N = N::F(9.5);
const BW: i64 = 132;

fn fig_workflow() -> String {
    let mut b: Vec<String> = vec![];
    let sub_t = T { anchor: "middle", fill: SUB, mono: true, weight: 400 };
    let title_t = T { anchor: "middle", fill: INK, mono: true, weight: 500 };
    let lane_t = T { anchor: "start", fill: GOLD, mono: true, weight: 500 };
    let bx = |b: &mut Vec<String>, x: i64, y: i64, title: &str, sub: &[&str], gold: bool| {
        let (bw, bh) = (BW, 50);
        let stroke = if gold { GOLD } else { LINE };
        b.push(format!(r##"<rect x="{x}" y="{y}" width="{bw}" height="{bh}" rx="4" fill="#FFFFFF" stroke="{stroke}" stroke-width="{}"/>"##, if gold { 1.4 } else { 0.9 }));
        b.push(text(x as f64 + bw as f64 / 2.0, (y + 16) as f64, title, N::I(10), &title_t));
        for (i, line) in sub.iter().enumerate() {
            b.push(text(x as f64 + bw as f64 / 2.0, (y + 30 + 11 * i as i64) as f64, line, S_SMALL, &sub_t));
        }
    };
    let arrow = |b: &mut Vec<String>, x1: i64, y1: i64, x2: i64, y2: i64| {
        b.push(format!(r#"<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{SUB}" stroke-width="0.9"/>"#));
        let (dx, dy) = ((x2 - x1).signum(), (y2 - y1).signum());
        let (px, py) = (-dy, dx);
        b.push(format!(
            r#"<path d="M{x2},{y2} L{},{} L{},{} z" fill="{SUB}"/>"#,
            x2 - 6 * dx + 3 * px,
            y2 - 6 * dy + 3 * py,
            x2 - 6 * dx - 3 * px,
            y2 - 6 * dy - 3 * py
        ));
    };
    // lane 1: once per installation
    b.push(text(8.0, 14.0, "ONCE  reference from the database release", N::F(9.5), &lane_t));
    let once: [(&str, [&str; 2]); 4] = [
        ("hla.dat", ["IPD-IMGT/HLA release,", "loaded by start file"]),
        ("build-db", ["alleles with exons,", "panel, near relatives"]),
        ("build-mask", ["21-mers repeated in", "GRCh38 outside the MHC"]),
        ("reference", ["hladb/ in the tool", "folder, never shipped"]),
    ];
    let mut x = 8;
    for (i, (t, s)) in once.iter().enumerate() {
        bx(&mut b, x, 22, t, s, i == 3);
        if i > 0 {
            arrow(&mut b, x - 11, 47, x - 1, 47);
        }
        x += 144;
    }
    // lane 2: every sample
    b.push(text(8.0, 98.0, "EVERY SAMPLE  short reads", N::F(9.5), &lane_t));
    let run: [(&str, [&str; 2]); 5] = [
        ("FASTQ, BAM, CRAM", ["CRAM, no FASTA;", "MHC, ALT, unmapped"]),
        ("own aligner", ["reads to the panel,", "pairs, mate rescue"]),
        ("candidates", ["k-mer likelihood,", "EM per gene"]),
        ("best pair", ["edit matrix, exons,", "DRB1/3/4/5 jointly"]),
        ("certainty", ["lead per field,", "realign, new sites"]),
    ];
    let mut x = 8;
    for (i, (t, s)) in run.iter().enumerate() {
        bx(&mut b, x, 106, t, s, false);
        if i > 0 {
            arrow(&mut b, x - 11, 131, x - 1, 131);
        }
        x += 144;
    }
    // the reference is what the aligner maps to (and what every later step compares with)
    b.push(format!(r#"<polyline points="506,73 506,88 218,88" fill="none" stroke="{SUB}" stroke-width="0.9"/>"#));
    arrow(&mut b, 218, 88, 218, 105);
    // output of the short-read path: the certainty step writes all result files
    b.push(text(8.0, 184.0, "OUTPUT", N::F(9.5), &lane_t));
    b.push(format!(r#"<polyline points="650,157 650,172 74,172" fill="none" stroke="{SUB}" stroke-width="0.9"/>"#));
    let out: [(&str, [&str; 2]); 4] = [
        ("PREFIX.tsv", ["safe call and", "resolution per allele"]),
        ("conf.tsv / json", ["leads, groups,", "copy number, sites"]),
        ("novel.tsv", ["every new site with", "region and effect"]),
        ("PREFIX.html", ["result page, German", "and English, DOI"]),
    ];
    let mut x = 8;
    for (t, s) in out.iter() {
        bx(&mut b, x, 190, t, s, true);
        arrow(&mut b, x + BW / 2, 172, x + BW / 2, 189);
        x += 144;
    }
    // lane 3: long reads, a path of its own from its own input to its own output
    b.push(text(8.0, 266.0, "EVERY SAMPLE  HiFi reads (hla-wgs long)", N::F(9.5), &lane_t));
    let lr: [(&str, [&str; 2]); 5] = [
        ("HiFi input", ["PacBio HiFi reads,", "FASTQ or BAM"]),
        ("haplotypes", ["reads grouped", "per gene copy"]),
        ("consensus", ["plurality vote, same-", "allele groups joined"]),
        ("name", ["nearest allele,", "exons first"]),
        ("PREFIX.long.*", ["allele sequences", "and names"]),
    ];
    let mut x = 8;
    for (i, (t, s)) in lr.iter().enumerate() {
        bx(&mut b, x, 274, t, s, i == 4);
        if i > 0 {
            arrow(&mut b, x - 11, 299, x - 1, 299);
        }
        x += 144;
    }
    b.push(text(8.0, 342.0, "Research use only. A call must be confirmed by an accredited HLA laboratory before any medical use.", S_SMALL, &T { fill: SUB, mono: true, ..T0 }));
    svg(720, 350, &b)
}

// ------------------------------------------------------------------ tables (Typst markup)
fn cell(s: &str) -> String {
    format!("[{s}]")
}

fn gene_table(e6: &Value, e23: &Value) -> String {
    let head = ["Gene", "Haplotypes", "Two fields", "Three fields", "Known exact", "New alleles", "Certain 4F", "of these exact"];
    let mut cells: Vec<String> = head.iter().map(|h| cell(&format!("*{h}*"))).collect();
    for g in GENES.iter().chain(["ALL"].iter()) {
        let name = if *g == "ALL" { "All genes".to_string() } else { format!("HLA-{g}") };
        let (r, t) = (|k| gi(e6, g, k), |k| gi(e23, g, k));
        for v in [
            name,
            r("n").to_string(),
            format!("{} / {}", t("ok2"), t("n")),
            format!("{} / {}", t("ok3"), t("n")),
            format!("{} / {}", r("known_ok"), r("known")),
            r("new").to_string(),
            r("safe4").to_string(),
            r("safe4_exact").to_string(),
        ] {
            cells.push(cell(&v));
        }
    }
    format!("table(columns: 8, align: (left, right, right, right, right, right, right, right), {})", cells.join(", "))
}

fn depth_table(d: &Data) -> String {
    let mut cells: Vec<String> = ["Depth", "Lead 6: two fields", "three fields", "Lead 4: two fields", "three fields"].iter().map(|h| cell(&format!("*{h}*"))).collect();
    for (lab, old, new) in [("30×", "newg_dr2", "newg_tg"), ("15×", "newg_l15", "newg_tg15"), ("10×", "newg_l10", "newg_tg10")] {
        let (o, n) = (d.depth[old], d.depth[new]);
        cells.push(cell(lab));
        for (k, m) in [o[0], o[1], n[0], n[1]] {
            cells.push(cell(&format!("{} / {}", thousands(k), thousands(m))));
        }
    }
    format!("table(columns: 5, align: (left, right, right, right, right), {})", cells.join(", "))
}


fn median(mut x: Vec<f64>) -> f64 {
    x.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let m = x.len();
    if m % 2 == 1 { x[m / 2] } else { (x[m / 2 - 1] + x[m / 2]) / 2.0 }
}

/// quantile p of sorted values, linear interpolation between the order statistics at (n - 1) p
fn quantile(x: &[f64], p: f64) -> f64 {
    let h = (x.len() - 1) as f64 * p;
    let (i, f) = (h.floor() as usize, h - h.floor());
    if i + 1 < x.len() { x[i] + f * (x[i + 1] - x[i]) } else { x[i] }
}

/// box plot of values: (q1, median, q3, lower whisker, upper whisker); the whiskers end at the most
/// extreme value within 1.5 interquartile ranges of the box
fn box_stats(v: &[f64]) -> (f64, f64, f64, f64, f64) {
    let mut x = v.to_vec();
    x.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let (q1, q3) = (quantile(&x, 0.25), quantile(&x, 0.75));
    let (lo, hi) = (q1 - 1.5 * (q3 - q1), q3 + 1.5 * (q3 - q1));
    let wl = x.iter().copied().find(|&a| a >= lo).unwrap();
    let wh = x.iter().rev().copied().find(|&a| a <= hi).unwrap();
    (q1, median(x), q3, wl, wh)
}

/// (tool, wall time in s, peak memory in bytes) per sample of the internal-disk block (samples 15 to
/// 20 of samples_check30.txt), in the order of the sample list; the steps of a tool are summed
fn tc_times(res: &str) -> Vec<(String, f64, f64)> {
    let samples: Vec<String> = read(&format!("{res}/../hprc/samples_check30.txt")).split_whitespace().map(String::from).collect();
    let tm = trows(&format!("{res}/tool_comparison_2026_12/times_intern.tsv"));
    let mut out = vec![];
    for tool in ["hla-wgs", "t1k", "optitype", "hisatgenotype", "kourami"] {
        for s in &samples[14..20] {
            let rs: Vec<_> = tm.iter().filter(|r| &r["sample"] == s && r["tool"] == tool && r["exit"] == "0").collect();
            if rs.is_empty() {
                continue;
            }
            let wall = rs.iter().map(|r| r["wall_s"].parse::<f64>().unwrap()).sum();
            let rss = rs.iter().map(|r| r["max_rss_bytes"].parse::<f64>().unwrap()).fold(0.0, f64::max);
            out.push((tool.to_string(), wall, rss));
        }
    }
    out
}

// ------------------------------------------------------------------ figure: wall time per sample
fn fig_runtime(res: &str) -> String {
    let tm = tc_times(res);
    let tools = [("hla-wgs", "hla-wgs"), ("t1k", "T1K 1.0.10"), ("optitype", "OptiType 1.5.0"), ("hisatgenotype", "HISAT-genotype 1.3.3"), ("kourami", "Kourami 0.9.6")];
    let mut b = vec![text(0.0, 14.0, "Wall time per sample, internal disk, 8 threads", S_TITLE, &T_HEAD)];
    let (x0, x1, top, rh) = (170.0f64, 730.0f64, 30.0f64, 30.0f64);
    let xs = |v: f64| x0 + (x1 - x0) * v.log10() / 3.0;
    let bottom = top + rh * tools.len() as f64;
    logaxis(&mut b, &xs, 0, 3, top, bottom);
    b.push(text((x0 + x1) / 2.0, bottom + 31.0, "wall time per sample, s (logarithmic axis)", S_LEG, &T_TICK));
    for (i, (tool, label)) in tools.iter().enumerate() {
        let v: Vec<f64> = tm.iter().filter(|r| r.0 == *tool).map(|r| r.1).collect();
        let c = top + rh * i as f64 + 15.0;
        b.push(text(x0 - 12.0, c - 1.0, label, S_LAB, &T_END));
        b.push(text(x0 - 12.0, c + 11.0, &format!("n = {}", v.len()), S_TICK, &T_TICKE));
        boxrow(&mut b, &xs, c, &v, if *tool == "hla-wgs" { GOLD } else { GREY });
    }
    svg(W, (bottom + 40.0) as i64, &b)
}

/// tool comparison on 20 check samples (validation/results/tool_comparison_2026_12): table and values
fn tool_comparison(res: &str, v: &mut HashMap<&'static str, String>) {
    let dir = format!("{res}/tool_comparison_2026_12");
    let sc = trows(&format!("{dir}/score_final_20_exact4.tsv"));
    // (variant, level) -> (right, scored, withheld or not judged)
    let tot = |var: &str, lev: &str| -> (i64, i64, i64) {
        sc.iter().filter(|r| r["variant"] == var && r["level"] == lev).fold((0, 0, 0), |a, r| (a.0 + iv(r, "right"), a.1 + iv(r, "scored"), a.2 + r["released_or_unjudged"].parse::<i64>().unwrap_or(0)))
    };
    // median wall time and peak memory per tool, internal disk, samples 15 to 20 of the list
    let tm = tc_times(res);
    let time = |tool: &str| -> (f64, f64, usize) {
        let (wall, rss): (Vec<f64>, Vec<f64>) = tm.iter().filter(|r| r.0 == tool).map(|r| (r.1, r.2)).unzip();
        let n = wall.len();
        (median(wall), median(rss) / 1e9, n)
    };
    let fr = |t: (i64, i64, i64)| if t.1 == 0 { "–".to_string() } else { format!("{} / {}", t.0, t.1) };
    let head = ["Program", "Two fields", "Three fields", "Four fields", "G group", "Wall time", "Peak memory"];
    let mut cells: Vec<String> = head.iter().map(|h| cell(&format!("*{h}*"))).collect();
    let (base, _, _) = time("hla-wgs");
    let rows = [
        ("hla-wgs, certain calls", "hla-wgs (nur freigegeben)", "hla-wgs"),
        ("hla-wgs, best candidate", "hla-wgs (bester Kandidat)", ""),
        ("T1K 1.0.10", "T1K", "t1k"),
        ("OptiType 1.5.0 (A, B, C)", "OptiType", "optitype"),
        ("HISAT-genotype 1.3.3", "HISAT-genotype", "hisatgenotype"),
        ("Kourami 0.9.6", "Kourami", "kourami"),
    ];
    for (label, var, tool) in rows {
        cells.push(cell(label));
        for lev in ["2", "3", "4", "G"] {
            cells.push(cell(&fr(tot(var, lev))));
        }
        if tool.is_empty() {
            cells.push(cell("same run"));
            cells.push(cell(""));
        } else {
            let (w, m, _) = time(tool);
            cells.push(cell(&format!("{w:.1} s")));
            cells.push(cell(&format!("{m:.1} GB")));
        }
    }
    v.insert("table_tools", format!("table(columns: 7, align: (left, right, right, right, right, right, right), {})", cells.join(", ")));
    let c4 = tot("hla-wgs (nur freigegeben)", "4");
    v.insert("tc_c4", format!("{} of {}", c4.0, c4.1));
    v.insert("tc_c4_ci", pct_ci(c4.0, c4.1));
    v.insert("tc_rel4", pct(c4.1, c4.1 + c4.2));
    let b4 = tot("hla-wgs (bester Kandidat)", "4");
    v.insert("tc_b4", format!("{} of {} ({})", b4.0, b4.1, pct(b4.0, b4.1)));
    let h4 = tot("HISAT-genotype", "4");
    v.insert("tc_h4", format!("{} of {} ({})", h4.0, h4.1, pct(h4.0, h4.1)));
    for (k, tool) in [("tc_x_opt", "optitype"), ("tc_x_kou", "kourami"), ("tc_x_t1k", "t1k"), ("tc_x_his", "hisatgenotype")] {
        v.insert(k, format!("{:.0}", time(tool).0 / base));
    }
    let (_, _, nb) = time("hla-wgs");
    v.insert("tc_tn", nb.to_string());
}

// ------------------------------------------------------------------ text values

fn thousands(i: i64) -> String {
    let s = i.abs().to_string();
    let mut o = String::new();
    for (k, c) in s.chars().enumerate() {
        if k > 0 && (s.len() - k) % 3 == 0 {
            o.push(',');
        }
        o.push(c);
    }
    if i < 0 { format!("-{o}") } else { o }
}

fn pct(k: i64, n: i64) -> String {
    format!("{:.1} %", 100.0 * k as f64 / n as f64)
}

/// share with its 95 % Wilson score interval, e.g. "98.9 % (95 % CI 98.2 to 99.3 %)"
fn pct_ci(k: i64, n: i64) -> String {
    let (lo, hi) = wilson(k, n);
    format!("{} (95 % CI {:.1} to {:.1} %)", pct(k, n), 100.0 * lo, 100.0 * hi)
}

fn wilson(k: i64, n: i64) -> (f64, f64) {
    let (k, n, z) = (k as f64, n as f64, 1.959964f64);
    let p = k / n;
    let c = (p + z * z / (2.0 * n)) / (1.0 + z * z / n);
    let h = z / (1.0 + z * z / n) * (p * (1.0 - p) / n + z * z / (4.0 * n * n)).sqrt();
    ((c - h).max(0.0), (c + h).min(1.0))
}

/// right and wrong released two-field calls of an eval23 table (ALL row): (right, wrong, expected)
fn two_field(rows: &[HashMap<String, String>]) -> (i64, i64, i64) {
    let r = rows.iter().find(|r| r["gene"] == "ALL" && r["fields"] == "2").expect("ALL 2 row");
    let g = |k: &str| r[k].parse::<i64>().unwrap();
    (g("released_ok"), g("released") + g("released_extra") + g("released_on_new") - g("released_ok"), g("expected"))
}

/// [@a, @b] -> [1, 2] in order of first citation; the numbered list replaces «refs»
/// The report as a manuscript for a preprint server (`paper --preprint`): the same text, figures
/// and numbers, with the head line of a preprint, an abstract instead of the summary box title,
/// and the statements a server asks for (ethics, funding, author contributions, and the use of
/// generative AI if `--ai TEXT` gives one). Every replaced place must exist, so that a change of
/// main.typ cannot silently drop a statement.
fn preprint_template(funding: &str, ai: Option<&str>) -> String {
    let swap = |t: String, old: &str, new: &str| -> String {
        assert_eq!(t.matches(old).count(), 1, "preprint: main.typ should contain once: {old}");
        t.replace(old, new)
    };
    let between = |t: &str, from: &str, to: &str| -> String {
        assert_eq!(t.matches(from).count(), 1, "preprint: main.typ should contain once: {from}");
        let i = t.find(from).unwrap() + from.len();
        let j = t[i..].find(to).unwrap_or_else(|| panic!("preprint: main.typ should contain after it: {to}")) + i;
        t[i..j].to_string()
    };
    // the head of a manuscript in place of the head of the report: title, author, abstract and keywords as plain
    // text, without boxes, colours and the highlights of the report
    let abstract_text = between(MAIN, "*Summary.* ", "\n]\n");
    let research_use = between(MAIN, "[*Research use only.* ", "]\n");
    let head_from = "#place(top + left, scope: \"parent\", float: true, clearance: 1.2em)[";
    let head_to = "#figure(placement: top, scope: \"parent\", image(\"fig1.svg\"";
    assert!(MAIN.matches(head_from).count() == 1 && MAIN.matches(head_to).count() == 1, "preprint: head of main.typ not found");
    let (i, j) = (MAIN.find(head_from).unwrap(), MAIN.find(head_to).unwrap());
    let head = format!(
        "#text(size: 17pt, weight: 700)[«title»]\n\nPeter Jungwirth\n\nPJ Labs, Austria. ORCID 0009-0001-3351-1179. Correspondence: info\\@pjlabs.dev\n\n#text(size: 9.5pt)[Preprint, not peer reviewed. Software: https://github.com/pjlabsdev/hla-wgs, version «version» of «date», DOI «doi», MIT licence.]\n\n= Abstract\n{abstract_text}\n\n*Keywords:* HLA typing, whole-genome sequencing, IPD-IMGT/HLA, four-field resolution, novel alleles, copy number, long reads\n\n*Research use only.* {research_use}\n\n"
    );
    let t = format!("{}{}{}", &MAIN[..i], head, &MAIN[j..]);
    let t = swap(t, "*Lead contact:*", "*Corresponding author:*");
    // the layout of a manuscript, as most preprints have it: one column, numbered lines, wide
    // margins (the server prints its own notice on the margin of every page)
    // US Letter, the paper size that the submission form of bioRxiv asks for
    let t = swap(t, "paper: \"a4\",\n  margin: (top: 18mm, bottom: 20mm, left: 15mm, right: 15mm),\n  columns: 2,", "paper: \"us-letter\",\n  margin: (top: 25mm, bottom: 25mm, left: 30mm, right: 25mm),\n  columns: 1,");
    // a proportional serif type at 11 pt with one and a half line spacing; program names and commands stay in IBM Plex Mono
    let t = swap(t, "#set text(font: \"IBM Plex Mono\", size: 7.8pt,", "#set par.line(numbering: \"1\", number-clearance: 10pt)\n#show figure: set par.line(numbering: none)\n#show raw: set text(font: \"IBM Plex Mono\", size: 0.82em)\n#set text(font: \"Libertinus Serif\", size: 11pt,");
    let t = swap(t, "#set par(justify: true, leading: 0.62em, spacing: 0.95em)", "#set par(justify: false, leading: 0.95em, spacing: 1.5em)");
    let t = swap(t, "text(size: 11pt, weight: 500, it.body))", "text(size: 13pt, weight: 700, it.body))");
    let t = swap(t, "text(size: 9.2pt, weight: 500, fill: rgb(\"#a88600\"), it.body))", "text(size: 11pt, weight: 700, style: \"italic\", it.body))");
    let t = swap(t, "#show strong: set text(weight: 500)", "#show strong: set text(weight: 700)");
    // figures are called "Fig. 1" in the text and under the figure, the label in bold
    let t = swap(t, "#show figure.caption: it => align(left, text(size: 7.6pt, it))", "#show figure.where(kind: image): set figure(supplement: [Fig.])\n#show figure.caption: it => align(left, par(leading: 0.6em, text(size: 9.5pt)[*#it.supplement #context it.counter.display(it.numbering).* #it.body]))");
    let t = swap(t, " Gold: certain at four fields", " Blue: certain at four fields");
    let t = swap(t, "#show table: set text(size: 7.4pt)", "#show table: set text(size: 8.6pt)");
    let t = swap(t, "text(size: 7.5pt, fill: rgb(\"#56544C\"))[#counter(page)", "text(size: 9pt)[#counter(page)");
    // the limitations as paragraphs, not as a list
    let lim = between(&t, "= Limitations of the study\n", "\n= Methods");
    assert!(lim.starts_with("- "), "preprint: the limitations should be a list");
    let t = t.replace(&lim, &lim[2..].replace("\n- ", "\n\n"));
    let t = swap(t, "= Resource availability", "= Data and code availability");
    let ai = ai.map(|x| format!("= Use of generative AI\n{x}\n\n")).unwrap_or_default();
    let statements = format!(
        "= Ethics statement\nThis study used only public sequencing data, genome assemblies and HLA types of participants of the 1000 Genomes Project, the Human Pangenome Reference Consortium, the Human Genome Structural Variation Consortium and the Genome in a Bottle Consortium, who consented to open data release. No samples were collected and no personal data were processed for this work.\n\n= Funding\n{funding}\n\n= Author contributions\nP.J. designed and wrote the software, carried out all analyses and wrote the manuscript.\n\n{ai}= Competing interests"
    );
    swap(t, "= Declaration of interests", &statements)
}

/// A figure of the report in the plain style of a manuscript: Liberation Sans in place of IBM Plex Mono,
/// blue in place of the gold of the PJ Labs reports, neutral greys. Shapes, positions and numbers stay.
fn manuscript_figure(svg: &str) -> String {
    assert!(svg.contains(MONO), "preprint: figure without the report font");
    let mut s = svg.replace(MONO, "Liberation Sans").replace("font-weight:500", "font-weight:700");
    for (old, new) in [(GOLD, "#2C5F8A"), ("#8a6d00", "#1F4567"), (SUB, "#4D4D4D"), (LINE, "#D2D2D2"), (GREY, "#8C8C8C"), (PALE, "#D6D6D6"), ("#e8e6dc", "#E6E6E6")] {
        s = s.replace(old, new);
    }
    s
}

fn cite(page: &str) -> String {
    let mut order: Vec<String> = vec![];
    let mut out = String::new();
    let mut rest = page;
    while let Some(i) = rest.find("[@") {
        let j = rest[i..].find(']').expect("unclosed citation") + i;
        out.push_str(&rest[..i]);
        let nums: Vec<String> = rest[i + 1..j]
            .split(',')
            .map(|k| {
                let k = k.trim().trim_start_matches('@').to_string();
                assert!(REFS.iter().any(|r| r.0 == k), "unknown reference {k}");
                if !order.contains(&k) {
                    order.push(k.clone());
                }
                (order.iter().position(|x| *x == k).unwrap() + 1).to_string()
            })
            .collect();
        out.push_str(&format!("[{}]", nums.join(", ")));
        rest = &rest[j + 1..];
    }
    out.push_str(rest);
    let list: Vec<String> = order.iter().map(|k| format!("+ {}", REFS.iter().find(|r| r.0 == k).unwrap().1.replace('*', "\\*"))).collect();
    out.replace("«refs»", &format!("#set text(size: 7.0pt)\n#set enum(numbering: \"1.\")\n{}", list.join("\n")))
}

fn fill(tpl: &str, v: &HashMap<&str, String>) -> String {
    let mut out = String::new();
    let mut rest = tpl;
    while let Some(i) = rest.find('«') {
        out.push_str(&rest[..i]);
        let j = rest[i..].find('»').expect("unclosed «") + i;
        let k = &rest[i + '«'.len_utf8()..j];
        if k == "refs" {
            out.push_str("«refs»");
        } else {
            out.push_str(v.get(k).unwrap_or_else(|| panic!("no value for «{k}»")));
        }
        rest = &rest[j + '»'.len_utf8()..];
    }
    out.push_str(rest);
    out
}

fn values(d: &Data, version: &str, date: &str, doi: &str) -> HashMap<&'static str, String> {
    let mut v: HashMap<&'static str, String> = HashMap::new();
    let s = &d.s;
    let n = |x: i64| thousands(x);
    v.insert("title", TITLE.into());
    v.insert("version", version.into());
    v.insert("date", date.into());
    v.insert("doi", doi.into());
    v.insert("db", s["database"].as_str().unwrap_or("").trim_start_matches("IPD-IMGT/HLA ").into());
    // held-out rounds against T1K
    let (h, t) = (d.total("hla-wgs", "two_field"), d.total("T1K", "two_field"));
    let (hc, tc) = (d.total("hla-wgs", "copy_number"), d.total("T1K", "copy_number"));
    v.insert("n_ho", (150 + s["heldout_round4"]["samples"].as_i64().unwrap()).to_string());
    v.insert("h2_ok", n(h.0));
    v.insert("h2_n", n(h.1));
    v.insert("h2_pct", pct(h.0, h.1));
    v.insert("h2_err", (h.1 - h.0).to_string());
    v.insert("h2_t1k", n(t.0));
    v.insert("h2_t1k_pct", pct(t.0, t.1));
    v.insert("h2_err_t1k", (t.1 - t.0).to_string());
    v.insert("hc_hla", hc.0.to_string());
    v.insert("hc_n", hc.1.to_string());
    v.insert("hc_t1k", tc.0.to_string());
    // 80 development samples, current version
    let a = |k| gi(&d.dev6, "ALL", k);
    let a23 = |k| gi(&d.dev23, "ALL", k);
    v.insert("a6_n", n(a("n")));
    v.insert("a6_known", n(a("known")));
    v.insert("a6_new", n(a("new")));
    v.insert("pct_new", pct(a("new"), a("n")));
    v.insert("a6_kok", n(a("known_ok")));
    v.insert("pct_kok", pct(a("known_ok"), a("known")));
    v.insert("a6_s4", n(a("safe4")));
    v.insert("a6_s4e", n(a("safe4_exact")));
    v.insert("pct_s4", pct(a("safe4_exact"), a("safe4")));
    v.insert("pct_s4_ci", pct_ci(a("safe4_exact"), a("safe4")));
    // share of new alleles by gene class
    let class = |gs: &[&str]| {
        let (k, m): (i64, i64) = gs.iter().map(|g| (gi(&d.dev6, g, "new"), gi(&d.dev6, g, "n"))).fold((0, 0), |x, y| (x.0 + y.0, x.1 + y.1));
        format!("{k} of {m} ({})", pct(k, m))
    };
    v.insert("new_c1", class(&["A", "B", "C"]));
    v.insert("new_c2", class(&["DRB1", "DQA1", "DQB1", "DPA1", "DPB1"]));
    v.insert("new_drb345", class(&["DRB3", "DRB4", "DRB5"]));
    v.insert("new_nc", class(&["DRA", "E", "F", "G"]));
    v.insert("new_ps", class(&["H", "K", "V"]));
    // current program against T1K and SpecHLA on the 30 held-out samples, eight genes, two fields
    for (t, key_ok, key_wrong) in [("hla-wgs", "c2_hla_ok", "c2_hla_wrong"), ("t1k", "c2_t1k_ok", "c2_t1k_wrong"), ("spechla", "c2_spec_ok", "c2_spec_wrong")] {
        let (ok, wrong, n) = two_field(&d.tools[t]);
        v.insert(key_ok, format!("{ok} of {n}"));
        v.insert(key_wrong, wrong.to_string());
    }
    // frequency prior on the 59 HGSVC samples
    let (p1, p0) = (two_field(&d.prior[0]), two_field(&d.prior[1]));
    v.insert("prior_with", format!("{} right and {} wrong", p1.0, p1.1));
    v.insert("prior_without", format!("{} right and {} wrong", p0.0, p0.1));
    v.insert("a6_det", n(a("site_det")));
    v.insert("a6_det_true", n(a("site_det_true")));
    v.insert("a23_ok2", n(a23("ok2")));
    v.insert("a23_ok3", n(a23("ok3")));
    v.insert("a23_n", n(a23("n")));
    v.insert("drb1_new", gi(&d.dev6, "DRB1", "new").to_string());
    v.insert("drb1_n", gi(&d.dev6, "DRB1", "n").to_string());
    v.insert("a_new", gi(&d.dev6, "A", "new").to_string());
    v.insert("c_new", gi(&d.dev6, "C", "new").to_string());
    v.insert("one_diff", d.one.to_string());
    v.insert("many_diff", d.many.to_string());
    // 59 HGSVC samples (unseen until 1.2.0)
    let u = |k| gi(&d.un6, "ALL", k);
    let u23 = |k| gi(&d.un23, "ALL", k);
    v.insert("u6_s4", n(u("safe4")));
    v.insert("u6_s4e", n(u("safe4_exact")));
    v.insert("pct_u4", pct(u("safe4_exact"), u("safe4")));
    v.insert("pct_u4_ci", pct_ci(u("safe4_exact"), u("safe4")));
    v.insert("u6_det", n(u("site_det")));
    v.insert("u6_det_true", n(u("site_det_true")));
    v.insert("u23_ok2", n(u23("ok2")));
    v.insert("u23_ok3", n(u23("ok3")));
    v.insert("u23_n", n(u23("n")));
    // laboratory typing
    let (l, l4) = (&d.l18, &d.l14);
    let lx = &s["lab1000g"];
    v.insert("l18_n_samples", n(l.samples));
    v.insert("l18_ok", n(l.ours.0));
    v.insert("l18_n", n(l.ours.1));
    v.insert("l18_pct", pct(l.ours.0, l.ours.1));
    v.insert("l18_pct_ci", pct_ci(l.ours.0, l.ours.1));
    v.insert("l18_t1k_samples", l.t1k_samples.to_string());
    v.insert("l18_sub", format!("{} of {}", l.sub.0, l.sub.1));
    v.insert("l18_t1k", format!("{} of {}", l.t1k.0, l.t1k.1));
    v.insert("l18_diff", (l.ours.1 - l.ours.0).to_string());
    v.insert("l18_ard", lx["identical_in_typed_exons"].to_string());
    v.insert("l18_real", lx["real"].to_string());
    v.insert("l14_n_samples", n(l4.samples));
    v.insert("l14_ok", n(l4.ours.0));
    v.insert("l14_n", n(l4.ours.1));
    let tr = &s["trios"];
    v.insert("tr_a3", tr["ashkenazi"]["consistent_3"].to_string());
    v.insert("tr_an", tr["ashkenazi"]["genes_present"].to_string());
    v.insert("tr_h3", tr["han"]["consistent_3"].to_string());
    v.insert("tr_hn", tr["han"]["genes_present"].to_string());
    // long reads
    let lr = |k: &str| d.long[k];
    v.insert("lr_ok", n(lr("cons").0));
    v.insert("lr_n", n(lr("cons").1));
    v.insert("lr_hap", n(lr("hap").0));
    v.insert("lr_ex_ok", lr("exact").0.to_string());
    v.insert("lr_ex_n", lr("exact").1.to_string());
    v.insert("lr_near_ok", lr("near").0.to_string());
    v.insert("lr_near_n", lr("near").1.to_string());
    // run time
    // the median of the samples, the value that the box plot of the figure shows
    let tmed = |tool: &str, i: usize| format!("{:.0}", median(timing_col(&d.res, tool, i)));
    v.insert("t_hla_wall", tmed("hla-wgs", 2));
    v.insert("t_hla_cpu", tmed("hla-wgs", 3));
    v.insert("t_t1k_wall", tmed("T1K", 2));
    v.insert("t_t1k_cpu", tmed("T1K", 3));
    v.insert("t_n", timing_col(&d.res, "hla-wgs", 2).len().to_string());
    // measured error per call (validation/results/calibration)
    let cal = trows(&format!("{}/calibration/error_by_gene.tsv", d.res));
    let calr = |g: &str, k: &str| cal.iter().find(|r| r["gene"] == g && r["fields"] == k).unwrap_or_else(|| panic!("calibration {g} {k}"));
    for k in ["2", "3", "4"] {
        let r = calr("ALL", k);
        let key: &'static str = match k { "2" => "cal2", "3" => "cal3", _ => "cal4" };
        v.insert(key, format!("{} of {}", iv(r, "wrong"), n(iv(r, "released"))));
    }
    let r4 = calr("ALL", "4");
    v.insert("cal4_ci", format!("{} %, 95 % interval {} to {} %", r4["wrong_pct"], r4["low_pct"], r4["high_pct"]));
    let ra = calr("A", "4");
    let rd = calr("DRB1", "4");
    v.insert("cal4_a", format!("{} of {}", iv(ra, "wrong"), iv(ra, "released")));
    v.insert("cal4_drb1", format!("{} of {} (at most {} %)", iv(rd, "wrong"), iv(rd, "released"), rd["high_pct"]));
    let hc = trows(&format!("{}/calibration/heldout_check.tsv", d.res));
    let hg: Vec<_> = hc.iter().filter(|r| r["gene"] != "ALL").collect();
    v.insert("cal_rows", hg.len().to_string());
    v.insert("cal_rows_ok", hg.iter().filter(|r| r["held_not_above_dev_high"] == "yes").count().to_string());
    // expression markers (validation/results/expression)
    let ex = format!("{}/expression", d.res);
    let calls = trows(&format!("{ex}/calls.tsv"));
    let (er, ew, eu): (i64, i64, i64) = calls.iter().fold((0, 0, 0), |a, r| (a.0 + iv(r, "right"), a.1 + iv(r, "wrong"), a.2 + iv(r, "unknown")));
    v.insert("ex_right", er.to_string());
    v.insert("ex_wrong", ew.to_string());
    v.insert("ex_right_all", (er + ew).to_string());
    v.insert("ex_none", eu.to_string());
    v.insert("ex_ci", { let (_, hi) = wilson(ew, er + ew); format!("{:.1} %", hi * 100.0) });
    let hp = trows(&format!("{ex}/haplotypes.tsv"));
    let nh = hp.iter().filter(|r| r["marker"] == "rs67384697").count() as i64;
    let del = hp.iter().filter(|r| r["marker"] == "rs67384697" && r["state"] == "C").count() as i64;
    v.insert("ex_haps", nh.to_string());
    v.insert("ex_del", format!("{del} of {nh} ({})", pct(del, nh)));
    let a1 = trows(&format!("{ex}/allele_sequence.tsv"));
    let a1r = |m: &str| a1.iter().filter(|r| r["marker"] == m && r["from"] == "allele sequence").map(|r| (iv(r, "right"), iv(r, "wrong"))).next().unwrap();
    v.insert("ex_seq_dp", format!("{} of {}", a1r("rs9277534").0, a1r("rs9277534").0 + a1r("rs9277534").1));
    v.insert("ex_seq_c", format!("{} of {}", a1r("rs67384697").0, a1r("rs67384697").0 + a1r("rs67384697").1));
    let tl = trows(&format!("{ex}/table_logo.tsv"));
    let tlr = |m: &str| tl.iter().find(|r| r["marker"] == m).unwrap();
    v.insert("ex_tab", format!("{} of {} haplotypes, {} wrong", iv(tlr("rs2395471"), "predicted"), iv(tlr("rs2395471"), "haplotypes"), iv(tlr("rs2395471"), "wrong")));
    v.insert("ex_tag", format!("{} of {} haplotypes, {} wrong", iv(tlr("rs9264942"), "predicted"), iv(tlr("rs9264942"), "haplotypes"), iv(tlr("rs9264942"), "wrong")));
    let li = trows(&format!("{ex}/literature.tsv"));
    let (ls, ln) = li.iter().fold((0, 0), |a, r| (a.0 + iv(r, "same_state"), a.1 + iv(r, "database_alleles_with_sequence")));
    v.insert("ex_lit", format!("{} of {}", n(ls), n(ln)));
    // ligand rules (validation/results/ligand_rules)
    let lr_ = format!("{}/ligand_rules", d.res);
    let pr = trows(&format!("{lr_}/protein.tsv"));
    let (ps, pn) = pr.iter().filter(|r| r["rule"] == "ligand").fold((0, 0), |a, r| (a.0 + iv(r, "same"), a.1 + iv(r, "alleles_compared")));
    v.insert("lg_prot", format!("{} of {}", n(ps), n(pn)));
    let ld = pr.iter().find(|r| r["rule"] == "leader_m21").unwrap();
    v.insert("lg_lead", format!("{} of {}", n(iv(ld, "same")), n(iv(ld, "alleles_compared"))));
    let se = trows(&format!("{lr_}/serology.tsv"));
    let agree = |r: &&HashMap<String, String>| r["serology_group"] == r["sequence_group"] || (r["serology_group"] == "not Bw4" && r["sequence_group"] == "none");
    let sa: i64 = se.iter().filter(agree).map(|r| iv(r, "alleles")).sum();
    let st: i64 = se.iter().map(|r| iv(r, "alleles")).sum();
    v.insert("lg_sero", format!("{} of {}", n(sa), n(st)));
    let lg = trows(&format!("{lr_}/leader_groups.tsv"));
    let mg: Vec<String> = lg.iter().filter(|r| r["majority"] == "M").map(|r| r["group"].trim_start_matches("B*").to_string()).collect();
    v.insert("lg_m21", format!("{} groups (B\\*{})", mg.len(), mg.join(", ")));
    // new full-length alleles (validation/results/new_alleles)
    let na = read(&format!("{}/new_alleles/new_alleles.tsv", d.res));
    let num = |pre: &str| -> (i64, i64) {
        let l = na.lines().find(|l| l.starts_with(pre)).unwrap_or_else(|| panic!("new_alleles {pre}"));
        let w: Vec<i64> = l.split(|c: char| !c.is_ascii_digit()).filter(|x| !x.is_empty()).map(|x| x.parse().unwrap()).collect();
        (w[0], w[1])
    };
    let (judged, novel) = num("# haplotype-genes judged");
    v.insert("na_judged", n(judged));
    v.insert("na_novel", n(novel));
    v.insert("na_first", num("# first_full_gene").1.to_string());
    // HLA-KIR pairs against both assemblies (validation/results/kir_ligands)
    let kl = trows(&format!("{}/kir_ligands/licensing.tsv", d.res));
    let lic: Vec<_> = kl.iter().filter(|r| r["what"].starts_with("inhibitory")).collect();
    let sum = |k: &str| lic.iter().map(|r| iv(r, k)).sum::<i64>();
    v.insert("kl_n", lic.iter().map(|r| iv(r, "genomes")).sum::<i64>().to_string());
    v.insert("kl_same", sum("same").to_string());
    v.insert("kl_unknown", sum("call_unknown").to_string());
    v.insert("kl_wrong", sum("wrong").to_string());
    v.insert("kl_all", (sum("same") + sum("call_unknown") + sum("wrong")).to_string());
    let bl: Vec<_> = kl.iter().filter(|r| r["what"].starts_with("HLA-B")).collect();
    let bs: i64 = bl.iter().map(|r| iv(r, "same")).sum();
    let bn: i64 = bl.iter().map(|r| iv(r, "same") + iv(r, "call_unknown") + iv(r, "wrong")).sum();
    v.insert("kl_b21", format!("{bs} of {bn}"));
    v.insert("kl_b21_open", bl.iter().map(|r| iv(r, "call_unknown")).sum::<i64>().to_string());
    tool_comparison(&d.res, &mut v);
    v.insert("table_dev", gene_table(&d.dev6, &d.dev23));
    v.insert("table_depth", depth_table(d));
    v
}

pub fn main(a: &[&str]) {
    let (mut version, mut date, mut doi, mut typ, mut html) = (env!("CARGO_PKG_VERSION").to_string(), "12 December 2026".to_string(), "10.5281/zenodo.24367469".to_string(), None, None);
    let (mut preprint, mut funding, mut ai) = (false, "This work received no external funding.".to_string(), None::<String>);
    let mut i = 0;
    while i < a.len() {
        if a[i] == "--preprint" {
            preprint = true;
            i += 1;
            continue;
        }
        let v = a.get(i + 1).map(|s| s.to_string()).unwrap_or_else(|| panic!("{} needs a value", a[i]));
        match a[i] {
            "--version" => version = v,
            "--date" => date = v,
            "--doi" => doi = v,
            "--typ" => typ = Some(v),
            "--html" => html = Some(v),
            "--funding" => funding = v,
            "--ai" => ai = Some(v),
            o => panic!("unknown option {o}"),
        }
        i += 2;
    }
    let res = std::env::var("HLA_RESULTS").unwrap_or_else(|_| format!("{}/validation/results", env!("CARGO_MANIFEST_DIR")));
    let d = Data::new(&res);
    let main = if preprint { preprint_template(&funding, ai.as_deref()) } else { MAIN.to_string() };
    let mut src = cite(&fill(&main, &values(&d, &version, &date, &doi)));
    if preprint {
        assert_eq!(src.matches("#set text(size: 7.0pt)\n#set enum").count(), 1);
        src = src.replace("#set text(size: 7.0pt)\n#set enum", "#set text(size: 10pt)\n#set par(leading: 0.6em, spacing: 0.8em)\n#set enum");
    }
    if let Some(p) = typ {
        std::fs::write(&p, &src).expect("write .typ");
    }
    let mut figs = vec![
        ("fig1.svg".to_string(), fig_workflow().into_bytes()),
        ("fig2.svg".to_string(), fig_heldout(&d).into_bytes()),
        ("fig3.svg".to_string(), fig_four(&d.dev6, "Four-field statements per gene, 80 HPRC development samples").into_bytes()),
        ("fig4.svg".to_string(), fig_four(&d.un6, "Four-field statements per gene, 59 HGSVC samples").into_bytes()),
        ("fig5.svg".to_string(), fig_time(&res).into_bytes()),
        ("fig_time.svg".to_string(), fig_runtime(&d.res).into_bytes()),
    ];
    if preprint {
        for f in figs.iter_mut() {
            f.1 = manuscript_figure(&String::from_utf8(std::mem::take(&mut f.1)).expect("figure is text")).into_bytes();
        }
    }
    let (pdf, pages) = pdf_bytes(&src, &figs, preprint);
    if let Some(p) = html {
        std::fs::write(&p, html_page(TITLE, &version, &pages, &figs)).expect("write .html");
    }
    use std::io::Write;
    std::io::stdout().write_all(&pdf).unwrap();
}

#[cfg(feature = "paper")]
fn pdf_bytes(src: &str, figs: &[(String, Vec<u8>)], serif: bool) -> (Vec<u8>, Vec<String>) {
    crate::typ::pdf(src, figs, (2026, 12, 3), serif)
}

/// IBM Plex Mono for the HTML version (Latin subset, the same files as the result page): Typst keeps
/// every figure as an SVG image with live text, and an SVG image may use only fonts it carries itself
const FONT400: &[u8] = include_bytes!("../../fonts/plex-mono-400.woff2");
const FONT500: &[u8] = include_bytes!("../../fonts/plex-mono-500.woff2");

fn b64(d: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut o = String::with_capacity(d.len() / 3 * 4 + 4);
    for c in d.chunks(3) {
        let n = (c[0] as u32) << 16 | (*c.get(1).unwrap_or(&0) as u32) << 8 | *c.get(2).unwrap_or(&0) as u32;
        for i in 0..4 {
            o.push(if i <= c.len() { A[(n >> (18 - 6 * i) & 63) as usize] as char } else { '=' });
        }
    }
    o
}

fn font_face() -> String {
    [(400, FONT400), (500, FONT500)]
        .iter()
        .map(|(w, f)| format!("@font-face{{font-family:'IBM Plex Mono';font-weight:{w};font-style:normal;src:url(data:font/woff2;base64,{}) format('woff2')}}", b64(f)))
        .collect()
}

/// the HTML version: the same pages as the PDF, one SVG per page, so that both show the same text;
/// every figure gets the fonts inside its own SVG, the page text is drawn as outlines by Typst
fn html_page(title: &str, version: &str, pages: &[String], figs: &[(String, Vec<u8>)]) -> String {
    let ff = font_face();
    let mut h = format!(
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n<title>{title}</title>\n<meta name=\"description\" content=\"hla-wgs software report, version {version}. Peter Jungwirth, PJ Labs.\">\n<style>{ff}body{{margin:0;background:#e8e6dc;font-family:'IBM Plex Mono',monospace}}header{{max-width:860px;margin:0 auto;padding:16px;font-size:13px;color:#141413}}header a{{color:#8a6d00}}.page{{max-width:860px;margin:0 auto 24px;background:#fff;box-shadow:0 1px 4px rgba(0,0,0,.2)}}.page svg{{display:block;width:100%;height:auto}}@media print{{header{{display:none}}.page{{box-shadow:none;margin:0;break-after:page}}}}</style>\n</head>\n<body>\n<header>{title} · version {version} · <a href=\"hla-wgs-report.pdf\">PDF</a></header>\n"
    );
    // the figures as Typst embedded them, and the same figures with the fonts
    let swap: Vec<(String, String)> = figs
        .iter()
        .map(|(n, f)| {
            let s = String::from_utf8(f.clone()).expect("figure is UTF-8");
            let i = s.find('>').unwrap_or_else(|| panic!("{n}: no <svg> tag")) + 1;
            (b64(f), b64(format!("{}<style>{ff}</style>{}", &s[..i], &s[i..]).as_bytes()))
        })
        .collect();
    let mut seen = vec![false; swap.len()];
    for p in pages {
        // drop the XML declaration of each page; the SVG goes inline
        let mut p = p.find("<svg").map_or(p.as_str(), |i| &p[i..]).to_string();
        for (k, (a, b)) in swap.iter().enumerate() {
            if p.contains(a.as_str()) {
                p = p.replace(a.as_str(), b);
                seen[k] = true;
            }
        }
        h.push_str("<div class=\"page\">");
        h.push_str(&p);
        h.push_str("</div>\n");
    }
    for (k, s) in seen.iter().enumerate() {
        assert!(*s, "{} not found in the pages of the HTML version", figs[k].0);
    }
    h.push_str("</body>\n</html>\n");
    h
}

#[cfg(not(feature = "paper"))]
fn pdf_bytes(_: &str, _: &[(String, Vec<u8>)], _: bool) -> (Vec<u8>, Vec<String>) {
    eprintln!("the report needs the Typst feature: cargo build --release --features paper");
    std::process::exit(2)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn box_stats_quartiles_and_whiskers() {
        // OptiType, internal disk: the 37.04 s run lies beyond 1.5 interquartile ranges
        let (q1, md, q3, wl, wh) = box_stats(&[37.04, 18.02, 19.85, 22.98, 24.80, 19.67]);
        assert!((q1 - 19.715).abs() < 1e-9 && (q3 - 24.345).abs() < 1e-9);
        assert!((md - 21.415).abs() < 1e-9);
        assert_eq!((wl, wh), (18.02, 24.80));
    }

    #[test]
    fn runtime_medians_match_the_table() {
        let res = format!("{}/validation/results", env!("CARGO_MANIFEST_DIR"));
        let tm = tc_times(&res);
        for (tool, want) in [("hla-wgs", "5.7"), ("t1k", "103.6"), ("optitype", "21.4"), ("hisatgenotype", "489.9"), ("kourami", "26.8")] {
            let v: Vec<f64> = tm.iter().filter(|r| r.0 == tool).map(|r| r.1).collect();
            assert_eq!(v.len(), 6, "{tool}");
            assert_eq!(format!("{:.1}", box_stats(&v).1), want, "{tool}");
        }
    }
}
