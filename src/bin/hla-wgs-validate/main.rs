//! hla-wgs-validate: the validation and helper programs of the repository (evaluation against
//! assembled haplotypes and laboratory types, truth tables, read simulation, the software report).
//! The typing program `hla-wgs` itself does not need it. Every command keeps the input files,
//! environment variables and output format of the script it replaces, so earlier result files stay
//! comparable.
use gc_panel as aln;
#[path = "../../util.rs"]
#[allow(dead_code)]
mod util;
#[path = "../../errors.rs"]
#[allow(dead_code)]
mod errors;
#[path = "../../db.rs"]
#[allow(dead_code)]
mod db;
#[path = "../../expr.rs"]
#[allow(dead_code)]
mod expr;
#[path = "../../groups.rs"]
#[allow(dead_code)]
mod groups;
#[path = "../../kirlig.rs"]
#[allow(dead_code)]
mod kirlig;
#[path = "../../runlog.rs"]
#[allow(dead_code)]
mod runlog;

mod bench;
mod calib;
mod four;
mod newal;
mod expression;
mod ligands;
mod kirligcheck;
mod common;
mod eval;
mod long;
mod misc;
mod paper;
mod pyrand;
mod sim;
mod toolcmp;
mod truth;
#[cfg(feature = "paper")]
mod typ;

const USAGE: &str = "hla-wgs-validate COMMAND ...

evaluation (run in the work folder with db/, truth/ and the result folders):
  eval23 DIR [--legacy]           per gene and 1 to 4 fields: right best candidates, released calls (call rate,
                                  precision) against every expected allele copy of the truth (T4OUT); samples
                                  from SAMPLES, default all of the truth; genes GENES=18|8|26|A,B,...;
                                  --legacy: the 2-/3-field table of 1.2.0 and earlier
  calib OUTDIR DEV=OBS.tsv HELD=OBS.tsv...  measured error rates of released calls per gene and field
                                  (observations from eval23 with HLA_OBS=FILE; first set = development)
  expression DBDIR TRUTHDIR OUTDIR SET=SAMPLES.txt:RUNDIR...  expression markers (src/expr.rs) against assembled
                                  haplotypes: allele sequence, table (leave one genome out), calls of hla-wgs
  kir-ligands-check DBDIR HLATRUTH KIRTRUTH OUTDIR SET=SAMPLES.txt:HLARUNDIR:KIRCALLDIR...  receptor-ligand pairs of
                                  kir-ligands from the calls of hla-wgs and kir-wgs against both assembly truths
  ligand-rules DBDIR PROTDIR OUTDIR  KIR ligand and HLA-B -21 rules (src/groups.rs) against the IPD-IMGT/HLA
                                  translation, the WMDA serology with the Bw4/Bw6 antigen list, and per HLA-B group
  fourfield OUTDIR SET=SAMPLES.txt:TRUTH4.tsv:CALLDIR[:READDIR[:ASMDIR]]...  four-field calls of GENES (default
                                  DRB1,DQA1): best candidate and released calls apart, haplotypes without a database
                                  allele apart, and every wrong case diagnosed against the assembly and the reads
  new-alleles DBDIR SET=SAMPLES.txt:TRUTH4.tsv...  full-length genes of the assemblies that no database allele has,
                                  by kind (first full gene of an exon-only allele, new non-coding, new coding)
  eval6 DIR [v]                   exact evaluation of the 18 genes against both haplotypes
  eval8 DIR [v]                   the same for the eight added genes (DMA ... TAP2)
  eval8-exons DIR [GENES] [v]     exon-level check of calls certain to three or more fields
  eval24 [2014|2018|any]          1000 Genomes laboratory types against hla-wgs and T1K (HLA_WORK; calls in HLA_OUT, default lab/out24)
  trio23 [DIR]                    consistency of the two GIAB trios
  long DIR SAMPLES.txt [v]        long-read results: consensus vs assembly, exact and nearest calls (HLA_LTAG)
  eval-res DIR                    certain calls right at two and three fields (depth study)
  sim-eval TRUTH.tsv ASSIGN.tsv   gene assignment of simulated read pairs
truth from assemblies:
  truth4 / truth8                 best database alleles per haplotype and gene (SAMPLES, TRUTHSRC, T4OUT, T8OUT)
  truth-exon x|y|z FA...          exon projection of the database alleles onto haplotype assemblies
  truth-table x|y|z               truth/truthX.tsv from the exon projections
  mhc-crop FA...                  MHC window of the MHC contigs (HLA-A to DPB1 +-300 kb) -> FA as .mhc.fa
  allele-vs-assembly S HAP GENE PREFIX...
  mhc-contigs OUT.fa < ASSEMBLY.fa
helpers:
  sim DBDIR OUTPREFIX [--per N] [--cov X] [--seed S] [--profile P] [--div D]
  thin-pairs IN_PREFIX FRAC OUT_PREFIX
  build-freq OUT.json EXCLUDE...
  toolcmp DIR [--exact4]          comparison with T1K, OptiType, HISAT-genotype and Kourami: raw outputs in DIR/out
                                  scored against TRUTH (default check30/truth4.tsv), first 20 of SAMPLES, G groups
                                  from NOM_G (hla_nom_g.txt of IPD-IMGT/HLA 3.66); table to stdout
  paper [--version V] [--date D] [--doi DOI] [--typ OUT.typ] [--html OUT.html]   software report (PDF, Typst) to stdout; needs --features paper
";

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let r: Vec<&str> = a.iter().map(|s| s.as_str()).collect();
    match r.first().copied() {
        Some("eval23") if r.len() >= 3 && r[2] == "--legacy" => eval::eval23(r[1]),
        Some("eval23") if r.len() >= 2 => {
            let gl = std::env::var("GENES").unwrap_or_default();
            let genes: Vec<&str> = match gl.as_str() {
                "" | "18" => eval::G18.to_vec(),
                "8" => eval::G8.to_vec(),
                "26" => eval::G18.iter().chain(eval::G8.iter()).copied().collect(),
                x => x.split(',').collect(),
            };
            bench::run(r[1], &genes)
        }
        Some("fourfield") if r.len() >= 3 => four::run(r[1], &r[2..]),
        Some("new-alleles") if r.len() >= 3 => newal::run(r[1], &r[2..]),
        Some("kir-ligands-check") if r.len() >= 6 => kirligcheck::run(r[1], r[2], r[3], r[4], &r[5..]),
        Some("ligand-rules") if r.len() >= 4 => ligands::run(r[1], r[2], r[3]),
        Some("expression") if r.len() >= 5 => expression::run(r[1], r[2], r[3], &r[4..]),
        Some("calib") if r.len() >= 4 => calib::run(r[1], &r[2..]),
        Some("eval6") if r.len() >= 2 => eval::eval6(r[1], r.len() > 2, false),
        Some("eval8") if r.len() >= 2 => eval::eval6(r[1], r.len() > 2, true),
        Some("eval8-exons") if r.len() >= 2 => eval::eval8_exons(r[1], r.get(2).copied(), r.len() > 3),
        Some("eval24") => eval::eval24(r.get(1).copied().unwrap_or("2014")),
        Some("trio23") => eval::trio23(r.get(1).copied().unwrap_or("giab23")),
        Some("long") if r.len() >= 3 => long::long(r[1], r[2], r.len() > 3),
        Some("eval-res") if r.len() >= 2 => long::eval_res(r[1]),
        Some("sim-eval") if r.len() >= 3 => eval::sim_eval(r[1], r[2]),
        Some("truth4") => truth::truth4(false),
        Some("truth8") => truth::truth4(true),
        Some("truth-exon") if r.len() >= 2 => truth::truth_exon(r[1], &r[2..]),
        Some("truth-table") if r.len() >= 2 => truth::truth_table(r[1]),
        Some("mhc-crop") => truth::mhc_crop(&r[1..]),
        Some("allele-vs-assembly") if r.len() >= 5 => truth::allele_vs_assembly(r[1], r[2], r[3], &r[4..]),
        Some("mhc-contigs") if r.len() >= 2 => misc::mhc_contigs(r[1]),
        Some("sim") if r.len() >= 3 => sim::sim(&r[1..]),
        Some("thin-pairs") if r.len() >= 4 => misc::thin_pairs(r[1], r[2], r[3]),
        Some("build-freq") if r.len() >= 2 => misc::build_freq(r[1], &r[2..]),
        Some("toolcmp") if r.len() >= 2 => toolcmp::run(&r[1..]),
        Some("paper") => paper::main(&r[1..]),
        _ => {
            eprint!("{USAGE}");
            std::process::exit(2)
        }
    }
}
