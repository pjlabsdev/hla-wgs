# Validation

All data are public. The evaluation is the Rust program `hla-wgs-validate` (`src/bin/hla-wgs-validate/`,
built with `cargo build --release` next to `hla-wgs`; `hla-wgs-validate` alone lists the commands).
It and the shell scripts expect a working directory (`HLA_WORK`, default: current directory) with
`hla-wgs` and `hla-wgs-validate` on `PATH`, samtools, and a reference built with `hla-wgs build-db` /
`build-mask` in `bdtest/`. No Python is needed; the commands were checked to give byte-identical
output to the Python scripts they replace.
The 1000 Genomes CRAMs are read remotely; only the MHC region, ALT/HLA contigs and unmapped reads
are fetched.

| folder | content |
|---|---|
| `hprc/` | truth from HPRC release 2 haplotype assemblies: `fetch_r2.sh` (assemblies, MHC contigs), `hla-wgs-validate truth-exon x|y` and `truth-table x|y` (exon truth), `truth4` (nearest full-gene allele and differences per haplotype), `extract_sr.sh` (reads from the 1000 Genomes 30x CRAM), `hla-wgs-validate eval6` (exact four-field evaluation; its table is stored as `results/*/eval6.tsv`), `eval23` (two- and three-field agreement), `run_t1k.sh` (T1K with the same reads) |
| `giab/` | GIAB trios HG002/3/4 and HG005/6/7: `run23.sh`, `hla-wgs-validate trio23` (Mendelian consistency) |
| `lab/` | 1000 Genomes laboratory typing (Gourraud et al. 2014; Abi-Rached et al. 2018): `run24.sh`, `hla-wgs-validate eval24`. The frequency prior was counted from the same laboratory data, so the samples are split in two folds (`folds.tsv`) and each sample is typed with the prior of the other fold |
| `results/dev80/` | `truth4.tsv` and `truth4diff.tsv`: truth for the 80 HPRC samples used during development |
| `results/check30/` | the same for 30 further samples (`hprc/samples_check30.txt`, run with `hprc/ho4.sh`) that were not used for the four-field rules; they had been the first held-out round of the two-field typer |
| `results/check30_v1.1/` | the same 30 samples typed again with the 1.1 development version, with a comparison to 1.0.0 |
| `results/hgsvc3_v1.1/` | 59 unseen HGSVC3 samples (assembly truth), 1.1 development version |
| `results/dev80_v1.1/` | the 80 development samples with the 1.1 development version, including the eight added genes |
| `results/heldout_vs_t1k/` | `strata.tsv`: hla-wgs and T1K against assembly truth by population and gene, 150 held-out samples of rounds 1 to 3 (round 4 added 34 samples: two fields 543/543 against 541/543, copy number 102/102 against 64/102) |
| `results/lab1000g/` | 1101 laboratory-typed 1000 Genomes samples: all calls (`calls.tar.gz`), `eval24` output for the 2018 and 2014 laboratory sets, the differences checked one by one |
| `results/long26_main/` | long-read (HiFi) calls of the 26 samples of `results/long26/` with the current development version; `hla-wgs-validate long` output (consensus against assembly, exact and nearest-allele calls) |
| `results/depth_lead4/` | certain two- and three-field calls at 30x, 15x and 10x before and after the lead-of-4 rule; `hla-wgs-validate eval-res` output |
| `results/giab/`, `results/lab/` | calls of the trio members and of the 45 laboratory-typed samples |

## Commands of hla-wgs-validate

| Command | What it does |
|---|---|
| `eval23 DIR [--legacy]` | per gene and one to four fields: best candidate right, released calls, precision and call rate against every expected allele copy (see below); `--legacy` prints the two-/three-field table of 1.2.0 and earlier |
| `fourfield OUTDIR SET=SAMPLES.txt:TRUTH4.tsv:CALLDIR[:READDIR[:ASMDIR]]...` | four-field calls of the genes in `GENES` (default DRB1,DQA1), each allele copy separately: best candidate and released call against the assembled haplotype, haplotypes without a database allele counted apart (`cases.tsv`, `summary.tsv` with 95 % Wilson interval); with `ASMDIR` every difference between candidate and haplotype by kind, region, repeat and paralog (`diffs.tsv`); with `READDIR` the reads spanning each long repeat of a released call (`repeats.tsv`) |
| `calib OUTDIR DEV=OBS.tsv HELD=OBS.tsv...` | measured error rates of released calls per gene and field from the `HLA_OBS` files of `eval23` (first set = development): `error_by_gene.tsv` (all sets pooled, 95 % Wilson interval; the program reports these with every call), `heldout_check.tsv` (development rate against the held-out sets), `lead_bins.tsv` (errors by lead); see `results/calibration` |
| `kir-ligands-check DBDIR HLATRUTH KIRTRUTH OUTDIR SET=SAMPLES.txt:HLARUNDIR:KIRCALLDIR...` | the receptor-ligand pairs of `hla-wgs kir-ligands` from the calls of hla-wgs and kir-wgs against the pairs from the assembled haplotypes of both regions (`kir-wgs-validate truth` for KIR); see `results/kir_ligands` |
| `ligand-rules DBDIR PROTDIR OUTDIR` | KIR ligand and HLA-B leader -21 rules of `src/groups.rs` against the protein translation of IPD-IMGT/HLA, the WMDA serology with the Bw4/Bw6 antigen list of hla.alleles.org, and per HLA-B allele group against Horowitz 2016; see `results/ligand_rules` |
| `expression DBDIR TRUTHDIR OUTDIR SET=SAMPLES.txt:RUNDIR...` | expression markers of `src/expr.rs` against the assembled haplotypes: state per haplotype, allele sequence against assembly, the rs2395471 table with leave-one-genome-out check, genotypes from the calls of hla-wgs, allele groups named in the papers; see `results/expression` |
| `new-alleles DBDIR SET=SAMPLES.txt:TRUTH4.tsv...` | full-length genes of the assembled haplotypes that no database allele has, by kind (new non-coding, new coding, first full gene of an exon-only allele); names only, see `results/new_alleles` |
| `eval6 DIR [v]` | exact evaluation of the 18 genes against both haplotypes |
| `eval8 DIR [v]` | the same for the eight added genes (DMA to TAP2; truth `T4OUT=truth/truth8.tsv`) |
| `eval8-exons DIR [GENES] [v]` | exon-level check of calls certain to three or more fields |
| `eval24 [2014\|2018\|any]` | 1000 Genomes laboratory types against hla-wgs and T1K |
| `trio23 [DIR]` | Mendelian consistency of the two GIAB trios |
| `long DIR SAMPLES.txt [v]` | long-read results: consensus against assembly, exact and nearest calls |
| `eval-res DIR` | certain calls right at two and three fields (depth study) |
| `sim-eval TRUTH.tsv ASSIGN.tsv` | gene assignment of simulated read pairs |
| `truth4`, `truth8` | best database alleles per haplotype and gene |
| `truth-exon c\|x\|y\|z FA...` | exon projection of the database alleles onto haplotype assemblies (`c`: the classical genes) |
| `truth-table c\|x\|y\|z` | `truth/truthX.tsv` from the exon projections |
| `mhc-crop FA...` | MHC window of the MHC contigs (HLA-A to DPB1 plus 300 kb) |
| `allele-vs-assembly S HAP GENE PREFIX...` | one allele against one assembled haplotype |
| `mhc-contigs OUT.fa < ASSEMBLY.fa` | the MHC contigs of an assembly |
| `sim DBDIR OUTPREFIX [--per N] [--cov X] [--seed S] [--profile P] [--div D]` | simulated read pairs from database alleles |
| `thin-pairs IN_PREFIX FRAC OUT_PREFIX` | a random fraction of the read pairs (depth study) |
| `build-freq OUT.json EXCLUDE...` | the two-field frequency prior from the laboratory types |
| `toolcmp DIR [--exact4]` | comparison with T1K, OptiType, HISAT-genotype and Kourami: reads the raw outputs in `DIR/out/SAMPLE/TOOL/`, turns them into two calls per gene by the rules fixed before scoring and prints the score table (`results/tool_comparison_2026_12/score_final_20.tsv`; with `--exact4` a four-field name is right only on a haplotype identical to that allele, `score_final_20_exact4.tsv`) |
| `paper [--version V] [--date D] [--doi DOI] [--typ OUT.typ] [--html OUT.html]` | the software report as PDF (Typst) on stdout and, with `--html`, the same pages as HTML; needs `--features paper` |

Environment variables:

| Variable | Meaning |
|---|---|
| `HLA_WORK` | work folder (default: current folder) |
| `HLA_DB` | database for the truth commands (default `HLA_WORK/db/hladb.json.gz`) |
| `HLA_DAT` | `hla.dat` for the exon features (default `HLA_WORK/hla.dat`) |
| `HLA_OUT` | calls for `eval24` (default `HLA_WORK/lab/out24`) |
| `HLA_LTAG` | `long`: read `DIR/SAMPLE.TAG.long.*` |
| `HLA_RESULTS` | `paper`: result folder (default `validation/results`) |
| `SAMPLES`, `TRUTHSRC`, `T4OUT`, `T8OUT` | sample list, truth sources and truth tables of the truth and evaluation commands (`eval23`: `SAMPLES` fixes the denominator; default every sample of the truth table) |
| `TRUTH`, `NOM_G` | `toolcmp`: truth table (default `results/check30/truth4.tsv`; `SAMPLES` gives the sample list, default `hprc/samples_check30.txt`, first 20) and `hla_nom_g.txt` of IPD-IMGT/HLA 3.66 for the G level (not distributed; without it the G level is not scored) |
| `GENES` | `eval23`: `18` (default), `8`, `26` or a comma list |
| `HLA_OBS` | `eval23`: write one line per judged candidate copy and field (sample, gene, fields, lead, right, released) to this file, input of `calib` |
| `DUMP` | `eval6`, `eval8`: file for one row per call |

## How the truth is defined

For each assembled haplotype the gene sequence is cut out and compared with every IPD-IMGT/HLA
allele of the gene at full genomic length. The truth is the nearest allele plus the list of
differences. A haplotype with differences carries an allele that is not in the database; a typer can
then at best name the nearest allele and report the differences. A four-field call counts as exact
only if the assembled sequence is identical to the named allele.

This definition favours shorter database entries when two alleles are equally near, which explains
single truth entries such as a null allele whose own sequence is identical to the common allele.

## Reading the per-field table (`eval23`)

The denominator is fixed before any result is read. Every sample of `SAMPLES` with a finished truth
for both haplotypes contributes one expected allele copy per haplotype that carries the gene. A copy
is evaluable at k fields when the truth names it to k fields without ambiguity; tied truth names
that differ at k fields (`ref_ambiguous`), truth names with fewer than k fields (`ref_short`) and, at
four fields, haplotypes that are no database allele (`ref_new`) are counted but not evaluable.
Calls and haplotypes are paired so that the best candidates agree on the most fields.

Per gene and number of fields k:

- `expected`: evaluable allele copies; a missing result file, a gene without a call and a missing
  copy all stay in it as no call;
- `candidate_ok`, `candidate_pct`: the best candidate (`allele`) is right to k fields;
- `released`, `released_ok`: `safe_call` names k fields or more, and is right;
- `released_extra`: released calls of a copy the truth does not have (wrong copy number);
- `released_on_new`: four-field calls released on a haplotype that is no database allele;
- `released_unjudged`: released calls whose truth is ambiguous or too short (not in the precision);
- `precision_pct` = released_ok / (released + released_extra + released_on_new), `n/a` without
  released calls; `call_rate_pct` = released / expected; `right_of_expected_pct` = released_ok /
  expected.

A second table counts per gene the expected and called copies, missing result files, samples with
a wrong copy number, genes without a call and haplotypes the assembly does not resolve. The last
block lists every missing file, copy number difference and wrong released call.

## Reading the four-field table

`hla-wgs-validate eval6` prints per gene: haplotypes, exact calls, known alleles and how many of them were called
exactly, new alleles, alleles reported as certain at four fields (`safe4`) and how many of those are
exact, and how many reported new sites are true.

The `site_*` columns compare positions only (within two bases). The `site_x_*` columns are strict:
a reported SNV is true when the haplotype carries the same base change at the same position; a
reported insertion or deletion is true when it gives the same sequence as a difference of the
haplotype (another placement in a repeat counts); a repeat length change (`rep+N`) is matched by a
difference of the same net length in that repeat (`site_x_rep_length`, kept apart). A site marked
as possibly on the other allele (`:either`) that only the other haplotype carries is counted apart
(`site_x_other_phase`). `site_x_snv`/`site_x_indel` count the differences of the haplotypes from
the called alleles and how many of them were reported exactly.
