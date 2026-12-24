# hla-wgs

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24367469.svg)](https://doi.org/10.5281/zenodo.24367469)

**HLA typing from short-read whole-genome sequencing, with a statement of what is certain for
every allele.** One Rust program, no external aligner or interpreter at run time. It types 18 genes
(A, B, C, DRB1, DRB3, DRB4, DRB5, DQA1, DQB1, DPA1, DPB1, DRA, E, F, G, H, K, V) from FASTQ, BAM or
CRAM, reports copy number for DRB3/4/5, H and K, and lists the positions at which the reads differ
from the named allele, so that a new allele is flagged instead of silently reported under the name
of its nearest neighbour.

> **Research use only (RUO).** Results must not be used for transplantation, pharmacogenetic or any
> other medical decision without confirmation by an accredited HLA laboratory.

Current release: 1.4.0 (12 December 2026). Software report:
[`docs/paper/hla-wgs-report.pdf`](docs/paper/hla-wgs-report.pdf) (also as
[HTML](docs/paper/hla-wgs-report.html)). Research page with the report as
full text (German and English): [pjlabs.dev/forschung/hla-wgs](https://pjlabs.dev/forschung/hla-wgs).
What changed since the release is in the section "Unreleased" of [CHANGELOG.md](CHANGELOG.md).

## Quickstart

```bash
# macOS or Linux: installs to ~/hla-wgs and starts at once (Windows: see "Download and start")
curl -fsSL https://github.com/pjlabsdev/hla-wgs/releases/latest/download/install.sh | bash
# drag a BAM, CRAM or FASTQ (R1) into the window and press Enter; the result page opens
```

The first start builds the HLA reference from IPD-IMGT/HLA once (a few minutes). After that, the
same thing from the command line:

```bash
~/hla-wgs/hla-wgs ~/hla-wgs/ref/hladb sample.bam out/sample 4   # whole-genome BAM or CRAM: about 20 s
open out/sample.html                                           # Linux: xdg-open
```

## Why this is different

- **It says what is certain.** Every allele comes with the number of fields that the reads really
  support, and with the positions where the reads differ from the named allele. In 80
  haplotype-resolved genomes, 422 of 2,489 gene copies carry an allele that is not in the database
  at full length; other typers print the nearest name for them without a warning.
- **Most exact of five typers** on 20 held-out HPRC genomes with assembly truth: two fields
  320 / 320 (T1K 319 / 320, HISAT-genotype 312 / 320); four fields identical to the assembled
  allele 254 / 258, where the others give no four fields or 112 / 179.
- **Fast and small:** median 5.7 s per sample against 103.6 s for T1K on the same reads; 20 s from a
  whole-genome BAM, 16 s from CRAM.
- **Every call has a measured error** (169 genomes with assembly truth), 18 genes including DRA, E,
  F, G, H, K and V, copy number of DRB3/4/5, H and K.
- **One program, nothing else to install:** Rust, no aligner, no Python; macOS, Linux and Windows;
  FASTQ, BAM and CRAM on GRCh38 or GRCh37; MCP server for agents (`hla-wgs mcp`).

All numbers come from `validation/results` and are explained in the tables below.

## What is certain: three statements per allele

Most typers print one four-field name per haplotype. In 80 haplotype-resolved HPRC genomes, 17 % of
all gene copies (422 of 2,489) carry an allele that is not in IPD-IMGT/HLA 3.66 at full gene length,
so a four-field name is frequently only the nearest database entry. hla-wgs therefore reports three
things per allele:

1. `allele`: the best-matching database allele.
2. `safe_call` and `resolution`: the name cut to the number of fields that the reads actually
   support (1 to 4). A call is cut when a competing allele is close, when reads consistently differ
   from the named allele, or when part of the allele is not covered.
3. `new_sites`: the positions and changes that the reads show against the named allele. If the
   named allele plus these changes equals another database allele, the call is renamed to it.

Since 1.3.0 every released call also carries its measured error (`measured_error`): how often calls
of the same gene, released to the same number of fields, were wrong in 169 genomes with assembly
truth, with a 95 % Wilson interval. The result also gives the expression markers of HLA-C and
HLA-DPB1 per allele and the leader residue -21 of HLA-B, and `hla-wgs kir-ligands` joins it with a
[kir-wgs](https://github.com/pjlabsdev/kir-wgs) result of the same genome into the HLA-KIR
receptor-ligand pairs.

## Comparison with T1K

Measured on the same extracted reads of 1000 Genomes 30x samples whose HPRC release 2 assemblies
give the truth. Each hla-wgs version was frozen before the samples of its round were looked at
(184 samples in four rounds). T1K was run with its default settings and the same IPD-IMGT/HLA
release.

| | hla-wgs | T1K 1.0.10 |
|---|---|---|
| Two-field accuracy, A, B, C, DRB1, DQA1, DQB1, DPA1, DPB1, 184 held-out samples | 2,937 / 2,941 (99.86 %) | 2,921 / 2,941 (99.32 %) |
| DRB3/4/5 copy number (0, 1 or 2), same samples | 551 / 552 | 348 / 552 |
| Wall time, 4 threads, extracted MHC reads of a 30x genome, median of 8 samples | 17 s | 194 s |
| Peak memory, same runs | 1.2 GB | 3.5 GB |
| Wall time from a whole-genome BAM / CRAM / FASTQ (Apple M5, 4 threads) | 20 s / 16 s / 10 to 13 min | not measured |
| Per-allele certainty | resolution 1 to 4 with margin and nearest alternative | quality score |
| New alleles | positions and changes listed, call cut accordingly | variants of the allele in a VCF |
| Genes | 18 incl. DRA, E, F, G, H, K, V | all genes of the chosen reference |
| Other gene families | HLA only | also KIR |
| RNA-seq | no | yes |

The held-out rounds were run with the prototype of the same algorithm (Python driver with the Rust
kernel, versions 8 to 16); the 1.0.0 program reproduces them. T1K does more than this table shows
(KIR, RNA-seq, single cell); the comparison covers only HLA from WGS.

Run times, call rates and precision per gene and field, with the commands and the origin of every
number, are in [`validation/results/short_read_2026_11`](validation/results/short_read_2026_11/README.md).
The earlier figures of about 40 s and 150 s came from the prototype before 1.0.0 and are explained there.

## Comparison with four other programs

20 held-out HPRC samples, eight classical genes, the same extracted reads and assembly truth, one
computer (release 1.3.0; raw output, protocol and scripts in
[`validation/results/tool_comparison_2026_12`](validation/results/tool_comparison_2026_12/README.md)).

| | hla-wgs | T1K 1.0.10 | HISAT-genotype 1.3.3 | Kourami 0.9.6 | OptiType 1.5.0 |
|---|---|---|---|---|---|
| Two fields right | **320 / 320** | 319 / 320 | 312 / 320 | 221 / 240 | 117 / 120 (class I only) |
| Four fields identical to the assembled allele | **254 / 258** (calls reported as certain) | no four fields | 112 / 179 | no four fields | no four fields |
| Median wall time per sample | **5.7 s** | 103.6 s | 489.9 s | 26.8 s | 21.4 s |

The 4 wrong four-field calls of hla-wgs lie on haplotypes that differ from every database allele.

## Validation in short

All scripts and result tables are in [`validation/`](validation/).

| Test | Result |
|---|---|
| 80 HPRC samples, truth from both assembled haplotypes, 18 genes | two fields 2,486 / 2,489, three fields 2,482 / 2,489 |
| Same samples, alleles reported as certain at four fields | 1,569 of 1,591 exactly equal to the assembled gene sequence (98.6 %) |
| 30 further HPRC samples not used for the four-field rules | 607 of 621 certain four-field alleles exact (97.7 %) |
| Same samples, copy number of DRB3/4/5, H and K | all correct |
| 45 further 1000 Genomes samples with laboratory typing (A, B, C, DRB1, DQB1) | 438 / 450 at two fields; of 12 differences 5 are resolution limits of the laboratory method, 3 are probable laboratory errors (B\*27:05 against 27:03), 4 are open |
| GIAB trios (Ashkenazi, Han Chinese), 60x to 100x | no Mendelian conflict at two or three fields in any gene; none at four fields among calls reported as certain |

With version 1.3.0 (tables in `validation/results/calibration`, `ho30_tools`, `expression`, `kir_ligands`, `new_alleles`):

| Test | Result |
|---|---|
| Measured error of released calls, 169 genomes with assembly truth (80 HPRC, 30 held-out HPRC, 59 HGSVC3) | wrong at two fields 1 of 4,980, three fields 9 of 4,719, four fields 40 of 3,841 (1.04 %); four fields per gene from 0 of 317 (HLA-A) to 8 of 53 (DRB1) |
| 30 held-out HPRC samples, eight classical genes, two fields, against T1K 1.0.10 and SpecHLA 1.0.12 | hla-wgs 476 / 476 right and 0 wrong, T1K 473 and 3, SpecHLA 451 and 25 |
| Expression markers of HLA-C and HLA-DPB1 (rs9277534, rs67384697, rs2395471), 338 assembled haplotypes | 482 genotypes from the calls, 0 wrong |
| Haplotype genes that no database allele matches at full length, 169 genomes | 824 of 5,262: 150 distinct new non-coding variants of known alleles (538 haplotypes), 21 with new coding sequences (284), 2 first full genes of alleles known from their exons |

With version 1.2.0, computed again with the 1.3.0 program (tables in `validation/results/dev80_main`, `hgsvc59_main`, `depth_lead4`, `lab1000g`, `long26_main`):

| Test | Result |
|---|---|
| 80 HPRC samples, 18 genes | two fields 2,486 / 2,489, three fields 2,482 / 2,489; certain at four fields 1,806, of these 1,787 exact (98.9 %); 1,618 of 1,701 reported new sites true |
| 59 HGSVC3 samples, unseen until 1.2.0 and used to find errors since, assembly truth, 18 genes | two fields 1,833 / 1,833, three fields 1,830 / 1,833; certain at four fields 1,353, of these 1,339 exact (99.0 %); 885 of 973 reported new sites true |
| Eight added genes (DMA, DMB, DOA, DOB, MICA, MICB, TAP1, TAP2), 80 HPRC samples | calls certain to three fields or more with every exon equal to the assembly: 988 / 999; fourth field DMA 153 / 153, DOA 112 / 115, DOB 134 / 136, TAP1 40 / 41; DMB and TAP2 are reported to three fields at most, MICA and MICB do not reach four |
| Same 80 samples thinned to 20x, 15x, 10x | two fields 2,485 / 2,481 / 2,476 of 2,489; certain at four fields 1,660 / 1,539 / 1,082, of these exact 98.8 / 98.6 / 97.9 % (`validation/results/depth`) |
| Same 80 samples at 30x, 15x, 10x, calls certain to two / three fields | right 2,353 / 2,262, 2,306 / 2,206, 2,218 / 2,073; wrong 6 / 17, 4 / 16, 4 / 15 (`validation/results/depth_lead4`) |
| 967 laboratory-typed 1000 Genomes samples (2018 typing, A, B, C, DQB1, DRB1; 1,101 samples were typed in all) | 9,051 / 9,090 at the typed resolution; of the differences 23 are identical in the typed exons, 13 real; on the 776 alleles also typed by T1K 774 against 764 (`validation/results/lab1000g`) |
| PacBio HiFi, 26 HPRC samples (`hla-wgs long`) | consensus equal to the assembled haplotype 1,434 / 1,519; exact four-field calls 607 / 609; nearest-allele calls right at two fields 129 / 131 (`validation/results/long26_main`) |
| Second assembly truth (Lai et al. 2024), 40 shared samples, 11 genes | two fields equal in 489 / 492 allele calls of the two truths; no difference traced to an error of ours (`validation/results/lai2024`) |

The rest of this section belongs to release 1.0.0 (first table). The 22 certain four-field calls that are not exact: 9 differ only in the length of a homopolymer or
short tandem repeat, 4 are phase swaps at the 3' end of HLA-B that short reads cannot resolve, 9
are single missed variants in other genes.

The 80 HPRC samples were used to develop the four-field logic. On 30 further HPRC samples that played
no part in developing these rules (they had been the first held-out round of the two-field typer),
607 of 621 alleles reported as certain at four fields were exact (97.7 %), two fields 935 / 935 and
three fields 934 / 935. The HGSVC3 row above was the test on genomes unseen until version 1.2.0
([`validation/results/hgsvc59_main/`](validation/results/hgsvc59_main/)); the frequency table may
include laboratory types of some of these samples.

The full report is in [`docs/paper/hla-wgs-report.pdf`](docs/paper/hla-wgs-report.pdf) and, page for page the same, in [`docs/paper/hla-wgs-report.html`](docs/paper/hla-wgs-report.html).

## Manual

One page per command, file format, switch and procedure: [`docs/manual`](docs/manual/README.md).

## Download and start

Ready-to-run packages are attached to every [release](https://github.com/pjlabsdev/hla-wgs/releases/latest):

| System | Package | Start |
|---|---|---|
| macOS 11+ (Apple silicon and Intel) | [hla-wgs-macos.zip](https://github.com/pjlabsdev/hla-wgs/releases/latest/download/hla-wgs-macos.zip) | double-click `hla-wgs-start.command` |
| Windows 10/11, 64 bit | [hla-wgs-windows-x86_64.zip](https://github.com/pjlabsdev/hla-wgs/releases/latest/download/hla-wgs-windows-x86_64.zip) | double-click `hla-wgs-start.bat` |
| Linux x86_64 (glibc 2.35+) | [hla-wgs-linux-x86_64.zip](https://github.com/pjlabsdev/hla-wgs/releases/latest/download/hla-wgs-linux-x86_64.zip) | `./hla-wgs-start.sh` in a terminal |

**macOS and Linux, one line in Terminal** (installs to `~/hla-wgs`, starts at once, and macOS shows no
warning because nothing was downloaded by the browser):

```bash
curl -fsSL https://github.com/pjlabsdev/hla-wgs/releases/latest/download/install.sh | bash
```

Without curl (some fresh Linux installations): `wget -qO- https://github.com/pjlabsdev/hla-wgs/releases/latest/download/install.sh | bash`.
Nothing else needs to be installed: no Python, no compiler, no `unzip` (each package is also
attached as `.tar.gz`). Linux needs glibc 2.35 or later (Ubuntu 22.04, Debian 12, Fedora 36 and newer).

Or take one of these packages, not the "Source code" ZIP that GitHub adds to every release (it holds
no program; started from there, the start file offers to download the program). Unpack the ZIP, start the start file and drag the input file (FASTQ R1, BAM or CRAM) into the
window. The first start downloads IPD-IMGT/HLA and builds the reference next to the start file
(once, a few minutes). At every start it checks for a newer release and offers the update
(`HLA_WGS_NO_UPDATE=1` switches this off). The start files and the result page speak English, or
German on a German system (`HLA_WGS_LANG=de|en`). On macOS the first start is refused because the
package is not notarized: open System Settings → Privacy & Security, click "Open Anyway" at the
bottom and confirm with your password (once; on macOS 14 and older right-click → Open also works).

**Deutsch:** Am einfachsten auf macOS und Linux: die Zeile oben ins Terminal kopieren. Sie installiert
nach `~/hla-wgs`, startet sofort, und macOS zeigt keine Warnung. Sonst: Fertige Pakete für macOS, Windows
und Linux hängen an jedem Release (Tabelle oben).
Bitte eines dieser Pakete nehmen, nicht das „Source code“-ZIP, das GitHub an jedes Release hängt
(es enthält kein Programm; von dort gestartet bietet die Startdatei an, es zu laden). ZIP entpacken, Startdatei doppelklicken (Linux: `./hla-wgs-start.sh`) und die Eingabedatei (FASTQ R1,
BAM oder CRAM) ins Fenster ziehen. Der erste Start lädt IPD-IMGT/HLA und baut die Referenz neben der
Startdatei (einmalig, einige Minuten). Bei jedem Start prüft die Startdatei, ob es eine neuere
Version gibt, und bietet das Update an (`HLA_WGS_NO_UPDATE=1` schaltet das ab). Startdatei und
Ergebnisseite sind auf einem deutschen System deutsch (`HLA_WGS_LANG=de|en`). Auf dem Mac lehnt macOS den ersten Start ab: Systemeinstellungen → Datenschutz & Sicherheit →
ganz unten „Trotzdem öffnen“ und einmal mit dem Passwort bestätigen. Die Anleitung liegt
als `README.txt` auf Englisch und Deutsch im Paket.

## Build from source

```bash
git clone https://github.com/pjlabsdev/hla-wgs && cd hla-wgs
cargo build --release          # Rust 1.85 or newer; nothing else (no C compiler, no other tools)
./target/release/hla-wgs --version
```

Runs on Linux, macOS and Windows (x86-64 and ARM).

## Start file

`start/hla-wgs-start.command` is a double-clickable start file (on macOS it opens in Terminal; on
Linux run it with `bash`; on Windows use `start/hla-wgs-start.bat`, which runs
`start/hla-wgs-start.ps1` in PowerShell). It asks for the input; drag the BAM, CRAM or FASTQ file into the window,
which inserts its path, or type the path, then press Enter. If the reference is missing it sets it up
once in `ref/` next to the start file (download of hla.dat 3.66, `build-db`, the WMDA G/P files and
the repeat mask `data/panel_mask_3.66_v3.bed`; `HLA_WGS_DB` points to another one), then runs
hla-wgs into `~/Downloads/hla-wgs-<sample>` (a new folder if one with results exists) and shows the
result table with an animated progress display, and opens the result page `PREFIX.html`. For PacBio HiFi reads start it with `--long` (or `HLA_WGS_LONG=1`). It looks for the `hla-wgs` program next to itself, in `../target/release` or in PATH.

Another IPD-IMGT/HLA release in one step: start it with `HLA_WGS_RELEASE=3.67` (any release
number). It then builds `ref/hladb_3.67` beside the 3.66 reference and carries the repeat mask over
from it; the 3.66 reference is set up first if it is missing. Validation used release 3.66; the
result page and the JSON name the release of the database that was used.

## Build the reference once

The IPD-IMGT/HLA database is licensed CC BY-ND and is **not** part of this repository. Download
`hla.dat` yourself and build the reference locally:

```bash
curl -LO https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/hla.dat.zip && unzip hla.dat.zip
hla-wgs build-db hla.dat data/freq_1000g_2field.json hladb          # about 4 minutes
hla-wgs build-mask hladb GRCh38.fa                                   # about 1 minute
```

`build-db` writes `hladb/hladb.json.gz` and `hladb/panel.fa`. `build-mask` marks the parts of the
panel that also occur outside the MHC in the genome (repeats), so that reads from elsewhere are not
counted; it writes `hladb/panel.fa.mask.bed`. The genome is assumed to be GRCh38; for another
assembly pass a BED file with the MHC region to exclude as third argument. Validation used
IPD-IMGT/HLA release 3.66.

A database of another release does not need the genome again:
`hla-wgs build-mask hladb_new --from hladb` carries the mask over. Alleles with unchanged sequence
keep their intervals; for new or changed alleles, the positions whose 21-mers lie inside masked
intervals of the older panel are marked and joined by the same rules.

Optional: copy `wmda/hla_nom_g.txt` and `wmda/hla_nom_p.txt` of the same release into `hladb/` to get
G and P groups in the JSON output, and `wmda/rel_dna_ser.txt` with `wmda/rel_ser_ser.txt` for the
serological antigens (the start file fetches all four).

`hla-wgs html PREFIX.json` writes the result page again from the JSON, for example after an update.

`data/freq_1000g_2field.json` holds two-field allele frequencies of A, B, C, DRB1 and DQB1 counted
from the public 1000 Genomes laboratory typing (`hla-wgs-validate build-freq`). They serve as a weak prior
between otherwise equal candidates.

## Run

```bash
# paired FASTQ (whole genome, or reads extracted from the MHC plus unmapped reads)
hla-wgs hladb sample_R1.fq.gz sample_R2.fq.gz out/sample 4

# BAM or CRAM, coordinate-sorted and indexed, GRCh38 or GRCh37
hla-wgs hladb sample.bam out/sample 4
hla-wgs hladb sample.cram out/sample 4   # GRCh38/GRCh37 built in; other reference: add REF.fa
```

From BAM/CRAM the program reads the MHC region (GRCh38 chr6:28,510,120-33,480,577 or GRCh37
6:28,477,797-33,448,354), all ALT and HLA contigs, and the unmapped reads; in a GRCh38 file without ALT
contigs also the [places on decoy contigs and other chromosomes](docs/manual/places.md) where
aligners put HLA reads. The last argument is the number of threads.

### Long reads (experimental, since 1.1)

```bash
hla-wgs long hladb sample.hifi.bam out/sample 4      # indexed BAM: the MHC region is read
hla-wgs long hladb mhc_reads.fastq.gz out/sample 4
```

For PacBio HiFi reads. A read of 10 to 25 kb usually holds a whole gene, so the sequence of each
haplotype is built from the reads and compared with every full-length allele. This also reaches what
short reads cannot: the Alu cluster and the long repeats in DRB1, DRB3 and DRB4, although the exact
length of the longest repeats stays the weak point (marked as unsure sites). Output:
`PREFIX.long.tsv` and `PREFIX.long.fa`, see [`docs/output.md`](docs/output.md). Tested on PacBio HiFi
(26 samples); see `validation/results/long26/`.

## Output

`PREFIX.tsv` (one line per gene), `PREFIX.conf.tsv` (one line per allele with certainty) and
`PREFIX.json` (schema `genome.hla.v1`, with the measured error and the expression markers per
allele); `PREFIX.details.json` (schema `genome.hla.details.v1`, the reads per exon position of every called allele for the box plots of the page); `PREFIX.novel.tsv` and `PREFIX.novel.fa` (candidate new alleles); the result page
`PREFIX.html` in German and English, whose language and tab switches work without a script; the
report part `PREFIX.report.json` for Genome; the run log `PREFIX.log.txt` and `PREFIX.log.jsonl`.
Details: [`docs/output.md`](docs/output.md).

```
gene  slot  allele            safe_call         resolution  margin2  margin3  margin4  alt4              new_sites  new_detail
A     1     A*02:06:01:01     A*02:06:01:01     4           41.9     40.6     39.5     A*02:06:01:16     0          -
DPB1  1     DPB1*01:01:01:02  DPB1*01:01:01     3           29.8     29.8     29.8     DPB1*01:01:12     1          3468:T>A:20/33:either
```

## How it works

A technical picture of every step, from the database download to the result page, is in
[`docs/ablauf.html`](docs/ablauf.html) (German: [`docs/ablauf.de.html`](docs/ablauf.de.html)).


1. Reads are mapped to a panel of one full-length sequence per allele group with the program's own
   aligner ([`docs/aligner.md`](docs/aligner.md)); reads anchored only in masked repeats are dropped.
2. Per gene, a k-mer likelihood with expectation maximisation selects candidate alleles.
3. Candidates are compared pairwise on an edit-distance matrix of all reads, which gives the best
   pair and, for each field, the margin to the best competitor.
4. Exon-level refinement and a joint copy-number model for DRB1/3/4/5, H and K.
5. Reads are realigned to the two called alleles; consistent differences become `new_sites`, and
   stretches without any read are reported as blind.
6. `resolution` is the number of fields whose margin passes the threshold and that no new site or
   blind stretch contradicts.

## Limits

- Short reads (2x100 to 2x150, about 15x or more; validated at 30x and above). PacBio HiFi reads
  only with the experimental `hla-wgs long`. No RNA-seq, no exome or amplicon data.
- A four-field call reported as certain was exact in 98.9 % (80 development samples) and 99.0 %
  (59 HGSVC3 samples) of cases, not in all. Homopolymer and
  repeat lengths and the phase of variants at the far 3' end of HLA-B are the known weak points.
- A variant further from the next heterozygous position than a read pair reaches cannot be assigned
  to a haplotype; such sites are marked `either`.
- Laboratory truth exists only for A, B, C, DRB1 and DQB1 at two fields; all other statements rest
  on assemblies of HPRC individuals.
- GRCh38 is assumed for `build-mask`.

## Licence and data

Code: MIT, see [LICENSE](LICENSE). The IPD-IMGT/HLA database (Barker et al. 2023, Nucleic Acids
Research 51:D1053) is the work of the Anthony Nolan Research Institute and EMBL-EBI under
CC BY-ND 3.0; this repository contains no sequences from it, only allele names in result tables.

## Contributing

Bug reports, validation results and code are welcome: see [CONTRIBUTING.md](CONTRIBUTING.md).
Most wanted: validation on clinically typed samples (with consent for sharing the calls), on other sequencing platforms (MGI, Element, Ultima) and on long reads beyond PacBio HiFi (ONT).

## Citation

Jungwirth P. hla-wgs: HLA typing from whole-genome sequencing with a per-allele statement of what is
certain. Version 1.4.0, 2026. https://doi.org/10.5281/zenodo.24367469 (all versions; it always
points to the newest one)

Author: Peter Jungwirth, PJ Labs, ORCID [0009-0001-3351-1179](https://orcid.org/0009-0001-3351-1179)

See also [CITATION.cff](CITATION.cff).
