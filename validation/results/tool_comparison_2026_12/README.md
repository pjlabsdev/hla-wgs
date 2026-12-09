# Tool comparison, December 2026

hla-wgs (commit dc3acb4, IPD-IMGT/HLA 3.66) against four other HLA typers on the same 20 HPRC
short-read samples, 8 genes (A, B, C, DRB1, DQA1, DQB1, DPA1, DPB1), 320 allele copies.
Truth: allele names from the HPRC release 2 assemblies (`validation/results/check30/truth4.tsv`), sample list
`validation/hprc/samples_check30.txt` (first 20 of 30).

## Tools

| Tool | Version | Database | Output scored |
|---|---|---|---|
| hla-wgs | dc3acb4 | IPD-IMGT/HLA 3.66 | `PREFIX.conf.tsv`, scored twice (see below) |
| T1K | 1.0.10 (bioconda) | index built from 3.66 | first listed allele per copy |
| OptiType | 1.5.0 (bioconda) | bundled | class I only (A, B, C), 2 fields |
| HISAT-genotype | 1.3.3 (repo af9e322; `--help` says 1.3.2), HISAT2 2.2.3 (bioconda) | HISAT-genotype DB 3.26, 2018 index | first two alleles of the EM ranking |
| Kourami | 0.9.6 (commit 545c770) | bundled panel 3.24 | G groups; also read as allele names (3 fields) |

HLA\*LA (needs about 40 GB RAM) and xHLA (Docker amd64 only, restricted licence) were left out.
Installation and every deviation from the tool manuals: `protokoll/INSTALL_*.md`.

## Scoring rules

- Each tool is scored on its main result as described in its own documentation (decided before
  scoring, see `protokoll/PROTOKOLL_*.md`).
- hla-wgs is scored twice:
  - best candidate (column `allele`);
  - released calls only (`safe_call`, as many fields as hla-wgs releases), with the release rate.
- A field level counts only where the truth is defined at that level ("not scorable" otherwise).
- 95 % intervals are Wilson intervals.
- Scoring: `hla-wgs-validate toolcmp validation/results/tool_comparison_2026_12 [--exact4]` with
  `NOM_G=hla_nom_g.txt` of IPD-IMGT/HLA 3.66 (not in the repository, CC BY-ND). It reads the raw output
  of every program under `out/` and writes the two tables byte for byte as committed; it replaced the
  Python scripts `conv.py`, `score.py` and `final20.py` of the run (`tests/toolcmp.rs` checks it).
  Full listing including every wrong call (written by the scripts during the run):
  `score_final_20.txt` and `score_final_20_exact4.txt`, tables: `score_final_20.tsv` and
  `score_final_20_exact4.tsv`.

## Accuracy (20 samples, 320 copies)

Four fields are scored with two criteria:

- **exact** (`toolcmp --exact4`, `score_final_20_exact4.*`): a four-field name is right only if the
  assembled haplotype is identical to that database allele (column 4 of the truth is 0). This is the
  criterion of the software report and of the other validation sets. A four-field name on a haplotype
  that differs from every database allele counts as wrong.
- **nearest name** (`score_final_20.*`): the name equals the nearest database allele of the haplotype,
  even if the haplotype differs from it.

Two and three fields and G groups are the same under both criteria.

| Tool | 2 fields | 3 fields | 4 fields, exact | 4 fields, nearest name | G group |
|---|---|---|---|---|---|
| hla-wgs, released calls | 320/320 (100 %, 98.8–100) | 315/316 (99.7 %) | 254/258 (98.4 %, 96.1–99.4), release rate 80.6 % | 258/258 | 316/317 (99.7 %) |
| hla-wgs, best candidate | 320/320 | 317/318 | 275/314 (87.6 %, 83.5–90.8) | 299/314 (95.2 %) | 318/319 |
| T1K | 319/320 (99.7 %) | 316/317 (99.7 %) | not reported | not reported | 319/319 (100 %) |
| OptiType (A, B, C) | 117/120 (97.5 %) | not reported | not reported | not reported | 53/53 |
| HISAT-genotype | 312/320 (97.5 %) | 282/286 (98.6 %) | 112/179 (62.6 %, 55.3–69.3) | 116/179 (64.8 %) | 306/313 (97.8 %) |
| Kourami (as names) | 221/240 (92.1 %) | 205/233 (88.0 %) | not reported | not reported | 237/238 (99.6 %) |

hla-wgs release rate at 4 fields by gene (of 40 copies): A, B, C 38 each, DQB1 37, DPB1 37,
DPA1 35, DQA1 25, DRB1 10. The four released four-field names that are wrong under the exact criterion
(HG02392 DRB1, NA18570 DPB1, HG00706 C, HG03270 DQA1) all lie on haplotypes that differ from the named
allele at 1 to 4 positions. None of the 15 best-candidate errors by nearest name was released
(resolution 3); 13 of them are DRB1 or DQA1 (`drb1_dqa1_4f_fehler.tsv`, plan in `PLAN_DRB1_DQA1_4F.md`).

The truth rebuilt from the HPRC release 2 v1.0.1 assemblies gives identical scores for these 20 samples
under both criteria.

## Run time and memory

Apple M5, 16 GB, 8 threads for every tool that has a thread option, tools rotated per sample,
300 s pause between tools, `/usr/bin/time -l`, input = the same MHC read extract per sample (1000 Genomes 30x CRAM, `validation/hprc/extract_sr.sh`).

Samples 1 to 14 ran from an external SSD that was connected at USB 2 speed and disconnected twice
under load. Samples 15 to 20 ran on the internal disk. Times are therefore compared only within
each block. The table uses the internal block (n = 6); `times_ssd.tsv` holds the SSD block.

| Tool | Median wall time | Median peak RAM | Relative to hla-wgs |
|---|---|---|---|
| hla-wgs | 5.7 s | 2.03 GB | 1× |
| OptiType | 21.4 s | 0.89 GB | 3.8× slower |
| Kourami (preprocessing + typing) | 26.8 s | 4.96 GB | 4.7× slower |
| T1K | 103.6 s | 4.04 GB | 18× slower |
| HISAT-genotype | 489.9 s | 6.91 GB | 86× slower |

SSD block (n = 14, HISAT-genotype n = 13): hla-wgs 8.4 s, OptiType 27.1 s, T1K 81.9 s,
Kourami 171.9 s, HISAT-genotype 606.3 s.

## Deviations

- HISAT-genotype HG00408: attempt 1 was cut by the SSD disconnect, attempt 2 reused the partial
  read extraction and is not comparable. Attempt 3 ran on the internal disk and is the one scored.
  `out/HG00408/hisatgenotype/HINWEIS.txt`.
- The plan named 30 samples; the run was stopped after 20 (`scripts/stop-after-20.sh`).
- Paths in the copied files point to the measurement folders on the test machine
  (`$HOME/hla-vergleich-intern`, `/Volumes/ExtremeSSD/hla-vergleich`).
- No IPD-IMGT/HLA sequences are included; the outputs contain allele names and scores only.
