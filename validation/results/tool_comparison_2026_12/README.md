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
- Scripts: `conv.py`, `score.py`, `final20.py`. Full listing including every wrong call:
  `score_final_20.txt`, table: `score_final_20.tsv`.

## Accuracy (20 samples, 320 copies)

| Tool | 2 fields | 3 fields | 4 fields | G group |
|---|---|---|---|---|
| hla-wgs, released calls | 320/320 (100 %, 98.8–100) | 315/316 (99.7 %) | 258/258 (100 %, 98.5–100), release rate 80.6 % | 316/317 (99.7 %) |
| hla-wgs, best candidate | 320/320 | 317/318 | 299/314 (95.2 %, 92.3–97.1) | 318/319 |
| T1K | 319/320 (99.7 %) | 316/317 (99.7 %) | not reported | 319/319 (100 %) |
| OptiType (A, B, C) | 117/120 (97.5 %) | not reported | not reported | 53/53 |
| HISAT-genotype | 312/320 (97.5 %) | 282/286 (98.6 %) | 116/179 (64.8 %, 57.6–71.4) | 306/313 (97.8 %) |
| Kourami (as names) | 221/240 (92.1 %) | 205/233 (88.0 %) | not reported | 237/238 (99.6 %) |

hla-wgs release rate at 4 fields by gene (of 40 copies): A, B, C 38 each, DQB1 37, DPB1 37,
DPA1 35, DQA1 25, DRB1 10. All 15 best-candidate errors at 4 fields were not released
(resolution 3); 13 of them are DRB1 or DQA1 (`drb1_dqa1_4f_fehler.tsv`, plan in
`PLAN_DRB1_DQA1_4F.md`).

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
