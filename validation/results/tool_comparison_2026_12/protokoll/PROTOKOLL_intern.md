# Measurement protocol proposal: hla-wgs against other HLA typing tools (ho30)

Status: proposal (stage A, 1 Dec 2026). No measurement has run. Sample data are not downloaded yet.

## Goal

Accuracy, run time and memory of hla-wgs against OptiType, HISAT-genotype, Kourami, xHLA and
HLA\*LA (T1K as a reference point from the earlier validation) on the 30 held-out HPRC samples (ho30),
with the same input reads per sample and one truth for every tool.

## Samples and truth

All four files are in `data/`, copied on 1 Dec 2026 from the repository pjlabsdev/hla-wgs (clone
`/Volumes/ExtremeSSD/hla-wgs-fqmessung/src`, `git show`, branch `validation/tool-comparison`,
commit 5fc0b73). Nothing is rebuilt.

| File in `data/` | Source in the repository | Content |
|---|---|---|
| `samples_check30.txt` | `validation/hprc/samples_check30.txt` | 30 held-out HPRC samples, identical with `newg/ho4.txt` |
| `truth4.tsv` | `validation/results/check30/truth4.tsv` | truth from the HPRC release 2 assemblies, identical with `truth/truth4.tsv` for these 30 samples (996 lines) |
| `cram_check30.map` | `validation/hprc/cram_check30.map` | sample, run, CRAM file name, population (`cram.map` of the 30 samples) |
| `regions.bed` | `validation/hprc/regions.bed` | MHC on chr6 (28510119–33480577) plus alt and HLA contigs (542 lines) |

- The sample set is called check30 in the repository and ho30 in the earlier reports; it is the same.
- Evaluation then uses `SAMPLES=data/samples_check30.txt T4OUT=data/truth4.tsv`.

## Input data (the same for every tool)

1. Per sample, `validation/hprc/extract_sr.sh` reads the 1000 Genomes 30x CRAM over HTTPS from
   `1000genomes.s3.amazonaws.com` (`1000G_2504_high_coverage`), keeps the MHC region with alt and HLA
   contigs plus all unmapped reads, and writes `sr/S.mhc.bam` and `sr/S.R1.fq.gz`/`R2.fq.gz`.
   It reads `cram.map` and `ref/regions.bed`, here `data/cram_check30.map` and `data/regions.bed`.
   Needs samtools (present in the base conda) and the CRAM reference `ref/full.fa`
   (GRCh38_full_analysis_set_plus_decoy_hla, about 3 GB, downloaded once).
2. Estimate (not measured on this Mac): about 0.5–1.5 GB per sample (FASTQ pair plus MHC BAM),
   ~30–45 GB for 30 samples; 5–15 min per sample over the network, 3–7 h in total. Run in the
   daytime as a separate step, not during measurements.
3. Each tool gets what it needs from these files:
   - hla-wgs, OptiType, HISAT-genotype: `S.R1.fq.gz`, `S.R2.fq.gz`
   - HLA\*LA, xHLA: `S.mhc.bam` (+ index) on GRCh38; xHLA may need its BAM preprocessing
   - Kourami: reads realigned to the Kourami panel with its preprocessing script (that step is timed
     and reported separately)
   Steps a tool needs before typing (alignment, read extraction) are timed and reported as their own
   column, so that the total per tool is comparable.

## Running

- Nights only, start 03:00, finished before 21:30. Before each run: no process matching
  `genome|fq2bam|bcftools|lauf.sh`, 1-minute load < 3, otherwise wait.
- Every run: `caffeinate -i nice /usr/bin/time -l <command>`; record wall, user, sys, maximum resident
  set size; threads: 8 for every tool that has a thread option (record the option used); tools without
  threading run single-threaded and this is stated.
- Order per sample: tools rotated (Latin square) so that warming of the Mac does not favour one tool;
  300 s pause between runs. One warm-up run (not counted) per tool on the first sample.
- Run as a detached process (`nohup`), log per run, so closing the terminal does not stop it.
- Tool versions and exact command lines go into the result table.

## Output and evaluation

- Every tool's result is converted into one table: `sample  gene  allele1  allele2` (names as
  IPD-IMGT/HLA, `-` for absent, as many fields as the tool reports).
- Evaluation with the same program and truth for all tools:
  `SAMPLES=data/samples_check30.txt T4OUT=data/truth4.tsv GENES=26 hla-wgs-validate eval23 OUTDIR`
  per tool, giving per gene and field level (1–4 fields): expected, released, right, precision,
  call rate. Genes a tool does not type count as not called (reported separately as "not covered").
- Fairness notes recorded with the result: database release of each tool (hla-wgs 3.66; others use
  their bundled release, e.g. HISAT-genotype index 2018), class I only for OptiType, G-group
  resolution for Kourami.

## Time and space (estimate)

| Step | Space | Time |
|---|---|---|
| Sample reads (30) | 30–45 GB | 3–7 h download |
| Truth | from the repository (`data/truth4.tsv`), nothing to download | – |
| HISAT-genotype indexes | ~10 GB | 1 h download |
| Kourami panel, xHLA image | ~2–5 GB | < 1 h |
| Typing runs | < 5 GB results | per tool and sample ~1–30 min; 30 samples × 5–6 tools + pauses ≈ 2–3 nights |

## Not possible on this Mac (as of stage A)

- HLA\*LA: graph index needs up to 40 GB RAM (README), the Mac has 16 GB.
- HISAT-genotype, Kourami: need a source build; waiting for pj's approval.
- xHLA: Docker daemon not running; license restricted to non-commercial academic research.

## As implemented in `run.sh` (1 Dec 2026)

Tools: hla-wgs (main dc3acb4), T1K 1.0.10, OptiType 1.5.0, HISAT-genotype 1.3.3, Kourami 0.9.6.
HLA\*LA and xHLA are left out (see INSTALL.md). Threads: 8 for every tool option that exists
(hla-wgs threads argument, T1K `-t`, OptiType `--threads` for mapping, HISAT-genotype `-p`, Kourami
preprocessing script fixed at 8; the Kourami assembler itself has no thread option).

| Tool | Input | Made from | Database |
|---|---|---|---|
| hla-wgs | `sr/S.R1.fq.gz`, `sr/S.R2.fq.gz` | extract_sr.sh (MHC + alt + HLA contigs + unmapped) | IPD-IMGT/HLA 3.66.0 |
| T1K | same FASTQ, `--preset hla-wgs` | same | 3.66.0 (index built here) |
| OptiType | same FASTQ | same | bundled with OptiType 1.5.0 (class I only) |
| HISAT-genotype | same FASTQ | same | genotype_genome index of 2018-01-28 |
| Kourami | `S_on_KouramiPanel.bam` | `sr/S.mhc.bam` (the MHC part of the same extraction, GRCh38DH) → `alignAndExtract_hs38DH.sh` | 3.24.0 panel |

- Kourami's preprocessing (extraction + bwa against hs38NoAltDH + bwa against the panel) is timed as its
  own row `kourami / preprocess`; typing as `kourami / type`.
- Order: the five tools rotate by one position per sample; 300 s pause after every run; `gate` before
  every step (03:00–21:30, no process matching `genome|fq2bam|bcftools|lauf.sh`, 1-minute load < 3).
- Times: `times.tsv` (sample, tool, step, exit, wall, user, sys, max RSS, start); raw `/usr/bin/time -l`
  output and program output under `logs/`, results under `out/TOOL/SAMPLE/`.
- Start: `nohup ./run.sh` started 1 Dec 16:47; it waits until 2 Dec 03:00, then runs `prep.sh` (finishes any
  missing tool data), loads the CRAM reference (`ref/full.fa`, about 3.2 GB) and the reads of the 30 samples,
  then types. It pauses outside 03:00–21:30 and continues the next day; finished steps are skipped,
  so it can be restarted any time with the same command.
- Afterwards (not automatic): convert every tool's output into `sample gene allele1 allele2` and run
  `hla-wgs-validate eval23` against `data/truth4.tsv` per tool.

## Notes and evaluation rules, written 1 Dec 2026, 23:45 (after sample 1, before any scoring)

### exit column

`run.sh` is not edited while it runs (bash reads the file during execution). For HISAT-genotype and
Kourami the `exit` column in `times.tsv` stays `-`, because these run in a subshell. Success of
these runs is taken afterwards from the output: HISAT-genotype `out/hisatgenotype/S/.done` (written
only on exit 0) plus a `.report` file; Kourami `out/kourami/S/S.result` not empty. No change to
threads, pauses or calls for samples 2 to 30.

### Conversion of each tool's output into `sample gene allele1 allele2` (fixed before scoring)

Allele names without the `HLA-` prefix. A gene a tool does not report is "not covered" (left out of
that tool's table and listed separately). `allele2 = allele1` means homozygous.

- hla-wgs: `S.tsv` columns `allele1`, `allele2` as written (full names; `-` = gene absent).
- T1K: `S_genotype.tsv`; columns gene, number of alleles, allele 1, abundance, quality, allele 2, ...
  If the number of alleles is 1 (allele 2 `.`), allele2 = allele1. No extra quality filter.
- OptiType: `S_result.tsv` columns A1, A2, B1, B2, C1, C2 (two fields). Class I only.
- HISAT-genotype: the tool's own parser `hisatgenotype_toolkit parse-results --csv` (default
  `--trim 4`), which drops candidates with score < 0.2. Per gene, in the parser's order: allele1 =
  first entry, allele2 = second entry; only one entry → allele2 = allele1.
- Kourami: `S.result`, per gene the first two lines (Kourami writes exactly two per typed gene).
  Kourami reports G groups (e.g. `A*03:01:01G`). For scoring the trailing `G` is removed and the name
  is taken as a three-field call (`A*03:01:01`); a G group defines exons 2 and 3 only, so Kourami is
  scored at 1, 2 and 3 fields and marked "G group" in the result; it is not scored at 4 fields.
- Scoring: `hla-wgs-validate eval23` against `data/truth4.tsv` per tool, same samples
  (`data/samples_check30.txt`), same genes; results per gene and field level 1–4.

### Additional G-group scoring (added 1 Dec 2026, 23:50, before any scoring)

The three-field reading of Kourami's G groups (above) puts Kourami at a disadvantage: all alleles of
a G group are identical in exons 2 and 3 (class I) or exon 2 (class II) and may differ in the second
and third field. Therefore every tool is also scored at **G-group level**, as a separate column:

- Map file: `data/hla_nom_g_3.66.txt`, IPD-IMGT/HLA 3.66.0 (same release as the truth), downloaded
  1 Dec 2026 from https://raw.githubusercontent.com/ANHIG/IMGTHLA/3660/wmda/hla_nom_g.txt
  (sha256 20c6a57f7701cfa4…, identical with the copy in the hla-wgs database). For renamed or
  missing groups also `data/hla_nom_g_3.24.txt` (release 3.24.0, same source, branch 3240).
- Truth alleles are mapped to their 3.66 G group. Each tool's call is mapped the same way (tools that
  report alleles: allele → G group with the 3.66 file; Kourami: its G group as written). A call is
  right at G level if the G groups agree (unordered pair per gene).
- A Kourami G group that does not exist in 3.66 (new or renamed since 3.24) is not counted as wrong:
  it is listed case by case, with the 3.24 members of that group, and left out of the G-level count.
  The same for calls of other tools whose allele is not in the 3.66 G file.
- The 1–3-field scoring of Kourami stays as a second, marked column.

### Incident 2 Dec 2026, 07:42
HISAT-genotype on HG00408 hung: started 07:18:50, last output 07:26 (hla-extracted BAM), afterwards 0 % CPU for >15 min; one of the eight multiprocessing workers had disappeared, the pool waited forever. I stopped the hung run (main python process and its workers) at about 07:42 so that run.sh continues. HG00408 has no HISAT-genotype result (no .done); it is reported as failed, not re-run during this measurement. No other change.

### Pending decision (2 Dec 2026, 07:50, not final)
HISAT-genotype: rule "Allele splitting" (as written) vs. EM ranking, first two entries. T1K: allele field as written vs. first listed allele; lists with more than one allele counted separately. Both variants are computed until pj decides. HISAT-genotype HG00408 is repeated once after sample 30 under the same conditions; both attempts are reported, the hang stays a failure.

### Correction 2 Dec 2026, 07:44 (pj's decision, "main result as documented by the tool")

Reason: the rules written on 1 Dec 23:45 read the tool output wrongly in two places, found when the
conversion was checked on sample 1 (HG01960) before the rules were applied to all samples:
- HISAT-genotype: the parser analysis "Allele splitting" also lists trimmed parent nodes
  ("DPA1*01:03:01 - Trimmed"), so its first two entries are not the two alleles (e.g. DPA1 01:03/01:03
  instead of 01:03/02:01; one-field names such as DRB1*12).
- T1K: an allele field can hold a comma list of equally good alleles; "as written" compared the
  whole list as one name.
Decision (pj, 07:44): HISAT-genotype is scored by the EM ranking of its own parser (first two entries,
one entry = homozygous). T1K is scored by the first listed allele; the number of fields with more than
one allele is reported separately (`eval/t1k_lists.tsv`).
The discarded variants stay documented and are still computed, marked
`hisatgenotype-verworfen-allele-splitting` and `t1k-verworfen-wie-geschrieben`.
`eval/conv.py` writes `eval/hisatgenotype` (EM) and `eval/t1k` (first allele). No change to run.sh.

### Incident 2 Dec 2026, 07:57 (run.sh restarted)
After the HISAT hang, run.sh (PID 30115) wrote nothing more: lsof showed its stdout, stderr and script descriptor (fd 255) as "(revoked)", so its log was lost and it could not read the script any further; it only slept. /Volumes was modified at 07:33, which points to a volume event; the HISAT hang (last output 07:26) may have the same cause. The macOS log gave no entry for it. run.sh was stopped during a pause at 07:58 and started again (NOW=1, PID 46558, same script, same conditions). It skips finished steps; because HISAT-genotype HG00408 has no result, it ran this step again at once (second attempt, 07:58) instead of after sample 30. Both attempts are reported. A missing HISAT-genotype row in times.tsv for the first attempt: the time file holds no result lines.

### SSD disconnect confirmed (2 Dec 2026, 08:05)
macOS log: 07:27:13 disk9 removed ("media is not present", volume unmounting, read error 6, failed page-out of out/hisatgenotype/HG00408/..._fq.bam.unsorted); 07:33:48 volume mounted again automatically. Only HISAT-genotype HG00408 attempt 1 (07:18:50-07:42) ran during the disconnect; it is marked "gestoert" in times.tsv (row type-versuch1). Integrity check 08:04 in a pause: gzip -t of all 60 FASTQ files OK; result files of the 11 finished samples present and not empty.

### HISAT-genotype HG00408 attempt 2 (07:58-08:03) not comparable
The output folder still held the read extraction of attempt 1 (written 07:23, before the disconnect); HISAT-genotype logged "Files found: Omitted extracting reads" and reused it. So attempt 2 lacks the extraction step (328.6 s, 0.50 GB peak instead of ~614 s / 7.4 GB) and no .done marker was written (exit status not 0). Row renamed to type-versuch2-ohne-extraktion. Plan: after sample 30, move the folder to HG00408.versuch1-2 (nothing deleted) and run HISAT-genotype on HG00408 once more from scratch under the same conditions (attempt 3); the typing of attempt 2 (report present, 26 genes) is kept for reference only.

### Second SSD disconnect, run.sh stopped (2 Dec 2026, 09:58)
macOS log: 09:43:33 disk9 removed ("media is not present", volume unmounting), mounted again 09:43:40 and 09:44:29. run.sh (PID 46558) lost stdout/stderr/script descriptor again ("revoked") and only slept; I stopped it at 09:58 during a pause. State: samples 1-14 complete; HG03270 (sample 15): Kourami preprocessing 09:41:06-09:41:41 (35.3 s, before the disconnect) and typing 09:47 (after the remount), result present (12 lines); the other four tools not yet run. Waiting for pj on how to continue.

### Samples 15-30 on the internal disk (pj's decision, 2 Dec 2026; started about 13:00)
- Samples 1-14 (and HG03270 Kourami, kept only for reference) ran on the ExtremeSSD over USB 2
  (/Volumes/ExtremeSSD/hla-vergleich). Samples 15-30 (HG03270 completely new, including Kourami) and
  HISAT-genotype HG00408 attempt 3 run on the internal disk in ~/hla-vergleich-intern.
- Times across samples 1-14 vs 15-30 are therefore not directly comparable (disk speed); the comparison
  of the tools within one sample stays fair. times.tsv here has a 10th column `storage` (= intern); the
  SSD rows count as `storage = ssd-usb2`.
- Copied with rsync (12:49-12:53; tools, ref without full.fa, data, eval, reads and MHC BAMs of samples
  15-30, reads of HG00408); gzip -t of all 34 copied FASTQ OK, BAMs byte-identical (cmp), rsync dry run
  shows no difference for tools/ref/data. Nothing on the SSD deleted or moved.
- conda environments re-created here from the exported explicit package lists (identical lists checked
  with `conda list --explicit`); T1K 1.0.10 (bioconda hae1eca0_0, as in the SSD base conda) in its own
  environment envs/t1k.
- Script `run-intern.sh` (copy of run.sh with internal paths; no prep/extract/night window; samples keep
  their index for the tool rotation; HISAT/Kourami rows now carry exit code and start time). HISAT-genotype
  HG00408 attempt 3 runs at the end in a fresh folder out/hisatgenotype/HG00408 (the SSD folders of
  attempts 1-2 stay untouched).

### Reduced to 20 samples (pj, 2 Dec 2026, 16:38)
pj: "20 reichen, 30 brauch ma ned". After sample 20 (HG00099) run-intern.sh is stopped in the pause (stop-after-20.sh); then HISAT-genotype HG00408 attempt 3 runs (run-hg00408.sh, same settings, gate and 300 s pause before). Samples 21-30 are not measured. Final evaluation over samples 1-20 (1-14 SSD, 15-20 internal).

### HG00408 attempt 3 start (2 Dec 2026, 17:18)
run-hg00408.sh first stopped twice at once with "unbound variable" (t, s: in run-intern.sh these were set by the sample loop); no tool had started. Fixed by setting s and t before run_tool; attempt 3 started 17:18 (pause before it: 17:07:54-17:12:54 plus the restart time).

### Final evaluation (2 Dec 2026, 17:50)
HISAT-genotype HG00408 attempt 3: 17:18:00-17:24:28, exit 0, 388.1 s, 6.85 GB peak; typing identical to attempt 2. Scored with attempt 3 (internal output). eval/final20.py -> eval/score_final_20.txt and .tsv (Wilson 95 % intervals; hla-wgs scored as best candidate and as released calls only). The two "released DRB1 four-field calls that did not match" from the quick count were pairing artefacts: with the eval pairing, released four-field DRB1 calls are 10/10 right. Comparison over the shared extent only was not done (not part of this evaluation; planned in PLAN_DRB1_DQA1_4F.md, step A).
