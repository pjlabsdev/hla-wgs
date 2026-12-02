# HLA tool comparison: installation record (stage A, 1 Dec 2026)

Mac: Mac17,3, Apple M5, 10 cores, 16 GB RAM, macOS (Darwin 27.2). All installs live under
`/Volumes/ExtremeSSD/hla-vergleich/`. Nothing was installed outside this folder, no existing conda
environment was changed, no brew. Official READMEs used for every decision are kept in `docs/`.

## Inventory before installing

| Item | State |
|---|---|
| Free space | internal 170 GB (of 460), ExtremeSSD 318 GB (of 1.8 TB) |
| conda | `/Volumes/ExtremeSSD/Genome/Tools/conda/bin/conda` 26.7.3, mamba 2.5.0, platform osx-arm64, channels conda-forge (+ bioconda by `-c`) |
| Docker | `~/.docker/bin/docker` and Docker.app present, daemon **not running** |
| Java | none (`/usr/bin/java` is only the macOS stub) |
| Xcode / clang | Xcode present, Apple clang 21.0.0 |
| T1K | 1.0.10 (bioconda) in the base conda of the ExtremeSSD (`run-t1k`, `t1k-build.pl`) |
| HLA\*LA | built arm64 binary `/Volumes/ExtremeSSD/Genome/Tools/HLA-LA/bin/HLA-LA` (15 Nov 2026); graph data `PRG_MHC_GRCh38_withIMGT` unpacked under `Genome/Ref/HLA-LA_PRG/`, **graph index not prepared** (no serialized graph found) |
| ho30 reads / CRAMs | **not on this Mac**. Sample list `newg/ho4.txt` and truth `truth/truth4.tsv` are not in the repository either; they live in the original work folder (`HLA_WORK`) used for the validation |

## OptiType 1.5.0: installed and tested

Source: https://github.com/FRED-2/OptiType (README in `docs/OptiType.md`). License BSD-3-Clause.
Input: FASTQ (paired) or BAM; class I only (A, B, C); output two fields.

```
CONDA_PKGS_DIRS=/Volumes/ExtremeSSD/hla-vergleich/pkgs \
  /Volumes/ExtremeSSD/Genome/Tools/conda/bin/conda create -y -p /Volumes/ExtremeSSD/hla-vergleich/envs/optitype \
  --override-channels -c conda-forge -c bioconda optitype=1.5.0
```

Versions in the environment: optitype 1.5.0 (bioconda, noarch), razers3 3.5.12, yara 1.0.5, glpk 5.0,
coincbc 2.10.13, pyomo 6.11.0, pysam 0.24.1, numpy 2.5.5, python 3.14.10. Native osx-arm64.

The env must be on PATH (`export PATH=/Volumes/ExtremeSSD/hla-vergleich/envs/optitype/bin:$PATH`),
otherwise `optitype` does not find razers3 and the solvers. `optitype check-deps`: all OK.

Test with the official example (`test/exome/NA11995_SRR766010_{1,2}_fished.fastq` from the repository,
in `test/optitype/`): `optitype run -i ..._1_fished.fastq -i ..._2_fished.fastq --dna -o out`
→ exit 0, 23.7 s wall, 20.0 s user, 0.75 GB peak RSS, result
`A*01:01 A*01:01 B*08:01 B*57:01 C*06:02 C*07:01`. The repository holds no expected result for this
example, so this checks that the program runs, not that the call is right.

## HISAT-genotype 1.3.3: NOT installed (blocked here)

Source: https://github.com/DaehwanKimLab/hisat-genotype, manual
https://daehwankimlab.github.io/hisat-genotype/manual/ (`docs/`). License GPL-3. Not on bioconda.
Install path per manual: `git clone` + `setup.sh` which builds HISAT2 from the bundled submodule with
`make` and (with `-r`) downloads `genotype_genome_20180128.tar.gz` (6.36 GB, FTP ccb.jhu.edu) and
`grch38.tar.gz`, then clones `hisatgenotype_db`. Without `-b` it writes PATH lines into `~/.bashrc`.

Done: repository cloned to `tools/hisatgenotype` (commit af9e322, v1.3.3). Not done: building HISAT2
from source; the build waited for pj's explicit OK
(build of third-party source code in this folder, ~10 GB index download). Note: the prebuilt index
dates from 2018 (older IPD-IMGT/HLA release than 3.66), which limits a fair comparison.

## Kourami: NOT installed

Source: https://github.com/Kingsford-Group/kourami (`docs/kourami.md`). Not on bioconda. Needs Java 8+
and Maven to build (`mvn install`), plus `scripts/download_panel.sh` (IMGT panel, bwa-indexed) and
input BAM aligned to the Kourami panel (preprocessing per `preprocessing.md`). Java and Maven are not
present; installing them (conda `openjdk`/`maven` in a prefix env) and building from source need the
same OK as HISAT-genotype.

## xHLA: NOT installed

Source: https://github.com/humanlongevity/HLA (`docs/xHLA.md`). Install only as Docker image
`humanlongevity/hla` (linux/amd64; on Apple Silicon only under emulation). Docker daemon is not
running here; starting Docker Desktop and pulling the image need pj's OK. **License: "solely for
non-commercial academic research use. Commercial use of the Code is expressly prohibited."** Input:
indexed BAM on a specific reference (see the wiki page on compatible BAMs); other BAMs need
preprocessing.

## HLA\*LA: present, graph index cannot be built on this Mac

Source: https://github.com/DiltheyLab/HLA-LA (`docs/HLA-LA.md`). bioconda `hla-la` has no osx-arm64
or osx-64 package (conda search, 1 Dec 2026); a local arm64 build already exists. README: "pre-compute
the graph index structure - this can take a few hours and might take up to 40G of memory"
(`HLA-LA --action prepareGraph`). 40 GB > 16 GB RAM of this Mac, so per the rules it is not attempted.
Options: prepare the graph on a machine with ≥ 40 GB and copy the serialized graph, or leave HLA\*LA out.
Input: indexed BAM/CRAM on GRCh38 (with `--samtools_T` for CRAM).

## T1K 1.0.10: present

Already installed (base conda on the ExtremeSSD, bioconda 1.0.10). Used in the earlier validation with
`run-t1k --preset hla-wgs` (see `validation/hprc/run_t1k.sh`).

## Decision 1 Dec 2026: HLA\*LA and xHLA are left out

- HLA\*LA: graph index needs up to 40 GB RAM (README), this Mac has 16 GB.
- xHLA: Docker only (linux/amd64), license restricted to non-commercial academic research use.

## State 1 Dec 2026, 16:40

The HISAT2 build (`make` in `tools/hisatgenotype/hisat2`, submodule commit 4a411a9, release 2.2.1-rc)
and the conda prefix environment for Kourami (openjdk 8, maven, bwa, samtools) waited for pj's own approval.
Nothing was built or installed at that point.

## Update 1 Dec 2026, 16:40–16:50 (after pj's "ja zu 1.")

### HISAT-genotype 1.3.3 (repo commit af9e322; `--help` reports "HISAT-Genotype 1.3.2 (Built on HISAT2 2.2.1)")

- The bundled HISAT2 submodule (commit 4a411a9, release 2.2.1-rc) does **not build on Apple Silicon**:
  `clang++: error: unsupported option '-msse2' for target 'arm64-apple-darwin27.2.0'` (`hisat2-build.log`).
- Instead HISAT2 from bioconda, native osx-arm64 (setup.sh uses a `hisat2` found in PATH):
  `conda create -p envs/hisatgenotype --override-channels -c conda-forge -c bioconda hisat2=2.2.3 samtools python=3.11`
  → hisat2 2.2.3, samtools 1.25, Python 3.11.18. Deviation from the README: HISAT2 2.2.3 instead of 2.2.1.
- Run: `PATH=tools/hisatgenotype:envs/hisatgenotype/bin:$PATH PYTHONPATH=tools/hisatgenotype/hisatgenotype_modules
  envs/hisatgenotype/bin/python tools/hisatgenotype/hisatgenotype --base hla -z tools/hisatgenotype/indicies ...`;
  `--help` works. No PATH lines were written to `~/.bashrc` (setup.sh was not used).
- References as `setup.sh -r` (with curl, wget is missing): `genotype_genome_20180128.tar.gz` (6.36 GB) and
  `grch38.tar.gz` (4.21 GB) from ftp.ccb.jhu.edu, `genome.fa` via `hisat2-inspect` + `samtools faidx`,
  `hisatgenotype_db` (git). Done by `prep.sh` (log `prep.log`). The HLA graph index dates from
  28 Jan 2018 (older IPD-IMGT/HLA release than 3.66).

### Kourami 0.9.6 (commit 545c770)

- `conda create -p envs/kourami --override-channels -c conda-forge -c bioconda openjdk=8 maven bwa samtools`
  → OpenJDK 1.8.0_514, bwa 0.7.19-r1273; `bamutil` added by `prep.sh` (needed by the extraction script).
- Build: `JAVA_HOME=envs/kourami mvn install` in `tools/kourami` → `target/Kourami.jar`; it reports
  "Version: 0.9.6". No official test data in the repository; checked with the usage output only.
- Panel: `scripts/download_panel.sh` (with curl instead of wget) → `kouramiDB_3.24.0.tar.gz`, i.e.
  **IPD-IMGT/HLA 3.24.0**, bwa-indexed (`db/`, 175 MB).
- Preprocessing per `preprocessing.md`: reference hs38NoAltDH as `scripts/download_grch38.sh hs38NoAltDH`
  builds it (NCBI GRCh38_no_alt_plus_hs38d1 + `resources/hla_bwa.kit.fna.gz`), then `bwa index`
  (running in `prep.sh` since 16:44; about 1 h, about 5 GB RAM). Input of each sample: the GRCh38DH BAM
  of the MHC region → `scripts/alignAndExtract_hs38DH.sh -r resources/hs38NoAltDH.fa SAMPLE BAM`
  → `SAMPLE_on_KouramiPanel.bam` → `java -jar target/Kourami.jar -d db -o SAMPLE ...`.

### T1K index for IPD-IMGT/HLA 3.66

`ref/t1k/hla.dat` from https://github.com/ANHIG/IMGTHLA/raw/3660/hla.dat.zip (release 3.66.0),
`t1k-build.pl -d hla.dat -o hlaidx` → `ref/t1k/hlaidx/hlaidx_dna_seq.fa`. Only on this disk, not passed on.

### hla-wgs

`tools/hla-wgs-dc3acb4/hla-wgs` (main dc3acb4, arm64 build), database `tools/hla-wgs-dc3acb4/hladb`
(IPD-IMGT/HLA 3.66.0, format 2, copied from the test package), `hla-wgs-validate` from the same commit.
