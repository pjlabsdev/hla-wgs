#!/bin/bash
# Stage A, part 2: data for Kourami and HISAT-genotype, following their official instructions
# (Kourami preprocessing.md + scripts/download_grch38.sh; HISAT-genotype setup.sh -r).
# Only under /Volumes/ExtremeSSD/hla-vergleich. Skips finished steps. Log: prep.log
set -u
V=/Volumes/ExtremeSSD/hla-vergleich; cd $V
C=/Volumes/ExtremeSSD/Genome/Tools/conda/bin/conda
KE=$V/envs/kourami; HE=$V/envs/hisatgenotype
K=$V/tools/kourami; H=$V/tools/hisatgenotype
log() { echo "$(date '+%F %T') $*"; }
okrun() { # no foreign measurement, load < 3, before 21:30
  while :; do
    m=$((10#$(date +%H)*60 + 10#$(date +%M)))
    if [ "${NOW:-0}" != 1 ] && { [ $m -ge 1290 ] || [ $m -lt 180 ]; }; then log "stop: night window"; exit 5; fi
    p=$(pgrep -fl 'genome|fq2bam|bcftools|lauf.sh' | grep -v -E 'pgrep|hla-vergleich' | head -1)
    l=$(sysctl -n vm.loadavg | awk '{print $2}')
    if [ -z "$p" ] && awk -v l=$l 'BEGIN{exit !(l<3)}'; then return 0; fi
    log "wait: load=$l ${p:-}"; sleep 300
  done
}

# 1) bamUtil (bam2FastQ) for the Kourami extraction script
if [ ! -x $KE/bin/bam ]; then
  log "bamutil"; CONDA_PKGS_DIRS=$V/pkgs nice $C install -y -p $KE --override-channels -c conda-forge -c bioconda bamutil || log "bamutil FAIL"
fi

# 2) Kourami: hs38NoAltDH as download_grch38.sh builds it (curl instead of wget), then bwa index
R=$K/resources/hs38NoAltDH.fa
if [ ! -s $R ]; then
  log "hs38NoAltDH download"
  U="ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna.gz"
  ( curl -fsSL --retry 5 "$U" | gzip -dc; gzip -dc $K/resources/hla_bwa.kit.fna.gz ) > $R.part && mv $R.part $R || log "hs38NoAltDH FAIL"
fi
if [ -s $R ] && [ ! -s $R.bwt ]; then
  okrun; log "bwa index hs38NoAltDH"
  caffeinate -i nice $KE/bin/bwa index $R > $V/kourami-hs38-index.log 2>&1 && log "bwa index done" || log "bwa index FAIL"
fi

# 3) HISAT-genotype references, as setup.sh -r (default folder 'indicies'), curl instead of wget
I=$H/indicies; mkdir -p $I; cd $I
if [ ! -d genotype_genome ] && ! ls genotype_genome* >/dev/null 2>&1; then
  log "genotype_genome download"
  curl -fsSL --retry 5 -o genotype_genome_20180128.tar.gz ftp://ftp.ccb.jhu.edu/pub/infphilo/hisat-genotype/data/genotype_genome_20180128.tar.gz \
    && tar xzf genotype_genome_20180128.tar.gz && rm genotype_genome_20180128.tar.gz || log "genotype_genome FAIL"
fi
if [ ! -d grch38 ]; then
  log "grch38 download"
  curl -fsSL --retry 5 -o grch38.tar.gz ftp://ftp.ccb.jhu.edu/pub/infphilo/hisat2/data/grch38.tar.gz \
    && tar xzf grch38.tar.gz && rm grch38.tar.gz || log "grch38 FAIL"
fi
if [ -d grch38 ] && [ ! -s genome.fa.fai ]; then
  okrun; log "genome.fa"
  PATH=$HE/bin:$PATH nice $HE/bin/hisat2-inspect grch38/genome > genome.fa && nice $HE/bin/samtools faidx genome.fa || log "genome.fa FAIL"
fi
[ -d hisatgenotype_db ] || { log "hisatgenotype_db"; git clone -q https://github.com/DaehwanKimLab/hisatgenotype_db.git || log "db FAIL"; }
cd $V; log "prep done"; du -sh $K/resources $I 2>/dev/null
