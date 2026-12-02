#!/bin/bash
# HLA tool comparison, night run. Started detached (nohup); waits for 03:00, works only 03:00-21:30,
# checks before every step that no foreign measurement runs and the 1-minute load is below 3,
# skips everything already finished, continues on the next day after 21:30.
# Everything stays under /Volumes/ExtremeSSD/hla-vergleich. Log: run.log, times: times.tsv
set -u
V=/Volumes/ExtremeSSD/hla-vergleich; cd $V
T=8; PAUSE=300
BASE=/Volumes/ExtremeSSD/Genome/Tools/conda/bin
KE=$V/envs/kourami; HE=$V/envs/hisatgenotype; OE=$V/envs/optitype
K=$V/tools/kourami; H=$V/tools/hisatgenotype; HW=$V/tools/hla-wgs-dc3acb4
SAM=$KE/bin/samtools
mkdir -p sr out logs
[ -s times.tsv ] || printf "sample\ttool\tstep\texit\twall_s\tuser_s\tsys_s\tmax_rss_bytes\tstart\n" > times.tsv
log() { echo "$(date '+%F %T') $*"; }

gate() { # 03:00-21:30, no foreign measurement, load < 3
  while :; do
    m=$((10#$(date +%H)*60 + 10#$(date +%M)))
    if [ "${NOW:-0}" != 1 ] && { [ $m -ge 1290 ] || [ $m -lt 180 ]; }; then sleep 600; continue; fi
    p=$(pgrep -fl 'genome|fq2bam|bcftools|lauf.sh' | grep -v -E 'pgrep|hla-vergleich' | head -1)
    l=$(sysctl -n vm.loadavg | awk '{print $2}')
    if [ -z "$p" ] && awk -v l=$l 'BEGIN{exit !(l<3)}'; then return 0; fi
    log "wait: load=$l ${p:-}"; sleep 300
  done
}

timed() { # sample tool step command... ; records /usr/bin/time -l
  local s=$1 t=$2 st=$3; shift 3
  local tf=logs/$s.$t.$st.time; local t0=$(date '+%F %T')
  caffeinate -i nice /usr/bin/time -l "$@" > logs/$s.$t.$st.out 2> $tf; local e=$?
  awk -v s=$s -v t=$t -v st=$st -v e=$e -v t0="$t0" '
    / real/ {w=$1; u=$3; y=$5} /maximum resident/ {m=$1}
    END {printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n", s, t, st, e, w, u, y, m, t0}' $tf >> times.tsv
  return $e
}

# first start not before the next 03:00
START=$(date -v+1d -j -f '%Y-%m-%d %H:%M' "$(date +%Y-%m-%d) 03:00" +%s)
[ "$(date +%H)" -lt 3 ] && START=$(date -j -f '%Y-%m-%d %H:%M' "$(date +%Y-%m-%d) 03:00" +%s)
log "waiting until $(date -r $START '+%F %T')"
[ "${NOW:-0}" = 1 ] || while [ $(date +%s) -lt $START ]; do sleep 300; done

# tool data (prep.sh skips what is finished; completes what the afternoon did not)
gate; log "prep"; bash $V/prep.sh >> $V/prep.log 2>&1

# 0) CRAM reference of the 1000 Genomes 30x data (as extract_sr.sh expects ref/full.fa)
mkdir -p ref
if [ ! -s ref/full.fa.fai ]; then
  gate; log "CRAM reference"
  curl -fsSL --retry 5 -o ref/full.fa.part \
    https://1000genomes.s3.amazonaws.com/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa \
    && mv ref/full.fa.part ref/full.fa && $SAM faidx ref/full.fa || { log "CRAM reference FAIL"; exit 2; }
fi

# 1) reads of all 30 samples (validation/hprc/extract_sr.sh, unchanged logic; the MHC BAM is kept
#    for Kourami)
for s in $(cat data/samples_check30.txt); do
  [ -s sr/$s.R1.fq.gz ] && [ -s sr/$s.mhc.bam.bai ] && continue
  gate; log "extract $s"
  r=$(awk -v s=$s '$1==s' data/cram_check30.map | head -1); d=$(echo "$r"|cut -f2); f=$(echo "$r"|cut -f3)
  U="https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/additional_698_related/data/$d/$f"
  curl -sS -o /dev/null -w "%{http_code}" "$U.crai" | grep -q 200 || U="https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/data/$d/$f"
  t0=$(date +%s)
  nice $SAM view -@2 -b -T ref/full.fa -M -L data/regions.bed -X "$U" "$U.crai" -o sr/$s.mhc.bam \
    && nice $SAM view -@2 -b -T ref/full.fa -X "$U" "$U.crai" '*' -o sr/$s.un.bam \
    && $SAM cat sr/$s.mhc.bam sr/$s.un.bam | $SAM view -u -F 0x900 - | $SAM collate -u -O - \
       | $SAM fastq -n -1 sr/$s.R1.fq.gz -2 sr/$s.R2.fq.gz -s /dev/null -0 /dev/null - 2>/dev/null \
    && $SAM index sr/$s.mhc.bam || { log "extract $s FAIL"; continue; }
  echo -e "$s\textract_sec\t$(( $(date +%s)-t0 ))\tmhc_reads\t$($SAM view -c sr/$s.mhc.bam)\tunmapped\t$($SAM view -c sr/$s.un.bam)" >> sr/extract.log
  rm -f sr/$s.un.bam
done

# 2) typing; tools rotated per sample, 300 s pause between runs
TOOLS=(hla-wgs t1k optitype hisatgenotype kourami)
run_tool() { local s=$1 t=$2 o=out/$t/$s; mkdir -p $o
  case $t in
    hla-wgs) [ -s $o/$s.tsv ] && return 1
      timed $s hla-wgs type $HW/hla-wgs $HW/hladb sr/$s.R1.fq.gz sr/$s.R2.fq.gz $o/$s $T ;;
    t1k) [ -s $o/${s}_genotype.tsv ] && return 1
      timed $s t1k type $BASE/run-t1k -1 sr/$s.R1.fq.gz -2 sr/$s.R2.fq.gz --preset hla-wgs \
        -f ref/t1k/hlaidx/hlaidx_dna_seq.fa -t $T -o $s --od $o ;;
    optitype) ls $o/*_result.tsv >/dev/null 2>&1 && return 1
      PATH=$OE/bin:$PATH timed $s optitype type $OE/bin/optitype run -i sr/$s.R1.fq.gz -i sr/$s.R2.fq.gz \
        --dna --threads $T -p $s -o $o ;;
    hisatgenotype) [ -e $o/.done ] && return 1
      # writes its run log into the working directory, so it runs inside $o (absolute paths)
      ( cd $o && PATH=$H:$HE/bin:$PATH PYTHONPATH=$H/hisatgenotype_modules caffeinate -i nice /usr/bin/time -l \
          $HE/bin/python $H/hisatgenotype --base hla -z $H/indicies --in-dir $V/sr -1 $s.R1.fq.gz -2 $s.R2.fq.gz \
          -p $T --out-dir $V/$o > $V/logs/$s.hisatgenotype.type.out 2> $V/logs/$s.hisatgenotype.type.time ) \
        && touch $o/.done
      awk -v s=$s '/ real/ {w=$1; u=$3; y=$5} /maximum resident/ {m=$1}
        END {printf "%s\thisatgenotype\ttype\t-\t%s\t%s\t%s\t%s\t-\n", s, w, u, y, m}' logs/$s.hisatgenotype.type.time >> times.tsv ;;
    kourami) [ -s $o/$s.result ] && return 1
      if [ ! -s $o/${s}_on_KouramiPanel.bam ]; then
        ( cd $o && PATH=$KE/bin:$PATH caffeinate -i nice /usr/bin/time -l \
            bash $K/scripts/alignAndExtract_hs38DH.sh -r $K/resources/hs38NoAltDH.fa $s $V/sr/$s.mhc.bam \
            > $V/logs/$s.kourami.prep.out 2> $V/logs/$s.kourami.prep.time )
        awk -v s=$s '/ real/ {w=$1; u=$3; y=$5} /maximum resident/ {m=$1}
          END {printf "%s\tkourami\tpreprocess\t-\t%s\t%s\t%s\t%s\t-\n", s, w, u, y, m}' logs/$s.kourami.prep.time >> times.tsv
        sleep $PAUSE; gate
      fi
      ( cd $o && JAVA_HOME=$KE PATH=$KE/bin:$PATH caffeinate -i nice /usr/bin/time -l \
          $KE/bin/java -jar $K/target/Kourami.jar -d $K/db -o $s ${s}_on_KouramiPanel.bam \
          > $V/logs/$s.kourami.type.out 2> $V/logs/$s.kourami.type.time )
      awk -v s=$s '/ real/ {w=$1; u=$3; y=$5} /maximum resident/ {m=$1}
        END {printf "%s\tkourami\ttype\t-\t%s\t%s\t%s\t%s\t-\n", s, w, u, y, m}' logs/$s.kourami.type.time >> times.tsv ;;
  esac
  return 0
}
i=0
for s in $(cat data/samples_check30.txt); do
  [ -s sr/$s.R1.fq.gz ] || { log "no reads $s, skipped"; i=$((i+1)); continue; }
  for k in 0 1 2 3 4; do
    t=${TOOLS[$(( (i + k) % 5 ))]}
    gate; log "$s $t"
    if run_tool $s $t; then log "$s $t done"; sleep $PAUSE; fi
  done
  i=$((i+1))
done
log "all done"
