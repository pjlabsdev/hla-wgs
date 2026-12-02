#!/bin/bash
# HLA tool comparison, samples 15-30 and HISAT-genotype HG00408 attempt 3, on the internal disk
# (pj's decision of 2 Dec 2026 after the second SSD disconnect). Same settings as run.sh on the SSD:
# 8 threads, tools rotated per sample by the same index, 300 s pause, /usr/bin/time -l, nice,
# caffeinate, gate before every step (no foreign measurement, 1-minute load < 3).
# Differences to run.sh: no prep/download/extract (reads are copied), no night window, paths under
# $HOME/hla-vergleich-intern, conda environments re-created here with the same package versions,
# times.tsv has a 10th column "storage" (= intern) and HISAT/Kourami rows carry exit code and start.
set -u
V=$HOME/hla-vergleich-intern; cd $V
T=8; PAUSE=300
KE=$V/envs/kourami; HE=$V/envs/hisatgenotype; OE=$V/envs/optitype; TE=$V/envs/t1k
K=$V/tools/kourami; H=$V/tools/hisatgenotype; HW=$V/tools/hla-wgs-dc3acb4
mkdir -p out logs
[ -s times.tsv ] || printf "sample\ttool\tstep\texit\twall_s\tuser_s\tsys_s\tmax_rss_bytes\tstart\tstorage\n" > times.tsv
log() { echo "$(date '+%F %T') $*"; }

gate() { # no foreign measurement, load < 3
  while :; do
    p=$(pgrep -fl 'genome|fq2bam|bcftools|lauf.sh' | grep -v -E 'pgrep|hla-vergleich' | head -1)
    l=$(sysctl -n vm.loadavg | awk '{print $2}')
    if [ -z "$p" ] && awk -v l=$l 'BEGIN{exit !(l<3)}'; then return 0; fi
    log "wait: load=$l ${p:-}"; sleep 300
  done
}

row() { # sample tool step exit timefile start
  awk -v s=$1 -v t=$2 -v st=$3 -v e=$4 -v t0="$6" '
    / real/ {w=$1; u=$3; y=$5} /maximum resident/ {m=$1}
    END {printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\tintern\n", s, t, st, e, w, u, y, m, t0}' $5 >> times.tsv
}

timed() { # sample tool step command...
  local s=$1 t=$2 st=$3; shift 3
  local tf=logs/$s.$t.$st.time; local t0=$(date '+%F %T')
  caffeinate -i nice /usr/bin/time -l "$@" > logs/$s.$t.$st.out 2> $tf; local e=$?
  row $s $t $st $e $tf "$t0"; return $e
}

TOOLS=(hla-wgs t1k optitype hisatgenotype kourami)
run_tool() { local s=$1 t=$2 o=out/$t/$s; mkdir -p $o; local t0 e
  case $t in
    hla-wgs) [ -s $o/$s.tsv ] && return 1
      timed $s hla-wgs type $HW/hla-wgs $HW/hladb sr/$s.R1.fq.gz sr/$s.R2.fq.gz $o/$s $T ;;
    t1k) [ -s $o/${s}_genotype.tsv ] && return 1
      PATH=$TE/bin:$PATH timed $s t1k type $TE/bin/run-t1k -1 sr/$s.R1.fq.gz -2 sr/$s.R2.fq.gz --preset hla-wgs \
        -f ref/t1k/hlaidx/hlaidx_dna_seq.fa -t $T -o $s --od $o ;;
    optitype) ls $o/*_result.tsv >/dev/null 2>&1 && return 1
      PATH=$OE/bin:$PATH timed $s optitype type $OE/bin/optitype run -i sr/$s.R1.fq.gz -i sr/$s.R2.fq.gz \
        --dna --threads $T -p $s -o $o ;;
    hisatgenotype) [ -e $o/.done ] && return 1
      t0=$(date '+%F %T')
      ( cd $o && PATH=$H:$HE/bin:$PATH PYTHONPATH=$H/hisatgenotype_modules caffeinate -i nice /usr/bin/time -l \
          $HE/bin/python $H/hisatgenotype --base hla -z $H/indicies --in-dir $V/sr -1 $s.R1.fq.gz -2 $s.R2.fq.gz \
          -p $T --out-dir $V/$o > $V/logs/$s.hisatgenotype.type.out 2> $V/logs/$s.hisatgenotype.type.time ); e=$?
      [ $e = 0 ] && touch $o/.done
      row $s hisatgenotype type $e logs/$s.hisatgenotype.type.time "$t0" ;;
    kourami) [ -s $o/$s.result ] && return 1
      if [ ! -s $o/${s}_on_KouramiPanel.bam ]; then
        t0=$(date '+%F %T')
        ( cd $o && PATH=$KE/bin:$PATH caffeinate -i nice /usr/bin/time -l \
            bash $K/scripts/alignAndExtract_hs38DH.sh -r $K/resources/hs38NoAltDH.fa $s $V/sr/$s.mhc.bam \
            > $V/logs/$s.kourami.prep.out 2> $V/logs/$s.kourami.prep.time ); e=$?
        row $s kourami preprocess $e logs/$s.kourami.prep.time "$t0"
        sleep $PAUSE; gate
      fi
      t0=$(date '+%F %T')
      ( cd $o && JAVA_HOME=$KE PATH=$KE/bin:$PATH caffeinate -i nice /usr/bin/time -l \
          $KE/bin/java -jar $K/target/Kourami.jar -d $K/db -o $s ${s}_on_KouramiPanel.bam \
          > $V/logs/$s.kourami.type.out 2> $V/logs/$s.kourami.type.time ); e=$?
      row $s kourami type $e logs/$s.kourami.type.time "$t0" ;;
  esac
  return 0
}

# samples 15-30 keep their index in samples_check30.txt, so the tool order is the same as planned
i=0
for s in $(cat data/samples_check30.txt); do
  if [ $i -lt 14 ]; then i=$((i+1)); continue; fi
  [ -s sr/$s.R1.fq.gz ] || { log "no reads $s, skipped"; i=$((i+1)); continue; }
  for k in 0 1 2 3 4; do
    t=${TOOLS[$(( (i + k) % 5 ))]}
    gate; log "$s $t"
    if run_tool $s $t; then log "$s $t done"; sleep $PAUSE; fi
  done
  i=$((i+1))
done

# HISAT-genotype HG00408, attempt 3, from scratch
gate; log "HG00408 hisatgenotype (attempt 3)"
if run_tool HG00408 hisatgenotype; then log "HG00408 hisatgenotype done"; fi
log "all done"
