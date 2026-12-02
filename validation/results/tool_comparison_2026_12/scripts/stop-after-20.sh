#!/bin/bash
# waits until sample 20 (HG00099) has all five tools done, stops run-intern.sh during the following
# pause, then runs HISAT-genotype HG00408 attempt 3 (run-hg00408.sh) after one 300 s pause.
I=$HOME/hla-vergleich-intern; cd $I
until [ $(grep -cE ' HG00099 (hla-wgs|t1k|optitype|hisatgenotype|kourami) done$' run.log) -ge 5 ]; do sleep 20; done
pkill -f 'run-intern.sh'; sleep 1; pkill -f 'run-intern.sh'
echo "$(date '+%F %T') stopped after sample 20 (pj: 20 samples suffice)" >> run.log
sleep 300
./run-hg00408.sh >> run.log 2>&1
