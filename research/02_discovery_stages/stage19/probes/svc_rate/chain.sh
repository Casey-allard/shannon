#!/bin/bash
# chained descent: rounds of 4 parallel 55 s descents, keep the smallest feasible support.  usage: chain.sh d start_file rounds
cd /home/callard/shannon/research/02_discovery_stages/stage19/probes/svc_rate
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1
d=$1; cur=$2; rounds=$3
for r in $(seq 1 $rounds); do
  for s in 1 2 3 4; do timeout 59 python3 ls_descend.py $d 54 $((r*10+s)) $cur chain_d${d}_s$s.txt > chain_d${d}_s$s.log 2>&1 & done
  wait
  best=""; bm=99999
  for s in 1 2 3 4; do
    if [ -f chain_d${d}_s$s.txt ]; then m=$(python3 -c "print(len(eval(open('chain_d${d}_s$s.txt').read())))"); 
      if [ $m -lt $bm ]; then bm=$m; best=chain_d${d}_s$s.txt; fi; fi
  done
  cp $best sup_d${d}_chain.txt; cur=sup_d${d}_chain.txt
  echo "round $r: d=$d best m=$bm (dim $((2*bm)))"
done
