#!/bin/bash
cd "$(dirname "$0")/.."
i=0
while read -r seedline; do
  c=${seedline//\"/}
  ( ./outputs/eval hc $c 25 > outputs/hc_rand_${i}.log 2>/dev/null ) &
  i=$((i+1))
  if [ $((i % 8)) -eq 0 ]; then wait; fi
done < outputs/hc_seeds.txt
wait
echo ALLDONE > outputs/hc_rand_DONE
