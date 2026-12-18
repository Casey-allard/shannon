#!/bin/bash
# Stage 21 C1 Wedge C 3B main exhaustive runs (exact F_p). Logs -> wc_c1_3b_runs.log
cd "$(dirname "$0")"
export TMPDIR=/home/callard/shannon/research/02_discovery_stages/stage21/.tmp_work
LOG=wc_c1_3b_runs.log
: > $LOG
run() { echo "### $*" >> $LOG; ./srs "$@" >> $LOG 2>&1; }
# sanity: three-type full elimination positive control (r = minrk must be feasible somewhere)
run C7 2 2 1 1 A 2
for p in 2 3 5 7; do
  run C5 $p 1 1 0
  run C7c $p 1 1 0
done
for p in 2 3 5; do run C7 $p 2 1 0; done
run C7 7 1 2 0 B
for p in 2 3 5 7; do run C7 $p 1 1 1; done
echo DONE >> $LOG
