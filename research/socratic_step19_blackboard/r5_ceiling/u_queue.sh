#!/bin/bash
# job queue: total BLAS threads of running Seat-U python jobs <= 8; new jobs get 1 thread each.
# usage: u_queue.sh jobfile   (one shell command per line; consumed in order)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch CUDA_VISIBLE_DEVICES=""
cd /home/callard/shannon/research/socratic_step19_blackboard/r5_ceiling
threads_in_use() {
  local tot=0
  for p in $(pgrep -f "^/home/callard/shannon/.venv/bin/python -B -W error (u_|v_)"); do
    t=$(tr '\0' '\n' < /proc/$p/environ 2>/dev/null | grep '^OMP_NUM_THREADS=' | cut -d= -f2)
    tot=$((tot + ${t:-1}))
  done
  echo $tot
}
while true; do
  line=$(head -n 1 "$1")
  if [ -n "$line" ] && [ "$(threads_in_use)" -lt 8 ]; then
    sed -i '1d' "$1"
    echo "$(date +%T) start: $line" >> logs/queue.log
    nohup sh -c "$line" > /dev/null 2>&1 &
    sleep 15
  else
    sleep 30
  fi
done
