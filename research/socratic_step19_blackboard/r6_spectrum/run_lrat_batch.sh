#!/bin/bash
cd /home/callard/shannon/research/socratic_step19_blackboard/r6_spectrum
PY="env PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch CUDA_VISIBLE_DEVICES= /home/callard/shannon/.venv/bin/python -B -W error"
for c in "$@"; do
  $PY cnf_encode.py specs/$c.json cnf/$c.cnf
  cadical -q --lrat --no-binary cnf/$c.cnf proofs/$c.lrat > logs/$c.cadical.txt; echo "$c cadical exit $? $(grep '^s ' logs/$c.cadical.txt)"
  if grep -q UNSAT logs/$c.cadical.txt; then echo -n "$c LRAT: "; $PY lrat_check.py cnf/$c.cnf proofs/$c.lrat; fi
done
