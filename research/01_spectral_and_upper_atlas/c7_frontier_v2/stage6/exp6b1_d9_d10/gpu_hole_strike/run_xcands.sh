#!/bin/bash
# X-search over opus-lb q2 port candidates (#191/#192): weighted (N,D,A) SA + exact BPZ scoring of all replicas
cd /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6b1_d9_d10/gpu_hole_strike
P=/home/callard/shannon/.venv/bin/python; M=../../opus_lb/masks; mkdir -p run_xc probs/xc
for c in b00_a367_367_b8 b02_a367_367_b10 b10_a367_366_b14 b01_a367_367_b9 b09_a367_366_b12 b03_a367_367_b11 b04_a367_367_b12 b11_a367_366_b16 b12_a367_365_b16 b13_a367_365_b18 b05_a367_367_b14 b06_a367_367_b16 b07_a367_367_b18 b08_a367_367_b21 b14_a367_365_b22 b15_a367_364_b20; do
  for v in "21 20 19 D" "21 19 20 A"; do
    set -- $v; wN=$1; wD=$2; wA=$3; tag=${c}_$4
    mask=$M/mask_q2_$c.txt; ports=$M/ports_q2_$c.json
    $P build_xprob.py build $mask probs/xc/$tag.bin 20 20 8 $ports $wA $wD > run_xc/$tag.build.txt 2>&1
    PROD_DUMP_ALL=run_xc/$tag.dump ./prod_sa_v2 probs/xc/$tag.bin run_xc/$tag 75 512 2.5 0.1 2000000 > /dev/null 2>&1
    $P build_xprob.py scoreall $mask run_xc/$tag.dump 512 $ports 20 20 $wA $wD > run_xc/$tag.score.txt 2>&1
    echo "[$(date +%H:%M:%S)] $tag $(head -1 run_xc/$tag.score.txt)" >> run_xc/SUMMARY.log
    rm -f run_xc/$tag.dump
  done
done
echo "[$(date +%H:%M:%S)] ALL DONE" >> run_xc/SUMMARY.log
