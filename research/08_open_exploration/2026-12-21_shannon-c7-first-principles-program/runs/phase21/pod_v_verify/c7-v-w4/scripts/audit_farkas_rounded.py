#!/usr/bin/env python3
import json,numpy as np
base="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase21/pod_s_spectral/w2_gram_or_dual/outputs/"
A=np.load(base+"handel586_A140.npy"); q=np.load(base+"handel586_q140.npy"); d=json.load(open(base+"03_farkas_round.json")); y=np.array(d["y"],float)
ATy=A.T@y; out={"y_min":float(y.min()),"y_max":float(y.max()),"min_ATy":float(ATy.min()),"q_dot_y":float(q@y),"valid":bool(ATy.min()>0 and q@y<0),"denominator":d["denominator"],"note":"rounded y/1000: strictly positive numerical A^T y margin and q.y<0 on float64 orbit samples; no exact rational sample values/intervals, so numerical infeasibility certificate only."}
print(json.dumps(out,indent=2))
