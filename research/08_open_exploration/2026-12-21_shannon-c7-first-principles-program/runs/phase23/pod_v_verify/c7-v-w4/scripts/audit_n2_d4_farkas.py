#!/usr/bin/env python3
"""Verify n2 P2 Handelman degree4 Farkas rounded y/1000 on stored float A,b."""
import json,numpy as np
base="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase23/pod_s_spectral/w1_p2_handelman/outputs/"
d=json.load(open(base+"01_n2_handelman_d4.json")); z=np.load(base+"n2_d4_data.npz")
print("npz keys",z.files)
A=z["A"] if "A" in z.files else z[z.files[0]]; b=z["b"] if "b" in z.files else z[z.files[1]]
print("A",A.shape,"b",b.shape,"d keys",[k for k in d.keys() if "y" in k.lower() or "rational" in k.lower() or "farkas" in k.lower()])
y=np.array(d["farkas_rational"]["y_num"],float)/d["farkas_rational"]["den"]
print("ylen",len(y),"Arows",A.shape[0],"using first",len(y),"rows")
A=A[:len(y)]; b=b[:len(y)]
out={"den":d["farkas_rational"]["den"],"max_abs_y":float(np.max(np.abs(y))),"min_ATy":float(np.min(A.T@y)),"b_dot_y":float(b@y),"valid_float_stored":bool(np.min(A.T@y)>0 and b@y<0)}
print(json.dumps(out,indent=2))
