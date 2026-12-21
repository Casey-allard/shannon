#!/usr/bin/env python3
"""Independently verify w2 full-586 Handelman sampled LP infeasibility via saved Farkas y.
System A c = q, c>=0, A 140x586, q=L_C0*(p)>0 samples. Farkas: A^T y>=0 and q^T y<0 => infeasible."""
import json,numpy as np,math
base="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase21/pod_s_spectral/w2_gram_or_dual/outputs/"
A=np.load(base+"handel586_A140.npy"); q=np.load(base+"handel586_q140.npy"); d=json.load(open(base+"02_handelman586.json")); y=np.array(d["farkas"]["y"],float)
ATy=A.T@y; qy=float(q@y)
out={"shape_A":list(A.shape),"shape_q":list(q.shape),"q_min":float(q.min()),"q_max":float(q.max()),"q_positive":bool((q>0).all()),"y_len":len(y),"y_min":float(y.min()),"y_max":float(y.max()),"min_Aty":float(ATy.min()),"max_Aty":float(ATy.max()),"q_dot_y":qy,"farkas_valid":bool(ATy.min()>=-1e-15 and qy<0),"infeasible_proof":"If c>=0 and Ac=q then 0<=c^T A^T y = q^T y <0 contradiction. Thus no degree<=3 Handelman orbit-sum identity with c>=0 exists on these sampled P3 points; no global degree<=3 Handelman certificate for Q_C0* can exist. Not a counterexample Q<0 and not a proof of global nonnegativity."}
print(json.dumps(out,indent=2))
