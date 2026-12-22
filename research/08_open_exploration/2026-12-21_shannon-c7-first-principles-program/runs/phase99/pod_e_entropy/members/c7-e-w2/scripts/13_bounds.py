#!/usr/bin/env python3
"""p99-w2: bounds/stats for general multi-coset maps; p>p* analysis."""
import json, sys
from pathlib import Path
import numpy as np
sdir=Path(__file__).resolve().parent; W=sdir.parent; OUT=W/'outputs'
runs=sdir.parents[4]
P95W1=runs/'phase95'/'pod_e_entropy'/'members'/'c7-e-w1'
R=np.load(P95W1/'outputs'/'spectrum_n21_Rphi.npy').astype(np.float64)
Z=np.load(OUT/'n21_Pall.npy').ravel()
W13=np.load(OUT/'n21_W13.npy').reshape(3,-1)
q13=(W13[1]+W13[2])/Z
def code(vec):
    out=0
    for i in range(7): out+=int(vec[i]%7)*(7**i)
    return out
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64)
scodes=[code((c*tstar)%7) for c in range(7)]
pstar=0.526047541800843515323827385989659804076866996857
mask_special=np.zeros(len(q13),dtype=bool); mask_special[scodes]=True
q_out=q13[~mask_special]
tok=json.loads((runs/'phase97'/'pod_e_entropy'/'members'/'c7-e-w2'/'outputs'/'02_exact_tokens.json').read_text())
qt=np.array([float(x) for x in tok['A']['21']['qt']]); q0=np.array([float(x) for x in tok['A']['21']['q0']])
qmax=json.loads((OUT/'07_qmax_all.json').read_text())['qmax']
R0=float(R[0]); delta=float(R[0]-R.min())
# loss min outside specials
maskR=np.ones(len(R),dtype=bool); maskR[scodes]=False
loss_min_out=float(R[maskR].min()-R0)
# threshold Pout where max possible gain (P0=0,Ppm=1-Pout) equals coord gain
coord_gain=float(delta*(1-q0[10]))  # 1-q0[10]=P(y10=0)? Wait gain=delta*q0[10]! use below
coord_gain=float(delta*q0[10])
pout_thr=delta*(1-q0[10])/(loss_min_out+delta)
print('q13 max outside specials',float(q_out.max()),'pstar',pstar,'n cosets q13>pstar outside?',int((q_out>pstar).sum()),'total q13>pstar',int((q13>pstar).sum()))
print('qt coords > pstar',[(i,float(x)) for i,x in enumerate(qt) if x>pstar],'max qt excluding13',float(np.max(np.delete(qt,13))))
print('loss_min_out',loss_min_out,'coord_gain',coord_gain,'pout_thr',pout_thr)
res=dict(q13_out_max=float(q_out.max()),q13_out_gt_pstar=int((q_out>pstar).sum()),
         q13_total_gt_pstar=int((q13>pstar).sum()),
         qt_coords_gt_pstar=[(int(i),float(x)) for i,x in enumerate(qt) if x>pstar],
         qt_max_excl13=float(np.max(np.delete(qt,13))),
         qmax=qmax,pstar=pstar,loss_min_out=loss_min_out,coord_gain=coord_gain,
         pout_threshold_beat_coord=float(pout_thr))
(OUT/'13_bounds.json').write_text(json.dumps(res,indent=1))
