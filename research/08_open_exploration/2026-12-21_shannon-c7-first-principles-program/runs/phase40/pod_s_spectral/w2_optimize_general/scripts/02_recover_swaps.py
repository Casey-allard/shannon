#!/usr/bin/env python3
r"""Recover exact best single-swap permutations (fast save before any extra step)."""
import json,sys,time,importlib.util
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
spec=importlib.util.spec_from_file_location('S36',root/'phase36/pod_s_spectral/w2_n21_shears/scripts/01_setup_bench.py'); S=importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
D=np.load(root/'phase39/pod_s_spectral/w1_general_covers/outputs/n21_greedy_D.npz')['D'].astype(np.int64); wt=np.sum(D!=0,axis=1); w=S.U1**wt
t0=time.time(); base=S.evald(D,w); bestR2=(base['R2'],list(range(21)),base); bestPhi=(base['R_phi'],list(range(21)),base); evals=1
for a in range(21):
    for b in range(a+1,21):
        perm=list(range(21)); perm[a],perm[b]=perm[b],perm[a]; rr=S.evald(D[:,perm],w); evals+=1
        if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],perm,rr)
        if rr['R_phi']<bestPhi[0]-1e-14: bestPhi=(rr['R_phi'],perm,rr)
out={'baseline':{k:base[k] for k in ['Dsize','R2','R_phi','R_J','R_full','Ea','C_full','target']},'swaps':210,'evals':evals,'seconds':round(time.time()-t0,1),
 'best_R2':{'value':bestR2[0],'perm':bestR2[1],'R_phi':bestR2[2]['R_phi'],'R_J':bestR2[2]['R_J'],'R_full':bestR2[2]['R_full'],'Ea':bestR2[2]['Ea']},
 'best_Rphi':{'value':bestPhi[0],'perm':bestPhi[1],'R2':bestPhi[2]['R2'],'R_J':bestPhi[2]['R_J'],'R_full':bestPhi[2]['R_full'],'Ea':bestPhi[2]['Ea']},
 'recovered_from_log_earlier':{'best_R2':0.8406751346764949,'best_Rphi':1.3957174116133215,'note':'first run timed out before saving; this rerun recovers exact perms; earlier extra/random evals not saved and not included'}}
json.dump(out,open(OUT/'02_best_swaps_recovered.json','w'),indent=2); print(json.dumps(out,indent=1),flush=True)
