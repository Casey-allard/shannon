#!/usr/bin/env python3
r"""Phase40 general n21 G=[I7|C14]: coordinate permutation swaps + sign flip using saved D."""
import json,sys,time,importlib.util
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
spec=importlib.util.spec_from_file_location('S36',root/'phase36/pod_s_spectral/w2_n21_shears/scripts/01_setup_bench.py'); S=importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
D=np.load(root/'phase39/pod_s_spectral/w1_general_covers/outputs/n21_greedy_D.npz')['D'].astype(np.int64)
wt=np.sum(D!=0,axis=1); w=S.U1**wt
t=time.time(); base=S.evald(D,w); print('baseline D',len(D),'R2',base['R2'],'Rphi',base['R_phi'],'RJ',base['R_J'],'Rfull',base['R_full'],'Ea',base['Ea'],'sec',round(time.time()-t,2),flush=True)
out={'G_note':'G=[I7|C14] Phase39 w1_general_covers; saved D9533; weights u1^wt','baseline':{k:base[k] for k in ['Dsize','R2','R_phi','R_J','R_full','Ea','C_full','target']}}
Ds=D.copy(); Ds[:,0]=(-Ds[:,0])%7; rs=S.evald(Ds,w); out['sign_flip_col0']={'R2':rs['R2'],'R_phi':rs['R_phi'],'R_J':rs['R_J'],'R_full':rs['R_full'],'Ea':rs['Ea'],'diff_R2':rs['R2']-base['R2'],'diff_Rphi':rs['R_phi']-base['R_phi']}; print('sign flip',out['sign_flip_col0'],flush=True)
t0=time.time(); bestR2=(base['R2'],list(range(21)),base); bestPhi=(base['R_phi'],list(range(21)),base); evals=1
for a in range(21):
    for b in range(a+1,21):
        perm=list(range(21)); perm[a],perm[b]=perm[b],perm[a]; rr=S.evald(D[:,perm],w); evals+=1
        if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],perm,rr)
        if rr['R_phi']<bestPhi[0]-1e-14: bestPhi=(rr['R_phi'],perm,rr)
print('swaps done evals',evals,'sec',round(time.time()-t0,1),'bestR2',bestR2[0],'bestPhi',bestPhi[0],flush=True)
rng=np.random.default_rng(20261240)
for k in range(30):
    perm=rng.permutation(21).tolist(); rr=S.evald(D[:,perm],w); evals+=1
    if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],perm,rr)
    if rr['R_phi']<bestPhi[0]-1e-14: bestPhi=(rr['R_phi'],perm,rr)
print('random done evals',evals,'bestR2',bestR2[0],'bestPhi',bestPhi[0],'sec',round(time.time()-t0,1),flush=True)
def step(perm):
    best=None
    for a in range(21):
        for b in range(a+1,21):
            pp=perm[:]; pp[a],pp[b]=pp[b],pp[a]; rr=S.evald(D[:,pp],w)
            if rr['R2']<bestR2[0]-1e-14 and (best is None or rr['R2']<best[0]['R2']): best=(rr,pp,'R2')
            if rr['R_phi']<bestPhi[0]-1e-14 and (best is None or rr['R_phi']<best[0]['R_phi']): best=(rr,pp,'Rphi')
    return best
b=step(bestR2[1]); evals+=210
if b is not None:
    rr,perm,obj=b
    if rr['R2']<bestR2[0]: bestR2=(rr['R2'],perm,rr)
    if rr['R_phi']<bestPhi[0]: bestPhi=(rr['R_phi'],perm,rr)
    print('extra step improved',obj,'R2',rr['R2'],'Rphi',rr['R_phi'],flush=True)
out['search']={'swaps':210,'random_perms':30,'evals_total':evals,'seconds':round(time.time()-t0,1),'best_R2':bestR2[0],'best_R2_perm':bestR2[1],'best_R2_Rphi':bestR2[2]['R_phi'],'best_R2_RJ':bestR2[2]['R_J'],'best_R2_Rfull':bestR2[2]['R_full'],'bestRphi':bestPhi[0],'best_Rphi_perm':bestPhi[1],'best_Rphi_R2':bestPhi[2]['R2'],'best_Rphi_RJ':bestPhi[2]['R_J'],'best_Rphi_Rfull':bestPhi[2]['R_full'],'no_R2_lower':bool(bestR2[0]>=base['R2']-1e-12),'no_Rphi_lower':bool(bestPhi[0]>=base['R_phi']-1e-12)}
json.dump(out,open(OUT/'01_perm_sign.json','w'),indent=2)
print('DONE',out['search'],flush=True)
