#!/usr/bin/env python3
"""Independent generic MITM+brute on Phase77 preferred w1-state K (pivots 0..5,13)."""
import json,os
P73='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase73/pod_v_verify/c7-v-w4/scripts/verify_n21_D7317.py'
with open(P73) as fh: src=fh.read()
src=src.split('rk=rank_mod(K)')[0]
start=src.index('K=['); end=src.index('\ndef rank_mod',start)
K=[[1,0,0,0,0,0,3,0,2,0,4,1,5,0,1,0,0,0,0,0,0],[0,1,0,0,0,0,2,0,0,0,0,3,0,0,6,0,0,3,0,0,0],[0,0,1,0,0,0,0,0,5,0,0,0,0,0,0,0,5,0,0,0,3],[0,0,0,1,0,0,0,4,0,3,0,0,0,0,6,2,0,6,0,1,4],[0,0,0,0,1,0,0,0,0,0,0,0,3,0,0,0,0,2,2,0,0],[0,0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,0,0,0,4,2],[0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,3,0,0,0]]
src=src[:start]+'K='+repr(K)+src[end:]
ns={};exec(src,ns);rk=ns['rank_mod'](K);br=ns['brute'](K);ev=ns['eval_mitm'](K)
out={'K':K,'role':'preferred w1-state K pivot 0..5,13','rank':rk,'brute':br,'eval':ev}
outdir=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs')
with open(os.path.join(outdir,'audit_phase77_baseline_clean.json'),'w') as fh: json.dump(out,fh,indent=2)
print('rank',rk,'brute',br);print({k:ev[k] for k in ('D_size','Z','Ea','target','C_full','R2','R_J','R_phi','R_full')});print('hist',ev['wt_hist'])
