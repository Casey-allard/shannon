#!/usr/bin/env python3
import json,os
P73='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase73/pod_v_verify/c7-v-w4/scripts/verify_n21_D7317.py'
with open(P73) as fh: src=fh.read()
base=src.split('rk=rank_mod(K)')[0];start=base.index('K=[');end=base.index('\ndef rank_mod',start)
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
K24=[r+[0,0,0] for r in K21]+[[0]*21+[1,2,3]]
perm=[0,1,2,3,4,5,6,7,8,11,10,9,12,13,14,15,16,17,18,19,20,21,22,23]
Kalt=[[row[j] for j in perm] for row in K24]
out={}
for name,K in [('n24_baseline',K24),('n24_alt_order',Kalt)]:
 ns={};exec(base[:start]+'K='+repr(K)+base[end:],ns);rk=ns['rank_mod'](K);br=ns['brute'](K);ev=ns['eval_mitm'](K)
 out[name]={'K':K,'rank':rk,'brute':br,'eval':ev}
 print(name,'rank',rk,'brute',br,{k:ev[k] for k in ('D_size','Z','Ea','target','C_full','R2','R_J','R_phi','R_full')},flush=True)
out['alt_order_perm']=perm
with open('outputs/audit_phase80_n24_baseline_alt_clean.json','w') as fh:json.dump(out,fh,indent=2)
