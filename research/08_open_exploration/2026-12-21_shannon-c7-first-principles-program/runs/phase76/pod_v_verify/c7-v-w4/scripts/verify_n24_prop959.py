#!/usr/bin/env python3
"""Independent full-kernel verification of n24 = final n21 D7633 canonical K21 block_diag line(1,2,3).
Reuses only my own Phase73 generic signed-MITM/brute evaluator; loads it read-only."""
import json,os
P73='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase73/pod_v_verify/c7-v-w4/scripts/verify_n21_D7317.py'
with open(P73) as fh: src=fh.read()
src=src.split('rk=rank_mod(K)')[0]
start=src.index('K=['); end=src.index('\ndef rank_mod',start)
K21=[[1,0,0,0,0,0,3,0,2,0,4,1,5,0,1,0,0,0,0,0,0],[0,1,0,0,0,0,2,0,0,0,0,3,0,0,6,0,0,3,0,0,0],[0,0,1,0,0,0,0,0,5,0,0,0,0,0,0,0,5,0,0,0,3],[0,0,0,1,0,0,0,4,0,3,0,0,0,0,6,2,0,6,0,1,4],[0,0,0,0,1,0,0,0,0,0,0,0,3,0,0,0,0,2,2,0,0],[0,0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,0,0,0,4,2],[0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,3,0,0,0]]
K24=[r+[0,0,0] for r in K21]+[[0]*21+[1,2,3]]
src=src[:start]+'K='+repr(K24)+src[end:]
ns={};exec(src,ns)
rk=ns['rank_mod'](K24);br=ns['brute'](K24);ev=ns['eval_mitm'](K24)
# Additivity vs final n21 factor + line
n21={'rank':7,'D':7633,'Rphi':0.9606797317418048,'R2':0.6198393001165323,'RJ':0.43623425454101294,'Rfull':-0.4941434901343822,'Ea':7.539485984017253,'target':4.43972136265206,'Cfull':0.01934003706397179,'Z':7.832192218161073}
line={'rank':1,'D':3,'Rphi':0.1524906629536505,'R2':0.08125121108865302,'RJ':0.08125121108865302,'Rfull':0.08125121108865302,'Ea':0.7642479631112007,'target':0.4500370470057176,'Cfull':0.5878471827791364,'Z':1.341830377654359}
add={'rank':8,'D':22899,'Z':n21['Z']*line['Z'],'Cfull':n21['Cfull']*line['Cfull']}
for k in ('Rphi','R2','RJ','Rfull','Ea','target'): add[k]=n21[k]+line[k]
old={'Rphi':1.1169961080013882,'R2':0.6929631464545369,'RJ':0.5174412455216446,'Rfull':-0.3179634361563961,'Ea':8.130234981800394,'target':4.787591356837741,'Cfull':0.011451575952486567,'D':22759}
out={'K21':K21,'K24':K24,'rank_K24':rk,'brute_K24':br,'eval_n24':ev,'additivity_expected':add,'old_n24':old,'comparisons_new_minus_old':{k:ev[m]-old[o] for k,m,o in [('Rphi','R_phi','Rphi'),('R2','R2','R2'),('RJ','R_J','RJ'),('Rfull','R_full','Rfull'),('Ea','Ea','Ea'),('target','target','target'),('Cfull','C_full','Cfull'),('D','D_size','D')]}}
out['comparisons_new_minus_old']['above_n9']=ev['R_phi']-0.429682791149
outdir='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase76/pod_v_verify/c7-v-w4/outputs'
with open(os.path.join(outdir,'audit_phase76_n24_prop959_clean.json'),'w') as fh: json.dump(out,fh,indent=2)
print('rank',rk,'brute',br)
print('n24eval',{k:ev[k] for k in ('D_size','Z','Ea','target','C_full','R2','R_J','R_phi','R_full')})
print('additivity',add); print('cmp',out['comparisons_new_minus_old'])
