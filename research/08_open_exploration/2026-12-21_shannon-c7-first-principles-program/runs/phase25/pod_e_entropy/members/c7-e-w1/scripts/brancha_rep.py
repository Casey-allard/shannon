#!/usr/bin/env python3
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import OUT
from sequential_chain import sequential_stats
with open(OUT/'n1_exact.json') as f: J=json.load(f)
rows=[]; out=[]
for rec in J['rational_grid']:
    if rec['s']<0.559 or rec['s']>0.626: continue
    p=np.zeros(7)
    for kk,fr in rec['weights'].items(): p[int(kk)]=float(fr[0])/float(fr[1])
    r=sequential_stats('BranchA s=%s'%rec['s_exact'],p,rec['s'],1,m=rec['m'],kind='exact n1 branch')
    r['Rrep']=-__import__('math').log(r['EZ'])-r['target']; rows.append(r); out.append(r)
    print('s=%s EZ=%.12f Rrep=%+.8f R2=%+.8f target=%.8f E=%s'%(rec['s_exact'],r['EZ'],r['Rrep'],r['R2'],r['target'],r['EC_levels']))
with open(OUT/'brancha_rep.json','w') as f: json.dump(dict(rows=out,note='n=1 exact BranchA rational grid sequential stats/R_rep.'),f,indent=1)
