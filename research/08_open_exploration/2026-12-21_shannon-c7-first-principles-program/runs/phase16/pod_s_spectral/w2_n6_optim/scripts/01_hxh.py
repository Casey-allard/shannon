#!/usr/bin/env python3
r"""n=3 H and n=6 HxH sequential R_phi/R2 per-level table (product additivity)."""
import itertools, json, sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; sys.path.insert(0,str(HERE)); import seq_lib
coords=list(itertools.product(range(7),repeat=3)); H=[a*49+b*7+c for a,b,c in coords if (a+2*b+c*0)%7==0] if False else [a*49+b*7+c for a,b,c in coords if (a+2*b+3*c)%7==0]
pH=np.zeros(343); pH[H]=1/49
r3=seq_lib.summarize(pH)
rows6=[]
for block in range(2):
    for row in r3['rows']:
        rr=dict(row); rr['level']=block*3+row['i']; rr['block']=block; rows6.append(rr)
out={'H_n3':r3,'HxH_n6':{'rows':rows6,'Ephi':2*r3['Ephi'],'Eneg':2*r3['Eneg'],'EH':2*r3['EH'],'target':2*r3['target'],'Rphi':2*r3['Rphi'],'R2':2*r3['R2'],'c':r3['c'],'c2':r3['c2'],'m':r3['m']**2}}
with open(OUT/'01_hxh_n6.json','w') as f: json.dump(out,f,indent=2)
print('H n3 Rphi',r3['Rphi'],'R2',r3['R2']); print('HxH Rphi',2*r3['Rphi'],'R2',2*r3['R2'],'target',2*r3['target'],'Ephi',2*r3['Ephi'],'EH',2*r3['EH'])
for rr in rows6: print('level',rr['level'],'Ephi',rr['E_phi'],'Eneg',rr['E_neglnC'],'Eadj',rr['E_adj'],'C',rr['C_min'],rr['C_max'])
