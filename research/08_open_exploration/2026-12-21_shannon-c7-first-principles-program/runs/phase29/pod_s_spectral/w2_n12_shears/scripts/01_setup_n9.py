#!/usr/bin/env python3
r"""Build/validate the five K9 starting bases and their n9 direct values."""
import json,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; sys.path.insert(0,str(HERE)); import trie_lib as T
R2rows=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
Rphirows=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]
L9=[0,0,0,0,0,0,1,2,3]; leadv1=[1,1,2,4,6,4]; leadv2=[5,3,2,1,5,6]; Kstar1=[4,2,1,4,3,0]; Kstar2=[4,3,1,1,0,2]
embed9=lambda v:list(v)+[0,0,0]
cands={'bestR2':R2rows,'bestRphi':Rphirows,'leadK6_plus_L':[embed9(leadv1),embed9(leadv2),L9],'Kstar_plus_L':[embed9(Kstar1),embed9(Kstar2),L9],'three_lines':[[1,2,3,0,0,0,0,0,0],[0,0,0,1,2,3,0,0,0],L9]}
out={}
for nm,rows in cands.items():
    D9=T.D_kernel(rows,9); piv,free=T.free_coords(rows,9); r9=T.eval_D(D9)
    out[nm]={'rows':rows,'hitting':T.hitting(rows,9),'D9size':len(D9),'piv':piv,'free':free,'n9_direct':r9}
with open(OUT/'01_setup_n9.json','w') as f: json.dump(out,f,indent=2)
print({k:{'D9':v['D9size'],'R2':v['n9_direct']['R2'],'Rphi':v['n9_direct']['R_phi']} for k,v in out.items()})
