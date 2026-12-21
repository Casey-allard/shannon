import json, math, time, numpy as np
from vbp_core import *
V,A=conflict_matrix(2)
rows=json.load(open('outputs/random_search.json'))
non=[r for r in rows if abs(r['theta_w']-r['alpha_w_N1'])>1e-4]
out=[]
for r in non:
    blocks=r['blocks']; s=len(blocks); w=r['w']
    C=np.zeros((s,s),dtype=bool)
    for i in range(s):
        C[i,i]=True
        for j in range(i+1,s):
            if any(A[x,y] for x in blocks[i] for y in blocks[j]): C[i,j]=C[j,i]=True
    t=time.time(); v2,res,n,ne=strong_mwis(w,C,2,time_limit=120); dt=time.time()-t
    rec={'s':s,'w':w,'theta_w':r['theta_w'],'theta_root':r['theta_root'],'alpha_w_N1':r['alpha_w_N1'],
         'N2':v2,'N2_root':(v2**(1/4) if v2 else None),'time2':round(dt,1),'nverts2':n,'nedges2':ne,'status2':getattr(res,'status',None)}
    out.append(rec)
    print("s",s,"th",round(r['theta_w'],6),"alpha",r['alpha_w_N1'],"N2",v2,"root",(round(rec['N2_root'],6) if rec['N2_root'] else None),"n",n,"edges",ne,"t",round(dt,1),flush=True)
with open('outputs/nontight_eval.json','w') as f: json.dump(out,f,indent=1)
