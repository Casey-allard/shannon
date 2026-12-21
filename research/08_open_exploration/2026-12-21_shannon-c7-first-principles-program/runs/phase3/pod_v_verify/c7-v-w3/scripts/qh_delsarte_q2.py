#!/usr/bin/env python3
"""Independent full-space Delsarte LP for Q and Q^2 (abelian Cayley graphs on Z7^2/Z7^4).
max 1+sum mult*a_g s.t. a_g>=0 supported on nonzero nonedges, 1+sum mult*a_g*cos(chi.g)>=0 all chars.
"""
import sys,os,json,itertools,math,time
import numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); sys.path.insert(0,HERE)
import qh_core as Q
P=7
def build_S2():
    S,A=Q.build((1,2,3)); T=set(S)|{(0,0)}; S2=set()
    for a in T:
        for b in T:
            if a==(0,0) and b==(0,0): continue
            S2.add((a[0],a[1],b[0],b[1]))
    return S,S2
def delsarte(d):
    verts=list(itertools.product(range(7),repeat=d)); N=len(verts); idx={v:i for i,v in enumerate(verts)}
    if d==2:
        S,_=Q.build((1,2,3)); T=set(S)-{(0,0)}; T=set(T)
    else:
        _,S2=build_S2(); T=set(S2)
    arr=np.array(verts,dtype=np.int64); C=np.empty((N,N),dtype=np.float64); t0=time.time()
    for i in range(N):
        dots=(arr@arr[i])%P; C[i]=np.cos(2*np.pi*dots/P)
    print('C built',time.time()-t0,flush=True)
    allowed=[g for k,g in enumerate(verts) if k!=0 and tuple(g) not in T]
    seen=set(); pairs=[]; mult=[]
    for g in allowed:
        ng=tuple((-x)%7 for x in g)
        if g in seen: continue
        if ng==g: pairs.append((g,None)); mult.append(1); seen.add(g)
        else: pairs.append((g,ng)); mult.append(2); seen.add(g); seen.add(ng)
    print('d',d,'N',N,'pairs',len(pairs),flush=True)
    # rows characters: row for character a: sum pair mult*a_pair*cos(a.g)
    Aub=np.empty((N,len(pairs)),dtype=np.float64); bub=np.ones(N)
    for pi,(g,ng) in enumerate(pairs):
        # cos(a.ng)=cos(-a.g)=cos(a.g), so use one representative with multiplicity mult
        col=C[:,idx[g]]
        Aub[:,pi]=-mult[pi]*col
    res=linprog([-m for m in mult],A_ub=Aub,b_ub=bub,bounds=[(0,None)]*len(pairs),method='highs')
    return {'d':d,'N':N,'pairs':len(pairs),'status':int(res.status),'value':float(1-res.fun) if res.fun is not None else None,'seconds':round(time.time()-t0,2),'message':str(res.message)}
out={}
out['Q1_delsarte_full']=delsarte(2)
out['Q2_delsarte_full']=delsarte(4)
with open(os.path.join(OUT,'qh_delsarte_q2.json'),'w') as fh: json.dump(out,fh,indent=1)
print(json.dumps(out,indent=1))
