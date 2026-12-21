#!/usr/bin/env python3
r"""Evaluate R_phi/R2 on P2 face (u1) random LP vertices; compare per-coordinate to H n3."""
import itertools, json, math, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; sys.path.insert(0,str(HERE)); import seq_lib
U1=seq_lib.U1
def build_A2():
    N=49; coords=list(itertools.product(range(7),repeat=2)); B=[0,1,2,5,6]
    freqs=[f for f in itertools.product(B,repeat=2) if any(f)]
    seen=set(); pairs=[]
    for f in freqs:
        neg=tuple((-x)%7 for x in f); key=tuple(sorted([f,neg]))
        if key in seen: continue
        seen.add(key); pairs.append(f)
    rows=[[1.0]*N]
    for k in pairs:
        cr=[]; sr=[]
        for c in coords:
            ang=2*math.pi*sum(k[j]*c[j] for j in range(2))/7
            cr.append(math.cos(ang)); sr.append(math.sin(ang))
        rows.append(cr); rows.append(sr)
    return np.array(rows),np.array([1.0]+[0.0]*(len(rows)-1))
M=np.zeros((7,7))
for i in range(7): M[i,i]=1.0; M[i,(i+1)%7]=U1; M[i,(i-1)%7]=U1
W2=np.kron(M,M)
import functools
@functools.lru_cache(maxsize=None)
def phi(Cr): return seq_lib._phi_round(Cr)
def seq2(p):
    p=np.asarray(p,float); m=float(p@(W2@p)); Q=(p[:,None]*p[None,:]*W2)/m; rows=[]
    for i in range(2):
        pref_count=7**i; seg_len=7**(2-i); fut=7**(2-i-1); eH=eC=ephi=eneg=ediag=eadj=0.0
        for xi in range(49):
            px=p[xi]
            if px<=1e-15: continue
            row=Q[xi,:]; xd=[xi//7,xi%7]
            for pref in range(pref_count):
                sl=row[pref*seg_len:(pref+1)*seg_len]; Ppref=float(sl.sum())
                if Ppref<=1e-15: continue
                dist=sl.reshape(7,fut).sum(axis=1)/Ppref; C=float(np.sum(dist*dist)); Hq=seq_lib.entropy(dist)
                w=Ppref; eH+=w*Hq; eC+=w*C; ephi+=w*seq_lib.phi7(C); eneg+=w*(-math.log(C)); diag=float(dist[xd[i]]); ediag+=w*diag; eadj+=w*(1-diag)
        rows.append(dict(i=i,E_H=eH,E_C=eC,E_phi=ephi,E_neglnC=eneg,E_diag=ediag,E_adj=eadj))
    target=sum(r['E_adj'] for r in rows)*math.log(1/U1)
    return {'rows':rows,'m':m,'target':target,'Ephi':sum(r['E_phi'] for r in rows),'Eneg':sum(r['E_neglnC'] for r in rows),'Rphi':sum(r['E_phi'] for r in rows)-target,'R2':sum(r['E_neglnC'] for r in rows)-target}
A,b=build_A2(); rng=np.random.default_rng(2); recs=[]; t0=time.time()
for it in range(120):
    c=rng.normal(size=49) if it%2==0 else rng.choice([-1.,0.,1.],size=49)
    res=linprog(-c,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
    if not res.success: continue
    p=res.x; p[p<1e-12]=0; p=p/p.sum(); r=seq2(p); recs.append({'Rphi':r['Rphi'],'R2':r['R2'],'c':r['Rphi']/2,'c2':r['R2']/2,'support':int((p>1e-9).sum())})
best=min(recs,key=lambda z:z['Rphi']); best2=min(recs,key=lambda z:z['R2'])
out={'n':2,'samples':len(recs),'best_Rphi':best,'best_R2':best2,'H_n3_per_coord':{'c':0.050830220984598475,'c2':0.027083737029550803},'seconds':round(time.time()-t0,1),'top5':sorted(recs,key=lambda z:z['Rphi'])[:5]}
with open(OUT/'03_p2_search.json','w') as f: json.dump(out,f,indent=2)
print('samples',len(recs),'bestRphi',best,'bestR2',best2,'time',round(time.time()-t0,1))
