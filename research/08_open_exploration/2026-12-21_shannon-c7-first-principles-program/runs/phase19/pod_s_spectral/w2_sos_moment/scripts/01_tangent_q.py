#!/usr/bin/env python3
r"""Compute C_full, target, R_full and tangent lower bound Q_{C0} on n=3 P3 candidates; optimize C0."""
import itertools, json, math, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parents[3]/"phase16/pod_s_spectral/w2_n6_optim/scripts")); import seq_lib
U1=seq_lib.U1; TH=seq_lib.TH; m=TH**(-3)
M=np.zeros((7,7))
for i in range(7): M[i,i]=1.0; M[i,(i+1)%7]=U1; M[i,(i-1)%7]=U1
W=np.kron(np.kron(M,M),M)
def stats(p):
    p=np.asarray(p,float); r=seq_lib.summarize(p); mm=r['m']
    # row collision C_x = sum_y (p_y W_xy / m)^2 ; C_full = sum_x p_x C_x
    K=(p[None,:]*W)/mm; Cx=np.sum(K*K,axis=1); Cf=float(p@Cx)
    target=r['target']; Rfull=-math.log(Cf)-target; R2=r['R2']; Rphi=r['Rphi']
    return {'C_full':Cf,'target':target,'R_full':Rfull,'R2':R2,'Rphi':Rphi,'m':mm,'support':int((p>1e-9).sum())}
def build_A():
    N=343; coords=list(itertools.product(range(7),repeat=3)); B=[0,1,2,5,6]
    freqs=[f for f in itertools.product(B,repeat=3) if any(f)]; seen=set(); pairs=[]
    for f in freqs:
        neg=tuple((-x)%7 for x in f); key=tuple(sorted([f,neg]))
        if key in seen: continue
        seen.add(key); pairs.append(f)
    rows=[[1.0]*N]
    for k in pairs:
        cr=np.empty(N); sr=np.empty(N)
        for i,c in enumerate(coords):
            ang=2*math.pi*sum(k[j]*c[j] for j in range(3))/7; cr[i]=math.cos(ang); sr[i]=math.sin(ang)
        rows.append(cr); rows.append(sr)
    return np.array(rows),np.array([1.0]+[0.0]*(len(rows)-1))
coords=list(itertools.product(range(7),repeat=3)); H=[a*49+b*7+c for a,b,c in coords if (a+2*b+3*c)%7==0]
pH=np.zeros(343); pH[H]=1/49
den=5-U1-U1*U1; aa=1/den; bb=(1-U1)/den; cc=(1+U1-U1*U1)/den
p1=np.zeros(7); p1[[0,1,2,3,5]]=[aa,bb,bb,aa,cc]; p13=np.kron(np.kron(p1,p1),p1)
pts={'H':pH,'uniform':np.ones(343)/343,'p1^3':p13}
A,b=build_A(); rng=np.random.default_rng(19)
for it in range(30):
    c=rng.normal(size=343); res=linprog(-c,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
    if not res.success: continue
    p=res.x; p[p<1e-12]=0; p=p/p.sum(); pts['rand%02d'%it]=p
# add mixtures H/random and uniform/random
ks=list(pts.keys()); allstats={k:stats(v) for k,v in pts.items()}
for t in [0.1,0.5,0.9]:
    for nm in ['p1^3','uniform']:
        if nm in pts: allstats['H_%s_t%g'%(nm,t)]=stats((1-t)*pH+t*pts[nm])
out={'m':m,'theta':TH,'points':allstats}
# optimize C0 on grid: Q=m^2*(1-ln C0)- (m^2/C0)*C_num - target, where C_num = m^2*C_full
# tangent LB = Q/m^2 = 1-ln C0 - C_full/C0 - target
C0s=np.linspace(0.05,1.0,951); best=(-1e9,None); vals=[]
for C0 in C0s:
    lb=min(1-math.log(C0)-r['C_full']/C0-r['target'] for r in allstats.values())
    if lb>best[0]: best=(float(lb),float(C0))
out['best_minimax_tangent_LB']={'value':best[0],'C0':best[1]}
C0=best[1]
out['tangent_values_at_bestC0']={k:{'C_full':r['C_full'],'target':r['target'],'R_full':r['R_full'],'tangent_LB':1-math.log(C0)-r['C_full']/C0-r['target'],'Q_over_m2':1-math.log(C0)-r['C_full']/C0-r['target']} for k,r in allstats.items()}
out['min_tangent_LB']=min(v['tangent_LB'] for v in out['tangent_values_at_bestC0'].values())
with open(OUT/'01_tangent_q.json','w') as f: json.dump(out,f,indent=2)
for k in ['H','uniform','p1^3']: print(k,allstats[k])
print('best minimax LB',best)
print('min tangent at best',out['min_tangent_LB'],'worst',min(out['tangent_values_at_bestC0'].items(),key=lambda kv:kv[1]['tangent_LB']))
