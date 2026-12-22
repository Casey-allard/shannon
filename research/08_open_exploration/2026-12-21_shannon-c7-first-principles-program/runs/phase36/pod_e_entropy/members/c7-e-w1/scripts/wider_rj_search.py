#!/usr/bin/env python3
"""Phase-22: wider random search for below-H/negative R_J; product minima table."""
import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from entropy_lib import tensor_W, adj_count_matrix, OUT, U1, THETA, states
from fast_rj import fast_metrics
from optimize_rj import build_face
from entropy_lib import pstar_numpy

def main():
    out={}; rng=np.random.default_rng(2201)
    # n2 wider SLSQP RJ only
    n=2; N,W,A,B,p0=build_face(n); dim=B.shape[1]
    with open(OUT/'n2_minimizers.json') as f: J=json.load(f)
    p2=np.array([o for o in J if abs(o['s']-U1)<1e-12][0]['p']); best=(fast_metrics(p2,U1,n,W=W,A=A)['RJ'],'p2',p2.copy())
    starts=[p0,p2]
    for t in range(20):
        y=rng.standard_normal(dim); y*=rng.random()*0.1/max(np.linalg.norm(y),1e-12); pv=p0+B@y
        if pv.min()>=0: starts.append(pv)
    for idx,ps in enumerate(starts):
        y0=B.T@(ps-p0)
        def obj(y):
            p=p0+B@y
            if p.min()<-1e-9: return 1e3+1e4*(-p.min())
            p=np.maximum(p,0); p=p/p.sum(); return fast_metrics(p,U1,n,W=W,A=A)['RJ']
        try:
            res=minimize(obj,y0,method='SLSQP',constraints=[{'type':'ineq','fun':lambda y:p0+B@y,'jac':lambda y:B}],options={'maxiter':120,'ftol':1e-10})
            praw=p0+B@res.x
            if praw.min()<-1e-9: continue
            p=np.maximum(praw,0); p=p/p.sum(); v=fast_metrics(p,U1,n,W=W,A=A)['RJ']
            if v<best[0]: best=(v,'SLSQP%d'%idx,p.copy())
        except Exception: pass
    out['n2']={'min_RJ':float(best[0]),'at':best[1],'n_starts':len(starts),'known_p2':float(fast_metrics(p2,U1,n,W=W,A=A)['RJ']),'minp':float(best[2].min()),'best_p':[float(x) for x in best[2]]}
    print('n2 wider min',out['n2'],flush=True)
    # n3 mixtures + kernel directions
    u=U1; den=5-u-u*u; p1=np.zeros(7); p1[0]=1/den; p1[1]=p1[2]=(1-u)/den; p1[3]=1/den; p1[5]=(1+u-u*u)/den
    S=states(3); Hidx=[i for i,x in enumerate(S) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
    Hidx2=[i for i,x in enumerate(S) if (x[0]+2*x[1]+4*x[2])%7==0]; pH2=np.zeros(343); pH2[Hidx2]=1/49
    p13=np.kron(p1,np.kron(p1,p1))
    with open(OUT/'n2_minimizers.json') as f: J2=json.load(f); p2u=np.array([o for o in J2 if abs(o['s']-u)<1e-12][0]['p']); p1p2=np.kron(p1,p2u)
    W3=tensor_W(u,3); A3=adj_count_matrix(3).astype(float); base=[pH,p13,p1p2,np.ones(343)/343,pH2]
    bm=fast_metrics(pH,u,3,W=W3,A=A3)['RJ']; best3=(bm,'H',pH)
    for t in range(1200):
        w=rng.dirichlet(np.ones(len(base))*0.5); p=w@np.array(base); r=fast_metrics(p,u,3,W=W3,A=A3)['RJ']
        if r<best3[0]: best3=(r,'mix%d'%t,p)
    # kernel directions from H
    R=W3-(THETA**(-3))*np.ones((343,343)); ev,evec=np.linalg.eigh(R); ker=[evec[:,i] for i in range(343) if abs(ev[i])<1e-8]; one=np.ones(343)/math.sqrt(343); Bk=[]
    for v in ker:
        v=v-one*(one@v)
        for b in Bk: v=v-b*(b@v)
        nv=np.linalg.norm(v)
        if nv>1e-7: Bk.append(v/nv)
    Bk=np.array(Bk).T
    for t in range(200):
        y=rng.standard_normal(Bk.shape[1]); d=Bk@y; neg=d<0; epsmax=np.min(-pH[neg]/d[neg]) if np.any(neg) else 1.0
        for frac in [0.05,0.25,0.5,0.9,0.99]:
            p=pH+frac*epsmax*d
            if p.min()<-1e-12: continue
            r=fast_metrics(p,u,3,W=W3,A=A3)['RJ']
            if r<best3[0]: best3=(r,'kern%d'%t,p)
    out['n3']={'min_RJ':float(best3[0]),'at':best3[1],'H_RJ':float(bm),'n_mixtures':1200,'n_dirs':200}
    print('n3 wider min',out['n3'],flush=True)
    # known P4-6 products and n4 products values from Phase17/18
    out['products']={'p1^4':0.81999961,'p2^2':0.46939306,'S20^2':0.38677742,'p1^2xp2':0.64469634,'HxH_n6':0.16250242,'H^3':0.24375363,'p1^5':1.02499952,'p1^6':1.22999942,'p2^3':0.70408959,'p1^2xp2^2':0.87939287,'Hxp1':0.28625111,'Hxp2':0.31594774,'min_per_n_H':0.02708374,'min_value_H':0.08125121}
    with open(OUT/'wider_rj_search.json','w') as f: json.dump(out,f,indent=1)
    print('wrote')
if __name__=='__main__': main()
