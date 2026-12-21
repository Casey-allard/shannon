#!/usr/bin/env python3
"""Independent Fourier/LP computation of theta, Schrijver theta', complement theta for Q and Q^2.
Implements translation-invariant circulant SDP reduction over Z7^d as a standalone LP,
and an independent symmetry reduction under Aut_lin(Q) wr S2 for Q^2.
"""
import itertools, json, math, os, sys, time
import numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import qh_core as Q
P=7

def build_S2():
    S,A=Q.build((1,2,3)); T=set(S)|{(0,0)}
    S2=set()
    for a in T:
        for b in T:
            if a==(0,0) and b==(0,0): continue
            S2.add((a[0],a[1],b[0],b[1]))
    return S, S2

def fourier_lp(d,S,schrijver=False,complement=False,verbose=True):
    """Direct full-space LP on Z7^d."""
    verts=list(itertools.product(range(7),repeat=d)); N=len(verts); idx={v:i for i,v in enumerate(verts)}
    S=set(tuple(s) for s in S)
    T=set(verts)-{(0,)*d}-S if complement else set(S)
    reps=[]; seen=set()
    for s in T:
        neg=tuple((-x)%7 for x in s)
        if s in seen: continue
        seen.add(s); seen.add(neg); reps.append(s)
    # C[chi, x] = cos(2pi chi.x/7)
    arr=np.array(verts,dtype=np.int64)
    C=np.empty((N,N),dtype=np.float64)
    t0=time.time()
    for i in range(N):
        dots=(arr@arr[i])%P
        C[i]=np.cos(2*np.pi*dots/P)
    if verbose: print(f'  C built {N}x{N} in {time.time()-t0:.1f}s',flush=True)
    rows=[np.ones(N)]+[C[idx[s]] for s in reps]
    Aeq=np.array(rows); beq=np.zeros(Aeq.shape[0]); beq[0]=1.0
    c=np.zeros(N); c[0]=-N
    A_ub=-C if schrijver else None; b_ub=np.zeros(N) if schrijver else None
    t0=time.time()
    res=linprog(c,A_ub=A_ub,b_ub=b_ub,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method='highs')
    val=-res.fun if res.success else None
    out={'d':d,'N':N,'degree':len(T),'schrijver':schrijver,'complement':complement,'status':int(res.status),'value':float(val) if val is not None else None,'seconds':round(time.time()-t0,2),'message':str(res.message)}
    if res.x is not None:
        f=(C@res.x)/N; out['min_f']=float(f.min()); out['max_f']=float(f.max()); out['min_F']=float(res.x.min())
    if verbose: print(' ',{k:v for k,v in out.items() if k!='message'},flush=True)
    return out

def lin_aut_group(S):
    S=set(S); mats=[]
    for a,b,c,d in itertools.product(range(P),repeat=4):
        if (a*d-b*c)%P==0: continue
        if all(((a*x+b*y)%P,(c*x+d*y)%P) in S for x,y in S): mats.append((a,b,c,d))
    return mats

def invT(g):
    a,b,c,d=g; det=(a*d-b*c)%P; inv=pow(det,-1,P)
    # inverse transpose of [[a,b],[c,d]]: (1/det)[[d,-c],[-b,a]]
    return (d*inv%P, (-c)*inv%P, (-b)*inv%P, a*inv%P)

def act(g,v):
    a,b,c,d=g; return ((a*v[0]+b*v[1])%P,(c*v[0]+d*v[1])%P)

def orbits(elements,gens):
    seen=set(); orbs=[]
    for e in elements:
        if e in seen: continue
        stack=[e]; seen.add(e); orb=[]
        while stack:
            u=stack.pop(); orb.append(u)
            for f in gens:
                w=f(u)
                if w not in seen: seen.add(w); stack.append(w)
        orbs.append(orb)
    return orbs

def fourier_lp_orbit_Q2(schrijver=False,verbose=True):
    """Independent symmetry-reduced LP for Q^2 using Aut_lin(Q) wr S2 orbits on characters."""
    S,S2=build_S2(); mats=lin_aut_group(S)
    verts=list(itertools.product(range(7),repeat=4))
    gens=[]
    for g in mats:
        gt=invT(g) # contragredient = (g^{-1})^T
        for factor in (0,1):
            def f(v,gt=gt,factor=factor):
                if factor==0:
                    a=act(gt,(v[0],v[1])); return (a[0],a[1],v[2],v[3])
                else:
                    a=act(gt,(v[2],v[3])); return (v[0],v[1],a[0],a[1])
            gens.append(f)
    gens.append(lambda v:(v[2],v[3],v[0],v[1]))
    orbs=orbits(verts,gens); sizes=np.array([len(o) for o in orbs],dtype=float)
    char_orb={ch:i for i,o in enumerate(orbs) for ch in o}
    # S2 reps mod +-
    seen=set(); reps=[]
    for s in S2:
        neg=tuple((-x)%7 for x in s)
        if s in seen: continue
        seen.add(s); seen.add(neg); reps.append(s)
    def cosdot(a,b): return math.cos(2*math.pi*(sum(a[i]*b[i] for i in range(4))%7)/7)
    # edge rows: sum_{chi in orb} cos(chi.s)
    E=np.zeros((len(reps),len(orbs)))
    for ii,s in enumerate(reps):
        for oi,orb in enumerate(orbs):
            E[ii,oi]=sum(cosdot(ch,s) for ch in orb)
    vgens=[] # vertex orbits same as characters since group action orthogonally equivalent? Just build vertex action directly
    for g in mats:
        for factor in (0,1):
            def f(v,g=g,factor=factor):
                if factor==0:
                    a=act(g,(v[0],v[1])); return (a[0],a[1],v[2],v[3])
                else:
                    a=act(g,(v[2],v[3])); return (v[0],v[1],a[0],a[1])
            vgens.append(f)
    vgens.append(lambda v:(v[2],v[3],v[0],v[1]))
    vorbs=orbits(verts,vgens); vreps=[o[0] for o in vorbs]
    Fm=np.zeros((len(vorbs),len(orbs)))
    for ii,x in enumerate(vreps):
        for oi,orb in enumerate(orbs):
            Fm[ii,oi]=sum(cosdot(ch,x) for ch in orb)
    Aeq=np.vstack([sizes[None,:],E]); beq=np.zeros(Aeq.shape[0]); beq[0]=1.0
    c=np.zeros(len(orbs)); c[char_orb[(0,0,0,0)]]=-2401.0
    A_ub=-Fm if schrijver else None; b_ub=np.zeros(len(vorbs)) if schrijver else None
    res=linprog(c,A_ub=A_ub,b_ub=b_ub,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*len(orbs),method='highs')
    return {'lin_aut_order':len(mats),'num_char_orbits':len(orbs),'num_vertex_orbits':len(vorbs),'orbit_sizes':sorted(len(o) for o in orbs),'S2_size':len(S2),'num_reps':len(reps),'schrijver':schrijver,'status':int(res.status),'value':float(-res.fun) if res.success else None,'message':str(res.message)}

def main():
    out={}
    S,A=Q.build((1,2,3)); S0=set(S)-{(0,0)}
    out['Q1_theta_fourier']=fourier_lp(2,S0)
    out['Q1_theta_prime_fourier']=fourier_lp(2,S0,schrijver=True)
    out['Q1_complement_fourier']=fourier_lp(2,S0,complement=True)
    S,S2=build_S2()
    out['Q2_theta_orbit']=fourier_lp_orbit_Q2(False)
    out['Q2_theta_prime_orbit']=fourier_lp_orbit_Q2(True)
    with open(os.path.join(OUT,'qh_fourier_indep.json'),'w') as fh: json.dump(out,fh,indent=1)
    print('WROTE',flush=True)
if __name__=='__main__': main()
