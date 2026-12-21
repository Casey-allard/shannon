import itertools, json, sys, time
import numpy as np
from fractions import Fraction as F
sys.path.insert(0, '.')
from msquad_core import exact_q, graph6_string, strong_product, cycle, complement, path, from_graph6
from enum_small import unlabeled

C=4.0/7.0

def q_num(A, starts=24, iters=1200, seed=1, extra=None):
    n=len(A)
    M=np.eye(n)+C*np.array(A,dtype=float)
    rng=np.random.default_rng(seed)
    cols=[]
    if extra is not None:
        for v in extra: cols.append(np.array(v,dtype=float))
    cols.append(np.ones(n)/n)
    for i in range(min(n,5)):
        v=np.zeros(n); v[i]=1; cols.append(v)
    while len(cols)<starts:
        cols.append(rng.dirichlet(np.ones(n)))
    X=np.stack(cols[:starts],axis=1)
    L=float(np.linalg.eigvalsh(M)[-1])+1e-12
    for it in range(iters):
        Y=X-(M@X)/L
        U=np.sort(Y,axis=0)[::-1]; css=np.cumsum(U,axis=0); r=np.arange(1,n+1)[:,None]
        cond=U>(css-1.0)/r; rho=np.maximum(cond.sum(axis=0)-1,0)
        theta=(css[rho,np.arange(Y.shape[1])]-1.0)/(rho+1.0)
        Xn=np.maximum(Y-theta[None,:],0.0)
        if it%50==0 and np.max(np.abs(Xn-X))<1e-14:
            X=Xn; break
        X=Xn
    vals=np.einsum('ij,ij->j',X,M@X)
    j=int(np.argmin(vals))
    return float(vals[j]), X[:,j]

def phi_val(G, phi_val_G=None):
    pass

if __name__=='__main__':
    t0=time.time()
    graphs=[]  # (name, A, qF)
    for n in range(1,6):
        for A in unlabeled(n):
            q,_,_=exact_q(A)
            graphs.append({'name':f'n{n}_{graph6_string(A)}','A':A,'n':n,'q':q})
    # extras
    extras={'C6':cycle(6),'C7':cycle(7),'Cbar7':complement(cycle(7)),'P6':path(6),'C5':cycle(5),'P5':path(5),'P4':path(4),'K33':None}
    # C6/P6/C7/Cbar7/P5/P4 already included for n<=5 except C6,C7,Cbar7,P6
    for nm in ['C6','C7','Cbar7','P6']:
        A=extras[nm]
        q,_,_=exact_q(A)
        graphs.append({'name':nm,'A':A,'n':len(A),'q':q})
    print('graphs',len(graphs),'exact q time %.1f'%(time.time()-t0))
    # limit: all pairs with nG*nH <= 25 and nG<=5,nH<=5, plus any with one of C6,C7,Cbar7,P6 and other n<=4 (product<=28)
    small=[g for g in graphs if g['n']<=5]
    special=[g for g in graphs if g['n']>5]
    pairs=[]
    for i in range(len(small)):
        for j in range(i,len(small)):
            pairs.append((small[i],small[j]))
    for sp in special:
        for g in graphs:
            if g['n']<=4:
                pairs.append((sp,g))
    print('pairs to scan',len(pairs))
    hits=[]; near=[]
    t=time.time()
    for idx,(G,H) in enumerate(pairs):
        A=strong_product(G['A'],H['A'])
        qest,x=q_num(A, starts=20, iters=800, seed=1000+idx)
        qGH=float(G['q']*H['q'])
        gap=qest-qGH
        if gap < -1e-7:
            hits.append((G['name'],H['name'],G['n'],H['n'],float(G['q']),float(H['q']),qGH,qest,gap,x.tolist()))
            print('HIT',hits[-1][:9], flush=True)
        elif gap < 1e-4:
            near.append((gap,G['name'],H['name'],qGH,qest))
        if (idx+1)%200==0:
            print('scanned',idx+1,'hits',len(hits),'time %.1f'%(time.time()-t), flush=True)
    print('DONE hits',len(hits),'near',len(near),'time %.1f'%(time.time()-t))
    near.sort()
    print('closest near:')
    for n in near[:10]: print('TIE',n)
    pos=[n for n in near if n[0]>1e-8]
    print('smallest positive gaps:')
    for n in pos[:40]: print(n)
    with open('pair_scan_hits.json','w') as f: json.dump({'hits':hits,'near':near},f,indent=1,default=str)
