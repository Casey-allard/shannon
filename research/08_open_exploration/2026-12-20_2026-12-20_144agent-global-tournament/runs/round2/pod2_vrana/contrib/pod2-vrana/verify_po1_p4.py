#!/usr/bin/env python3
"""Lead independent check: P4 co-homomorphism refutation of P2-W04-CLOSEDWALK-FCC."""
import numpy as np, json
from scipy.optimize import linprog
import sys

def path(n):
    A=np.zeros((n,n),dtype=int)
    for i in range(n-1): A[i,i+1]=A[i+1,i]=1
    return A

def cycle(n):
    A=np.zeros((n,n),dtype=int)
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=1
    return A

def alpha_exact(A):
    n=A.shape[0]; nbr=[0]*n
    for i in range(n):
        for j in range(n):
            if A[i,j]: nbr[i]|=1<<j
    best=0
    def rec(cand,size):
        nonlocal best
        if size+cand.bit_count()<=best: return
        if not cand: best=max(best,size); return
        c=cand
        while c:
            b=c&-c; v=b.bit_length()-1
            rec(cand & ~nbr[v] & ~b, size+1)
            cand &= ~b; c &= ~b
            if size+cand.bit_count()<=best: return
    rec((1<<n)-1,0); return best

def maximal_cliques(A):
    n=A.shape[0]; nbr=[0]*n
    for i in range(n):
        for j in range(n):
            if A[i,j]: nbr[i]|=1<<j
    out=[]
    def bk(R,P,X):
        if not P and not X: out.append([i for i in range(n) if R>>i&1]); return
        ux=P|X; bu=-1; bc=-1
        u=ux
        while u:
            b=u&-u; v=b.bit_length()-1
            cnt=(P&nbr[v]).bit_count()
            if cnt>bc: bc=cnt; bu=v
            u&=~b
        cand=P & ~nbr[bu] if bu>=0 else P
        while cand:
            b=cand&-cand; v=b.bit_length()-1
            bk(R|b,P&nbr[v],X&nbr[v]); P&=~b; X|=b; cand&=~b
    bk(0,(1<<n)-1,0); return out

def closed_walk_weights(A, exp=2.23):
    n=A.shape[0]; N=np.eye(n)+A
    N4=np.linalg.matrix_power(N,4); N5=np.linalg.matrix_power(N,5)
    c4=np.diag(N4).astype(float); c5=np.diag(N5).astype(float)
    w=(c4**3)/(c5**exp)
    return w,c4.astype(int),c5.astype(int)

def tau_frac_clique_cover(A,w):
    n=A.shape[0]; cliques=maximal_cliques(A); cliques=[c for c in cliques if c]
    M=np.zeros((n,len(cliques)))
    for k,C in enumerate(cliques):
        for v in C: M[v,k]=1.0
    b=1.0/w
    res=linprog(np.ones(len(cliques)), A_ub=-M, b_ub=-b, bounds=(0,None), method='highs')
    assert res.success
    return float(res.fun),cliques,res.x

def phi_fcc(A):
    w,c4,c5=closed_walk_weights(A)
    tau,cliques,y=tau_frac_clique_cover(A,w)
    al=alpha_exact(A)
    return max(al,tau), {'alpha':al,'tau':tau,'w':w.tolist(),'c4':c4.tolist(),'c5':c5.tolist(),'cliques':cliques,'y':y.tolist()}

if __name__=='__main__':
    P3=path(3); C4=cycle(4); P6=path(6); C7=cycle(7); Kbar2=np.zeros((2,2),dtype=int)
    out={}
    for name,A in [('Kbar2',Kbar2),('P3',P3),('C4',C4),('P6',P6),('C7',C7)]:
        ph,info=phi_fcc(A); out[name]={'phi':ph,'alpha':info['alpha'],'tau':info['tau'],'w':info['w'],'c4':info['c4'],'c5':info['c5']}
        print(name,'phi=%.12f alpha=%s tau=%.12f'%(ph,info['alpha'],info['tau']))
    print('P4 violations:')
    print(' P3<=Kbar2: phi(P3)=%.12f > phi(Kbar2)=%.12f => %s'%(out['P3']['phi'],out['Kbar2']['phi'],out['P3']['phi']>out['Kbar2']['phi']+1e-12))
    print(' C4<=Kbar2: phi(C4)=%.12f > phi(Kbar2)=%.12f => %s'%(out['C4']['phi'],out['Kbar2']['phi'],out['C4']['phi']>out['Kbar2']['phi']+1e-12))
    print(' P6<=C7: phi(P6)=%.12f > phi(C7)=%.12f => %s'%(out['P6']['phi'],out['C7']['phi'],out['P6']['phi']>out['C7']['phi']+1e-12))
    with open('contrib/pod2-vrana/verify_po1_p4.json','w') as f: json.dump(out,f,indent=1)
