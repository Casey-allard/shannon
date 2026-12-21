import numpy as np, cvxpy as cp, random, math, time
from scipy.optimize import linprog
import gadget_tools as GT

def theta(A):
    nn=A.shape[0]; X=cp.Variable((nn,nn), symmetric=True); ed=GT.edges(A)
    cons=[X>>0, cp.trace(X)==1]
    if ed:
        r=np.array([i for i,_ in ed]); c=np.array([j for _,j in ed]); cons.append(X[r,c]==0)
    p=cp.Problem(cp.Maximize(cp.sum(X)),cons); p.solve(solver=cp.CLARABEL, verbose=False); return float(p.value)

def maximal_cliques(A):
    nn=A.shape[0]; nbr=[0]*nn
    for i in range(nn):
        for j in range(nn):
            if A[i,j]: nbr[i]|=1<<j
    out=[]
    def bk(R,P,X):
        if not P and not X:
            out.append(tuple(i for i in range(nn) if R>>i&1)); return
        ux=P|X; best_u=-1; best_cnt=-1; u=ux
        while u:
            b=u&-u; v=b.bit_length()-1; cnt=(P&nbr[v]).bit_count()
            if cnt>best_cnt: best_cnt,best_u=cnt,v
            u&=~b
        cand=P&~nbr[best_u] if best_u>=0 else P
        while cand:
            b=cand&-cand; v=b.bit_length()-1
            bk(R|b,P&nbr[v],X&nbr[v]); P&=~b; X|=b; cand&=~b
    bk(0,(1<<nn)-1,0); return out

def chibar_f(A):
    nn=A.shape[0]; cl=maximal_cliques(A)
    M=np.zeros((nn,len(cl)))
    for k,C in enumerate(cl):
        for v in C: M[v,k]=1.0
    res=linprog(np.ones(len(cl)), A_ub=-M, b_ub=-np.ones(nn), bounds=(0,None), method='highs')
    return float(res.fun) if res.success else None

def rand_graph(n,p,rng):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n):
        for j in range(i+1,n):
            if rng.random()<p: A[i,j]=A[j,i]=True
    return A

rng=random.Random(12345)
C7=GT.cycle(7)
maxerr={'join':0,'union':0,'lex':0}
cberr={'join':0,'union':0,'lex':0}
for trial in range(6):
    n=rng.randint(3,5); m=rng.randint(3,5)
    A=rand_graph(n,rng.choice([0.25,0.5,0.75]),rng)
    B=rand_graph(m,rng.choice([0.25,0.5,0.75]),rng)
    tA,tB=theta(A),theta(B)
    tj=theta(GT.join(A,B)); tu=theta(GT.disjoint_union(A,B)); tl=theta(GT.lex(A,B))
    e1=abs(tj-max(tA,tB)); e2=abs(tu-(tA+tB)); e3=abs(tl-tA*tB)
    maxerr['join']=max(maxerr['join'],e1); maxerr['union']=max(maxerr['union'],e2); maxerr['lex']=max(maxerr['lex'],e3)
    cA,cB=chibar_f(A),chibar_f(B)
    cj=chibar_f(GT.join(A,B)); cu=chibar_f(GT.disjoint_union(A,B)); cl=chibar_f(GT.lex(A,B))
    cberr['join']=max(cberr['join'],abs(cj-max(cA,cB)))
    cberr['union']=max(cberr['union'],abs(cu-(cA+cB)))
    cberr['lex']=max(cberr['lex'],abs(cl-cA*cB))
    print(f"trial{trial}: theta join err {e1:.2e} union {e2:.2e} lex {e3:.2e} | cbf join {abs(cj-max(cA,cB)):.2e} union {abs(cu-(cA+cB)):.2e} lex {abs(cl-cA*cB):.2e}")
print('max theta errs',maxerr)
print('max cbf errs',cberr)
# some specific lex tests with non-VT
P3=GT.path(3); C5=GT.cycle(5)
print('C5[P3]',theta(GT.lex(C5,P3)), 'expected',theta(C5)*theta(P3))
print('Cbar7[P6]',theta(GT.lex(GT.complement(C7),GT.path(6))), 'expected',theta(GT.complement(C7))*theta(GT.path(6)))
