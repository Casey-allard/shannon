import sys, itertools, math, time
sys.path.insert(0,'../../shared')
import numpy as np
import graphlib as gl
from enumerate_holes import enumerate_induced_cycles
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

def lp_value(A, model):
    n=A.shape[0]
    om=gl.omega_exact(A); al=gl.alpha_exact(A)
    cl=gl.maximal_cliques(A)
    cons=[]; rhs=[]
    for C in cl:
        cons.append(C); rhs.append(1.0)
    for L in (5,7):
        if n>=L:
            hs=enumerate_induced_cycles(A,L)
            w=model(L,n,om,al)
            if w is not None:
                cons.extend(hs); rhs.extend([w]*len(hs))
    rows=[];cols=[]
    for r,C in enumerate(cons):
        rows.extend([r]*len(C)); cols.extend(C)
    M=coo_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(cons),n)).tocsr()
    res=linprog(-np.ones(n),A_ub=M,b_ub=np.array(rhs),bounds=[(0,None)]*n,method='highs')
    if not res.success: return None,om,al
    return -res.fun,om,al

def model_factory(p=1.1,nu5=1.3,nu7=1.09):
    c0=(3/7)*nu7
    def hw(L,n,om,al):
        q=max((2.0/om)**p, (al/n)/c0)
        return ((L-1)/2)*(nu5 if L==5 else nu7)*q
    return hw

hw=model_factory()
# test all graphs on n<=5 (up to isomorphism ignored)
bad=[]
t0=time.time()
for n in range(2,6):
    edges=[(i,j) for i in range(n) for j in range(i+1,n)]
    for mask in range(1<<len(edges)):
        A=np.zeros((n,n),dtype=bool)
        for k,(i,j) in enumerate(edges):
            if mask>>k&1: A[i,j]=A[j,i]=True
        v,om,al=lp_value(A,hw)
        if v is not None and v < al-1e-9:
            bad.append((n,mask,v,al,om))
            print("VALIDITY FAIL n",n,"mask",mask,"LP",v,"alpha",al,"omega",om, flush=True)
            if len(bad)>=5: break
    print("done n",n,"time",time.time()-t0, flush=True)
    if bad: break
print("total bad",len(bad))
# submultiplicativity checks on random small graphs
rng=np.random.default_rng(0)
def rand_graph(n,p):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n):
        for j in range(i+1,n):
            if rng.random()<p: A[i,j]=A[j,i]=True
    return A
subfail=[]
t0=time.time()
graphs=[]
for n in range(2,6):
    for _ in range(30):
        p=rng.uniform(0.15,0.85)
        A=rand_graph(n,p)
        v,om,al=lp_value(A,hw)
        graphs.append((A,v,om,al))
for idx,(A,va,oma,ala) in enumerate(graphs):
    for B,vb,omb,alb in graphs:
        if A.shape[0]*B.shape[0]>20: continue
        C=gl.strong_product(A,B)
        vc,omc,alc=lp_value(C,hw)
        if vc>va*vb+1e-9:
            subfail.append((A.copy(),B.copy(),va,vb,vc,va*vb))
            print("SUBMULT FAIL n",A.shape[0],B.shape[0],"vC",vc,"prod",va*vb, flush=True)
            break
    if subfail: break
print("submult fails",len(subfail),"time",time.time()-t0)
