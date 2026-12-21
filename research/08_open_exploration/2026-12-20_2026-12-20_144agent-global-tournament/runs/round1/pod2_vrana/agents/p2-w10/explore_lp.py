import sys, time, json, math
sys.path.insert(0, '../../shared')
import numpy as np
import graphlib as gl
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from enumerate_holes import enumerate_induced_cycles

G = gl.gate_graphs()
_hol={}
def holes(A,L):
    key=(A.shape[0], int(A.sum()), L)
    if key not in _hol:
        _hol[key]=enumerate_induced_cycles(A,L)
    return _hol[key]

def solve_lp(A, clique_weight_fn, hole_weight_fn, verbose=False):
    n=A.shape[0]
    cliques=gl.maximal_cliques(A)
    cons=[]; rhs=[]
    for C in cliques:
        cons.append(tuple(C)); rhs.append(clique_weight_fn(len(C),n))
    for L in (5,7):
        if n>=L:
            hs=holes(A,L)
            w=hole_weight_fn(L,n)
            if w is not None:
                cons.extend(hs); rhs.extend([w]*len(hs))
    rows=[]; cols=[]
    for r,C in enumerate(cons):
        rows.extend([r]*len(C)); cols.extend(C)
    M=coo_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(cons),n)).tocsr()
    bounds=[(0,None)]*n
    res=linprog(-np.ones(n), A_ub=M, b_ub=np.array(rhs), bounds=bounds, method='highs')
    assert res.success, res.message
    return -res.fun, len(cons), sum(1 for r in cons if len(r)==1)

if __name__=="__main__":
    # power candidate s=-0.08 mu=1.4
    s=-2/25; mu=7/5
    cw=lambda k,n: k**s
    hw=lambda L,n: mu*((L-1)/2)*L**s
    t0=time.time()
    vals={}
    for name,A in G.items():
        t=time.time(); val,nc,ns=solve_lp(A,cw,hw); dt=time.time()-t
        vals[name]=val
        print(f"{name:12s} LP={val:.12f} constraints={nc} singleton={ns} time={dt:.2f}s", flush=True)
    print("total time",time.time()-t0)
    # closed form
    om={'Kbar_2':1,'Kbar_3':1,'Kbar_4':1,'C5':2,'C7':2,'Cbar7':3,'C5_sq':4,'C7_sq':4,'C7_x_Cbar7':6}
    cf={name:A.shape[0]*min(cw(om[name],A.shape[0])/om[name], hw(5,A.shape[0])/5 if name in ('C5','C5_sq','C7_x_Cbar7') else 1e9, hw(7,A.shape[0])/7 if name in ('C7','C5_sq','C7_sq','C7_x_Cbar7') else 1e9) for name,A in G.items()}
    print("max |LP - closed form| =", max(abs(vals[k]-cf[k]) for k in vals))
    # gate checks
    SQ5=math.sqrt(5); TH=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); THB=7/TH
    print("gate C5",vals['C5']>=SQ5,"C7<TH",vals['C7']<TH,"Cbar7>THB",vals['Cbar7']>THB)
    print("submult",vals['C5_sq']<=vals['C5']**2+1e-12, vals['C7_sq']<=vals['C7']**2+1e-12, vals['C7_x_Cbar7']<=vals['C7']*vals['Cbar7']+1e-12)
    print("dual",vals['C7']*vals['Cbar7'])
