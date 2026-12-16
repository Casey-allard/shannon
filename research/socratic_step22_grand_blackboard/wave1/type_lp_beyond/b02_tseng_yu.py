#!/usr/bin/env python3
"""b02: Tseng-Yu exact-size cuts in the Z7^d type-LP, d=2..8.

Families:
  INT-lines: integrality cut for every line W (dim 1 over F7):
      sum_t a_t kappa_t(W) >= (M^2 + rho_7(M)) / (M * 7), rho_7(M)=r(7-r), r=M mod 7.
      kappa_t(W) = (1/N_t) #{z in O_t : w.z=0}.
  CAP-s: capacity cut for s=1..d-1 with outer upper bound U_s >= alpha(C7^{d-s}):
      sum_t a_t C(t0,s)/C(d,s) <= Phi_s(M)/M,  Phi_s(M)=q U^2 + r^2, M=qU+r.

All cuts are linear in a for fixed integer M.  Feasibility LP: anchor a_0=1, sum a=M,
Delsarte phi a >= 0, a_t >= 0, a_edge=0.
"""
import json, math, os, sys, itertools
import numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from qpsi_lib import build_K, edge_mask

THETA=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))

# certified upper bounds U_n >= alpha(C7^n); n=1..7 (see docs/OPEN_PROBLEMS.md)
UBOUND={1:3, 2:10, 3:33, 4:114, 5:399, 6:1333, 7:4424}  # 4,5 Lean bounds; 6,7 LP floors

def data(d):
    ex=build_K(d,exact=True); ty=ex['types']; N=ex['N']; ka=ex['K_alg']
    al=2.0*math.cos(2.0*math.pi/7.0)
    K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty)
    wt=np.array([sum(t[1:]) for t in ty])
    return dict(d=d,ty=ty,N=N,phi=phi,i0=i0,em=em,wt=wt,n=len(ty),K=K)

def line_kappa(d, tw):
    """kappa_t(W) for line W=span(w) where w is canonical vector of type tw (t0,t1,t2,t3)."""
    nc=4
    w=[]
    for cl in range(1,4): w += [cl]*tw[cl]
    w += [0]*tw[0]
    # DP over coords: state (c0,c1,c2,c3,res) -> count
    st={(0,0,0,0,0):1}
    for a in w:
        ns={}
        for (c0,c1,c2,c3,r),cnt in st.items():
            for z in range(7):
                j=min(z,7-z)
                cs=[c0,c1,c2,c3]; cs[j]+=1
                key=(cs[0],cs[1],cs[2],cs[3],(r+a*z)%7)
                ns[key]=ns.get(key,0)+cnt
        st=ns
    ty=[]; kap=[]
    for (c0,c1,c2,c3,r),cnt in st.items():
        if r==0:
            ty.append((c0,c1,c2,c3)); kap.append(cnt)
    return ty,kap

def line_cut_matrix(DD):
    """All line cuts: rows = kappa vectors (deduplicated), for all line types."""
    d=DD['d']; n=DD['n']; N=DD['N']; ty=DD['ty']; tidx={t:i for i,t in enumerate(ty)}
    rows=[]; keys=set()
    for tw in ty:
        if tw==(d,0,0,0): continue  # zero vector is not a line
        tlist,kap=line_kappa(d,tw)
        k=np.zeros(n)
        for tt,c in zip(tlist,kap): k[tidx[tt]]=c/N[tidx[tt]]
        key=tuple(np.round(k,12))
        if key in keys: continue
        keys.add(key); rows.append(k)
    return np.array(rows) if rows else np.zeros((0,n))

def capacity_matrix(DD):
    """rows for s=1..d-1: coefficients C(t0,s)/C(d,s); return (Sdim->row index), Us."""
    d=DD['d']; ty=DD['ty']; n=DD['n']
    rows=[]; Us=[]; ss=[]
    for s in range(1,d):
        row=np.array([math.comb(t[0],s)/math.comb(d,s) if t[0]>=s else 0.0 for t in ty])
        rows.append(row); ss.append(s); Us.append(UBOUND[d-s])
    return np.array(rows), ss, Us

def solve(DD, M, line_rows=None, cap_rows=None, cap_ss=None, cap_Us=None):
    n=DD['n']; i0=DD['i0']; phi=DD['phi']; em=DD['em']
    Aeq=np.zeros((2,n)); Aeq[0,i0]=1.0; Aeq[1,:]=1.0
    beq=np.array([1.0,float(M)])
    A_ub=[-phi]; b_ub=[np.zeros(n)]
    if line_rows is not None and len(line_rows):
        r=M%7; rho=r*(7-r)
        A_ub.append(-line_rows); b_ub.append(np.full(len(line_rows), -((M*M+rho)/(M*7.0))))
    if cap_rows is not None and len(cap_rows):
        rhs=[]; ok=True
        for i,s in enumerate(cap_ss):
            U=cap_Us[i]
            q,rr=divmod(M,U)
            if q>7**s: ok=False; break
            Phi=q*U*U+rr*rr
            rhs.append(Phi/M)
        if not ok:
            return None
        A_ub.append(cap_rows); b_ub.append(np.array(rhs))
    A_ub=np.vstack(A_ub); b_ub=np.concatenate(b_ub)
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    return linprog(np.zeros(n),A_ub=A_ub,b_ub=b_ub,A_eq=Aeq,b_eq=beq,bounds=bounds,method='highs')

def max_feasible(DD, line_rows, cap_rows, cap_ss, cap_Us, Mstart=None, verbose=True):
    d=DD['d']
    if Mstart is None: Mstart=int(math.floor(THETA**d))
    M=Mstart
    while M>=1:
        res=solve(DD,M,line_rows,cap_rows,cap_ss,cap_Us)
        if res is None or res.status!=0:
            M-=1
        else:
            return M,res
    return 0,None

if __name__=='__main__':
    out={}
    for d in range(2,9):
        DD=data(d)
        LR=line_cut_matrix(DD); CR,ss,Us=capacity_matrix(DD)
        M0=int(math.floor(THETA**d))
        print('=== d',d,'n_types',DD['n'],'#line-cuts',len(LR),'M0',M0, flush=True)
        res={}
        for name,lr,cr in [('none',None,None),('lines',LR,None),('cap',None,CR),('lines+cap',LR,CR)]:
            M,rr=max_feasible(DD,lr,cr,ss,Us,Mstart=M0)
            res[name]=M
            print('  ',name,'max feasible integer M =',M,' (floor theta^d =',M0,')', flush=True)
        out[str(d)]={'M0':M0,'max_M':res,'n_line_cuts':len(LR)}
        json.dump(out,open(os.path.join(HERE,'results','b02_tseng_yu_lines.json'),'w'),indent=1)
    print('done')
