"""AG-1 tester calibration: n=3 D7 wr S3 Delsarte type LP plus C5 n=2 gate."""
import json, math, itertools
import numpy as np
from scipy.optimize import linprog

ROOT = '/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/'
OD = ROOT + 'research/06_socratic_steps/socratic_step23_convocation/optimization_architect/'
theta = 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))

def solve_lp(G, em, i0):
    n=len(em); rows=np.array([m for m in range(n) if m!=i0])
    bnds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    res=linprog(-np.ones(n), A_ub=-G[rows], b_ub=np.zeros(len(rows)),
                A_eq=np.eye(n)[i0][None,:], b_eq=np.array([1.0]), bounds=bnds, method='highs')
    return res

def dual_check(G, em, i0, res, val):
    n=len(em); rows=np.array([m for m in range(n) if m!=i0])
    # max 1^T a, -Ga<=0, a_i0=1, a>=0 (edges fixed 0).
    # dual: min lam  s.t.  1 = lam e_i0 - G^T nu + s, nu>=0, s>=0 (rows m!=i0).
    nu=-res.ineqlin.marginals.copy(); lam=-res.eqlin.marginals[0]
    s=np.ones(n) + G[rows].T @ nu - lam*np.eye(n)[i0]
    return nu, lam, s

meta=json.load(open(OD+'meta3.json')); ty=meta['ty']; i0=meta['i0']; em=np.array(meta['em'],bool)
G=np.load(OD+'G3.npy'); res=solve_lp(G,em,i0); val=float(-res.fun)
nu,lam,s=dual_check(G,em,i0,res,val)
print('n=3 D7wrS3 type LP status',res.status)
print('primal %.15f  theta^3 %.15f  diff %.3e'%(val,theta**3,val-theta**3))
print('dual obj %.15f  min dual slack %.3e  min nu %.3e'%(lam,s.min(),nu.min()))
print('dual residual 1-lam*e_i0+G^T nu = s :',s.min(),s.max())
assert res.status==0 and abs(val-theta**3)<1e-10 and abs(lam-val)<1e-10 and s.min()>-1e-9 and nu.min()>-1e-12
print('DUAL CERTIFIED')

# ---- C5 n=2 gate: build the same absolute-difference type LP from scratch ----
def build_q(q,n):
    xs=list(itertools.product(range(q), repeat=n))
    def typ(x): return tuple(sum(1 for xi in x if min(xi,q-xi)==a) for a in range(q//2+1))
    tys=sorted(set(typ(x) for x in xs))
    ti={t:i for i,t in enumerate(tys)}
    N=np.array([sum(1 for x in xs if typ(x)==t) for t in tys])
    i0=tys.index(tuple([n]+[0]*(len(tys[0])-1)))
    freqs=[]; seen=set()
    for w in xs:
        tw=typ(w)
        if tw not in seen: seen.add(tw); freqs.append((tw,w))
    G=np.zeros((len(tys),len(tys)))
    for mi,(tw,w) in enumerate(freqs):
        for t in tys:
            sm=sum(np.exp(2j*np.pi*sum(a*b for a,b in zip(w,x))/q) for x in xs if typ(x)==t)
            G[mi,ti[t]]=sm.real/N[ti[t]]
    em=np.array([ (t[1]>0 and all(c==0 for c in t[2:])) for t in tys])
    return tys,G,N,ti[i0],em

tys,G5,N5,i05,em5=build_q(5,2)
print('C5 n=2 types',tys,'i0',i05,'edges',em5.astype(int).tolist())
res5=solve_lp(G5,em5,i05); val5=float(-res5.fun)
nu5,lam5,s5=dual_check(G5,em5,i05,res5,val5)
print('C5 n=2 type LP value',val5,'target 5; min slack',s5.min())
assert abs(val5-5)<1e-9
print('C5 GATE PASS')

out={'n3':{'status':int(res.status),'value':val,'theta3':theta**3,'abs_diff':val-theta**3,
       'rel_diff':(val-theta**3)/theta**3,'a':res.x.tolist(),'nu':nu.tolist(),'lam':float(lam),
       'dual_min_slack':float(s.min()),'theta':theta},
     'c5_n2':{'value':val5,'target':5,'types':[list(t) for t in tys],'i0':int(i05),'edge_mask':em5.astype(int).tolist(),
              'G':G5.tolist(),'N':N5.tolist()}}
json.dump(out, open(ROOT+'research/07_mechanism_campaigns/c7_discovery_lab/checks/ag1_calib_out.json','w'), indent=1)
print('wrote ag1_calib_out.json')