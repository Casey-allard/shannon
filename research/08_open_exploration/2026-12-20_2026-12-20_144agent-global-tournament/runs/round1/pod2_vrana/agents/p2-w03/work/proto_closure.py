import math, itertools, json, sys, time
import numpy as np
from scipy.optimize import linprog
import gutil as gl

theta7 = 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
lam = 0.0395267644

def indep_max_sets(A):
    # maximal independent sets of A = maximal cliques of complement
    return [tuple(c) for c in gl.maximal_cliques(gl.complement(A))]

def phi_of(A, name=None):
    n=A.shape[0]
    th=gl.theta_sdp(A)
    al=gl.alpha_exact(A) if n<=25 else None
    ph=th**(1-2*lam)*n**lam
    if al is None:
        # assume vertex-transitive alpha via known? use fractional? just return ph
        return ph, th, None
    return max(al,ph), th, al

# Use analytic theta for vertex-transitive gate graphs to save time
theta = {'C5':math.sqrt(5.0),'C7':theta7,'Cbar7':7/theta7,'C5_sq':5.0,'C7_sq':theta7**2,'C7_x_Cbar7':7.0}
alpha = {'C5':2,'C7':3,'Cbar7':2,'C5_sq':5,'C7_sq':10,'C7_x_Cbar7':7}
n = {'C5':5,'C7':7,'Cbar7':7,'C5_sq':25,'C7_sq':49,'C7_x_Cbar7':49}
phi = {k:max(alpha[k], theta[k]**(1-2*lam)*n[k]**lam) for k in theta}

graphs={'C5':gl.cycle(5),'C7':gl.cycle(7),'Cbar7':gl.complement(gl.cycle(7)),
        'C5_sq':gl.strong_product(gl.cycle(5),gl.cycle(5)),
        'C7_sq':gl.strong_product(gl.cycle(7),gl.cycle(7)),
        'C7_x_Cbar7':gl.strong_product(gl.cycle(7),gl.complement(gl.cycle(7)))}

# vertices of C(G) = STAB(G)° ∩ {sum <= n/phi}
def vertices_of_cone(A, beta):
    n=A.shape[0]
    MIS=indep_max_sets(A)
    rows=[]; rhs=[]
    for I in MIS:
        r=np.zeros(n); r[list(I)]=1.0; rows.append(r); rhs.append(1.0)
    rows.append(np.ones(n)); rhs.append(beta)
    rows=np.array(rows); rhs=np.array(rhs)
    m=len(rows)
    # constraints: rows x <= rhs, -x <=0
    verts=[]
    # enumerate bases: n active constraints from m + n nonneg
    # number C(m+n,n)
    for comb in itertools.combinations(range(m+n), n):
        M=np.zeros((n,n)); b=np.zeros(n)
        ok=True
        for r,c in enumerate(comb):
            if c<m:
                M[r]=rows[c]; b[r]=rhs[c]
            else:
                M[r, c-m]=-1.0; b[r]=0.0
        try:
            x=np.linalg.solve(M,b)
        except np.linalg.LinAlgError:
            continue
        if np.any(x < -1e-9): continue
        if np.any(rows@x > rhs+1e-8): continue
        # dedupe
        if not any(np.allclose(x,y,atol=1e-8) for y in verts):
            verts.append(x)
    return np.array(verts)

def check_pair(gname, hname, pname):
    G=graphs[gname]; H=graphs[hname]; P=graphs[pname]
    betaG=n[gname]/phi[gname]; betaH=n[hname]/phi[hname]; betaP=n[pname]/phi[pname]
    VG=vertices_of_cone(G,betaG); VH=vertices_of_cone(H,betaH)
    MIS=indep_max_sets(P)
    print(f'pair {gname} x {hname} -> {pname}: |VG|={len(VG)} |VH|={len(VH)} MIS(P)={len(MIS)}', flush=True)
    worst=(-1,None,None,None)
    # For each MIS I of product check max sum_{i in I} v_i w_j
    for I in MIS:
        # tensor: mask matrix B[A indices]
        idx=np.array(I)
        ii=idx//H.shape[0]; jj=idx%H.shape[0]
        for v in VG:
            vv=v[ii]
            # maximize vv*w_jj over H? not separable by jj because c_j appears with sum over i per j
            for w in VH:
                s=float(np.sum(vv*w[jj]))
                if s>worst[0]:
                    worst=(s,v.copy(),w.copy(),I)
        # also cap check via sums
    capworst=max(float(v.sum()*w.sum()) for v in VG for w in VH)
    print('  worst independent-set weight=',worst[0],'capworst=',capworst,'betaP=',betaP,'phiP=',phi[pname])
    if worst[0]>1+1e-7:
        print('  VIOLATION witness: sum=',worst[0],'I=',worst[3])
        print('  v=',list(np.round(worst[1],6)))
        print('  w=',list(np.round(worst[2],6)))
    if capworst>betaP+1e-7:
        print('  CAP VIOLATION',capworst,betaP)
    return worst[0], capworst

if __name__=='__main__':
    t=time.time()
    for gn,hn,pn in [('C5','C5','C5_sq'),('C7','C7','C7_sq'),('C7','Cbar7','C7_x_Cbar7')]:
        check_pair(gn,hn,pn)
    print('time',time.time()-t)
