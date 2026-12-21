#!/usr/bin/env python3
"""Independent phase-2 audit of the eight 49-vertex quotient graphs Q_H:
H=< (1,b,c) > <= Z7^3 with b*c = +-1 mod 7.
Checks canonical quotient, |S|=26, symmetry, degree, connectivity, alpha (HiGHS MILP),
theta via CLARABEL SDP and via independent abelian-Cayley LP; spectrum/Hoffman;
theta vs theta^3/7 high precision.
"""
import itertools, json, math, sys
import numpy as np
import auditlib as AL
P=7
LINES=[(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]

def connection(b,c):
    S=set()
    for x in itertools.product((-1,0,1),repeat=3):
        if x==(0,0,0): continue
        S.add(((x[1]-b*x[0])%P, (x[2]-c*x[0])%P))
    return S

def graph(S):
    V=list(itertools.product(range(P),repeat=2)); idx={v:i for i,v in enumerate(V)}
    n=len(V); A=[[0]*n for _ in range(n)]
    for i,(a0,a1) in enumerate(V):
        for s0,s1 in S:
            j=idx[((a0+s0)%P,(a1+s1)%P)]
            if j!=i:
                A[i][j]=1
    return V,A

def theta_sdp(A, tol=1e-10):
    import cvxpy as cp
    n=len(A); X=cp.Variable((n,n),symmetric=True)
    cons=[X>>0, cp.trace(X)==1]
    for i in range(n):
        for j in range(i+1,n):
            if A[i][j]: cons.append(X[i,j]==0)
    prob=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    val=prob.solve(solver="CLARABEL",tol_gap_abs=tol,tol_gap_rel=tol,tol_feas=tol,verbose=False)
    return float(prob.value), prob.status

def theta_cayley_lp(S):
    """Delsarte/abelian Cayley LP: max sum_g y(g) s.t. y0=1, y_s=0 on S, hat y(chi)>=0."""
    from scipy.optimize import linprog
    G=list(itertools.product(range(P),repeat=2)); n=len(G)
    S=set(S)
    # variables: y_g for g in G, but enforce y_g=y_{-g} by using free = representatives of +- pairs excluding 0/S
    reps=[]; seen=set()
    for g in G:
        if g==(0,0) or g in S: continue
        ng=((-g[0])%P,(-g[1])%P)
        if g in seen: continue
        seen.add(g); seen.add(ng); reps.append(g)
    # y(0)=1 fixed; y=0 on S; y(g)=x_r for reps (and symmetric partner)
    def y_of(x):
        y={(0,0):1.0}
        for g in reps: y[g]=x[reps.index(g)]
        return y
    # Build Fourier constraints as linear in x. Use real cos sums; character chi_a(g)=exp(2pi i a.g/7)
    A_ub=[]; b_ub=[]
    for a in G:
        row=[]
        const=1.0  # contribution y(0)=1
        for g in reps:
            ng=((-g[0])%P,(-g[1])%P)
            # symmetric pair g + ng: y_g*(chi_a(g)+chi_a(ng)) = 2 y_g cos(2pi a.g/7)
            ang=2*math.pi*((a[0]*g[0]+a[1]*g[1])%P)/P
            row.append(-2*math.cos(ang))  # -hat y <= 0
        A_ub.append(row); b_ub.append(const)
    cobj=[-1.0]*len(reps)  # sum over all g y(g)=1+2*sum reps x_r? objective sum_g y(g)=1+sum_g y_g = 1+2*sum_r x_r for pairs plus? self-inverse nonzero g in Z7^2: g=-g =>2g=0 => g=0 only. so pairs all size2.
    cobj=[-2.0]*len(reps)
    res=linprog(c=cobj,A_ub=np.array(A_ub),b_ub=np.array(b_ub),bounds=(None,None),method="highs")
    if not res.success: raise RuntimeError(res.message)
    val=1.0-res.fun
    return float(val), res.status

def connectivity(A):
    n=len(A); seen={0}; stack=[0]
    while stack:
        u=stack.pop()
        for v in range(n):
            if A[u][v] and v not in seen:
                seen.add(v); stack.append(v)
    return len(seen)==n

def main():
    dec=AL.theta_c7(80); target=dec**3/7
    out={"theta_target":str(target),"theta_target_float":float(target),"lines":[]}
    for (_,b,c) in LINES:
        S=connection(b,c); V,A=graph(S)
        alpha,sel=AL.alpha_milp(A)
        th_sdp,status=theta_sdp(A)
        th_lp,status_lp=theta_cayley_lp(S)
        ev=np.linalg.eigvalsh(np.array(A,float))
        d=sum(A[0]); lmin=float(ev[0]); lmax=float(ev[-1])
        hoffman=49*(-lmin)/(d-lmin) if lmin<0 else None
        rec={"H":[1,b,c],"bc_mod7":(b*c)%7,"S_size":len(S),
             "S_symmetric": all(((-s[0])%P,(-s[1])%P) in S for s in S),
             "zero_in_S":(0,0) in S,"degree":d,"connected":connectivity(A),
             "alpha":alpha,"theta_sdp":th_sdp,"theta_sdp_status":status,
             "theta_lp":th_lp,"theta_lp_status":int(status_lp),
             "theta_sdp_minus_target":th_sdp-float(target),
             "theta_lp_minus_target":th_lp-float(target),
             "eig_min":lmin,"eig_max":lmax,"hoffman_alpha_bound":hoffman,
             "seven_theta_sdp_root":(7*th_sdp)**(1/3)}
        out["lines"].append(rec)
        print((b,c),"|S|",len(S),"alpha",alpha,"theta_sdp",th_sdp,"theta_lp",th_lp,"target",float(target),"diff",th_sdp-float(target))
    print(json.dumps(out,indent=2))

if __name__=="__main__":
    main()
