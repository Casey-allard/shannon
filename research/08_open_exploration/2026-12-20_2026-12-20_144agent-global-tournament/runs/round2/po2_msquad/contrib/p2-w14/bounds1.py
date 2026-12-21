import numpy as np, itertools, math, json
from scipy.optimize import linprog
import cvxpy as cp
t=4/7

def cyc_conn(n): return set((x%n) for x in (1,-1))
def comp_conn(n, S):
    full=set(range(n))-{0}
    return full-S

def strong_conn(n,m,S1,S2):
    # elements (i,j); connection = (S1 x {0}) u ({0} x S2) u (S1 x S2)
    out=set()
    for i in S1:
        for j in range(m):
            out.add((i%n,j%m))
    for i in range(n):
        for j in S2:
            out.add((i%n,j%m))
    # note union covers all combinations where i in S1 or j in S2? need (i,j): i in S1,j any (j=0 or S2 or other?). Check strong product adjacency: (i,j)~(i',j') iff (i=i' or i-i' in S1) and (j=j' or j-j' in S2) and not both equal.
    # differences: di in {0}US1, dj in {0}US2, not both 0.
    D1={0}|set(S1); D2={0}|set(S2)
    out=set()
    for di in D1:
        for dj in D2:
            if di==0 and dj==0: continue
            out.add((di%n,dj%m))
    return out

def dnn_bound_abelian(n,m,S):
    # group Z_n x Z_m, connection S subset of group differences
    elems=[(i,j) for i in range(n) for j in range(m)]
    idx={g:k for k,g in enumerate(elems)}
    # orbits of g under negation
    orbits=[]; orb_of={}
    for g in elems:
        if g in orb_of: continue
        ng=((-g[0])%n,(-g[1])%m)
        oid=len(orbits)
        if ng==g:
            orb=(g,); orbits.append(orb); orb_of[g]=oid
        else:
            orb=(g,ng); orbits.append(orb); orb_of[g]=oid; orb_of[ng]=oid
    # variable 0 = mu ; then N orbit values
    nv=1+len(orbits)
    # For each character (a,b): sum_g P(g) cos(2pi(a*gi/n + b*gj/m)) >= 0 ; P(g)=M(g)-mu-N(g)
    # M(g): if g==(0,0):1; elif g in S: t; else 0
    A_ub=[]; b_ub=[]
    for a in range(n):
        for b in range(m):
            # sum_g M(g) chi(g) = const term
            const=0.0
            row=np.zeros(nv)
            for g in elems:
                gi,gj=g
                ang=2*math.pi*(a*gi/n + b*gj/m)
                c=math.cos(ang)
                Mg=1.0 if g==(0,0) else (t if g in S else 0.0)
                const+=Mg*c
                row[0]+= -1.0*c  # -mu * chi
                row[1+orb_of[g]] += -1.0*c  # -N(g) chi
            # const + row.v >= 0 -> -row.v <= const
            A_ub.append(-row); b_ub.append(const)
    # bounds: mu free? we maximize mu; N>=0
    bounds=[(None,None)]+[(0,None)]*len(orbits)
    c=np.zeros(nv); c[0]=-1.0
    res=linprog(c,A_ub=np.array(A_ub),b_ub=np.array(b_ub),bounds=bounds,method='highs')
    if not res.success: return None
    return float(res.x[0])

def dnn_bound_cvxpy(A):
    n=A.shape[0]; M=np.eye(n)+t*A.astype(float); J=np.ones((n,n))
    # vars mu, N>=0, P=M-mu J-N >>0
    mu=cp.Variable(); N=cp.Variable((n,n),symmetric=True)
    cons=[N>=0, M-mu*J-N >> 0]
    p=cp.Problem(cp.Maximize(mu),cons); p.solve(solver=cp.CLARABEL)
    return float(p.value)

def sos4_bound(A):
    """mu_sos4 = max mu s.t. (sum x)^2 x^T(M-mu J)x is SOS of quadratics."""
    n=A.shape[0]; M=np.eye(n)+t*A.astype(float); J=np.ones((n,n))
    # degree-2 monomials basis: x_i x_j for i<=j
    mons=[(i,j) for i in range(n) for j in range(i,n)]
    md=len(mons); midx={mon:k for k,mon in enumerate(mons)}
    # Build linear map: monomial of degree 4 -> coefficient in terms of mu and Q
    # s(x) = (sum x_i)^2 * sum_{p,q} M'_pq x_p x_q, M'=M-mu J
    # coefficient of x^a x^b x^c x^d (multiset sorted tuple) from (sum x)^2 * x^T M' x
    from collections import defaultdict
    # return dict monomial(4-tuple sorted) -> (coef_M_const, coef_mu)
    # x^T M' x = sum_{p,q} (M_pq - mu) x_p x_q (since J_pq=1)
    # (sum x_i)^2 = sum_{r,s} x_r x_s
    coef=defaultdict(lambda:[0.0,0.0])
    for p in range(n):
        for q in range(n):
            mval=M[p,q]
            for r in range(n):
                for s in range(n):
                    mon=tuple(sorted((p,q,r,s)))
                    coef[mon][0]+=mval
                    coef[mon][1]+=-1.0
    quartics=list(coef.keys())
    # monomial vector z (deg2). z^T Q z gives coefficient of quartic mon: sum over pairs of basis mons whose merged multiset = quartic
    Q=cp.Variable((md,md),symmetric=True)
    mu=cp.Variable()
    cons=[Q>>0]
    # build equality constraints for each quartic
    quartic_index={q:i for i,q in enumerate(quartics)}
    # precompute for each quartic the list of (k,l) with merge(mons[k],mons[l])=quartic, with symmetry handling
    # since z^T Q z = sum_{k,l} Q_kl z_k z_l, coefficient = sum over ordered (k,l) merging to quartic Q_kl = sum_k Q_kk (if 2*mon_k=quartic) + 2 sum_{k<l} Q_kl
    rows=[]
    for q in quartics:
        term=[]
        for k in range(md):
            mk=mons[k]
            # k==l
            if tuple(sorted(mk+mk))==q: term.append((k,k,1.0))
        for k in range(md):
            for l in range(k+1,md):
                if tuple(sorted(mons[k]+mons[l]))==q: term.append((k,l,2.0))
        rows.append((q,term))
    # coefficient equality: sum term*Q = coef0 + coef1*mu
    for q,term in rows:
        expr=0
        for k,l,w in term: expr=expr+w*Q[k,l]
        c0,c1=coef[q]
        cons.append(expr == c0 + c1*mu)
    prob=cp.Problem(cp.Maximize(mu),cons)
    prob.solve(solver=cp.CLARABEL)
    return float(prob.value), prob.status

if __name__=='__main__':
    # single graphs
    def cycA(n):
        A=np.zeros((n,n),bool)
        for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=True
        return A
    C5=cycA(5); C7=cycA(7); Cb=~C7.copy(); np.fill_diagonal(Cb,False)
    for nm,A in [('C5',C5),('C7',C7),('Cbar7',Cb)]:
        n=A.shape[0]
        S=set()
        # compute connection rep from A[0]
        S=set(int(j) for j in range(n) if A[0,j])
        mu_dnn=dnn_bound_abelian(n,1,S)
        mu_dnn2=dnn_bound_cvxpy(A)
        print(nm,'DNN_abelian',mu_dnn,'DNN_cvxpy',mu_dnn2,flush=True)
        try:
            mu4,st=sos4_bound(A)
            print(nm,'SOS4',mu4,st,flush=True)
        except Exception as e:
            print(nm,'SOS4 failed',e,flush=True)
    # products via abelian LP
    S5={1,4}; S7={1,6}; Sb7={2,3,4,5}
    for name,n,m,S in [('C5^2',5,5,strong_conn(5,5,S5,S5)),('C7^2',7,7,strong_conn(7,7,S7,S7)),('C7xCbar7',7,7,strong_conn(7,7,S7,Sb7)),('C5xC7',5,7,strong_conn(5,7,S5,S7))]:
        print(name,'|S|',len(S),'DNN',dnn_bound_abelian(n,m,S),flush=True)
