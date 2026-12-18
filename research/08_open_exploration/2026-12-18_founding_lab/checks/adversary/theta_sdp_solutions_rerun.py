#!/usr/bin/env python3
"""Exact/numerical audit of the theta SDP optima for C5, C7, C5^2, C7^2.

Run (this machine):
  PYTHONPATH=/tmp/theta_deps python3 theta_sdp_solutions.py
Optional full-SDP block needs cvxpy+clarabel; the symmetry-reduced LP and
all rank/uniqueness tests need only numpy+scipy.
"""
import json, math, itertools, pathlib
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent

def cycle_adj(b):
    A = np.zeros((b,b), float)
    for i in range(b):
        A[i,(i+1)%b] = A[(i+1)%b,i] = 1.0
    return A

def strong_adj(b,n):
    B = np.eye(b) + cycle_adj(b)
    M = np.array([[1.0]])
    for _ in range(n): M = np.kron(M,B)
    return M - np.eye(b**n)

def char_list(b,n):
    N=b**n
    return [tuple((t//(b**i))%b for i in range(n)) for t in range(N)]

def zero_freq(b):
    return (3,b-3) if b==7 else (2,b-2)

def kernel_basis(b,n):
    """Orthonormal real basis of K_n = span{0} + ker(F^{tensor n}),
    equivalently ker(theta^n F^{tensor n} - J)."""
    N=b**n; xs=char_list(b,n); z=zero_freq(b); vecs=[]
    for k in xs:
        if k==(0,)*n or any(x in z for x in k):
            vecs.append(np.array([np.cos(2*np.pi*sum(k[j]*x[j] for j in range(n))/b) for x in xs]))
            vecs.append(np.array([np.sin(2*np.pi*sum(k[j]*x[j] for j in range(n))/b) for x in xs]))
    K=[]
    for v in vecs:
        for q in K: v = v - q*(q@v)
        nv = np.linalg.norm(v)
        if nv > 1e-8: K.append(v/nv)
    return np.array(K).T

def edge_list(b,n):
    N=b**n; xs=char_list(b,n); edges=[]
    for i in range(N):
        for j in range(i+1,N):
            d=[(xs[i][t]-xs[j][t])%b for t in range(n)]
            if all(x in (0,1,b-1) for x in d): edges.append((i,j))
    return edges

def sym_coords(m):
    return [(i,j) for i in range(m) for j in range(i,m)]

def face_matrix(b,n,B):
    """Rows: trace(Y) and (B Y B^T)_ij for edges; Y is symmetric on K."""
    N=b**n; m=B.shape[1]; pairs=sym_coords(m); edges=edge_list(b,n)
    A=[]; rhs=[]
    A.append([1.0 if i==j else 0.0 for (i,j) in pairs]); rhs.append(1.0)
    for (u,v) in edges:
        bu,bv=B[u],B[v]; row=[]
        for (i,j) in pairs:
            row.append(bu[i]*bv[i] if i==j else bu[i]*bv[j]+bu[j]*bv[i])
        A.append(row); rhs.append(0.0)
    return np.array(A), np.array(rhs), pairs

def real_sym_invariant_face(b,n):
    """Translation-invariant real symmetric X = real LP on character orbits."""
    N=b**n; K=char_list(b,n); z=zero_freq(b)
    Z=[i for i,k in enumerate(K) if i==0 or any(x in z for x in k)]
    seen=set(); orbits=[]
    for i in Z:
        k=K[i]; neg=tuple((-x)%b for x in k); j=K.index(neg)
        if i in seen: continue
        if i==j: orbits.append((i,)); seen.add(i)
        else: orbits.append((i,j)); seen.add(i); seen.add(j)
    diffs=[tuple(x%b for x in g) for g in itertools.product(range(-1,2),repeat=n) if any(g)]
    A=[[len(o) for o in orbits]]; rhs=[1.0]
    for g in diffs:
        A.append([sum(np.cos(2*np.pi*sum(K[i][j]*g[j] for j in range(n))/b) for i in o) for o in orbits])
        rhs.append(0.0)
    A=np.array(A); rhs=np.array(rhs)
    s=np.linalg.svd(A,compute_uv=False); rank=int(np.sum(s>1e-8))
    return {'num_orbits':len(orbits),'constraint_rank':rank,'face_dim':len(orbits)-rank,
            'min_rank_of_invariant_optimum':None,'orbits':[ [K[i] for i in o] for o in orbits ]}

def solve_invariant_vertex(b,n):
    import scipy.optimize as so
    from scipy.optimize import linprog
    N=b**n; K=char_list(b,n); z=zero_freq(b)
    Z=[i for i,k in enumerate(K) if i==0 or any(x in z for x in k)]
    seen=set(); orbits=[]
    for i in Z:
        k=K[i]; neg=tuple((-x)%b for x in k); j=K.index(neg)
        if i in seen: continue
        if i==j: orbits.append((i,)); seen.add(i)
        else: orbits.append((i,j)); seen.add(i); seen.add(j)
    diffs=[tuple(x%b for x in g) for g in itertools.product(range(-1,2),repeat=n) if any(g)]
    A=[[len(o) for o in orbits]]; rhs=[1.0]
    for g in diffs:
        A.append([sum(np.cos(2*np.pi*sum(K[i][j]*g[j] for j in range(n))/b) for i in o) for o in orbits])
        rhs.append(0.0)
    A=np.array(A); rhs=np.array(rhs); m=len(orbits)
    c=np.zeros(m); c[orbits.index((0,))]=-N
    res=linprog(c,A_eq=A,b_eq=rhs,bounds=[(0,None)]*m,method='highs')
    supp=[o for o in range(m) if res.x[o]>1e-7]
    rank=sum(len(orbits[o]) for o in supp)
    rng=np.random.default_rng(0); ranks=[]; supports=set()
    for _ in range(60):
        cc=rng.normal(size=m); cc-=cc.mean()
        rr=linprog(cc,A_eq=A,b_eq=rhs,bounds=[(0,None)]*m,method='highs')
        if rr.status==0:
            sp=tuple(o for o in range(m) if rr.x[o]>1e-7)
            if sp not in supports:
                supports.add(sp); ranks.append(sum(len(orbits[o]) for o in sp))
    return {'lp_value':float(-res.fun),'vertex_support_orbits':len(supp),
            'vertex_support_rank':rank,'vertex_support_chars':[[K[i] for i in orbits[o]] for o in supp],
            'vertex_weights':[float(res.x[o]) for o in supp],
            'random_vertex_min_rank':int(min(ranks)) if ranks else None,
            'random_vertex_max_rank':int(max(ranks)) if ranks else None,
            'random_vertex_distinct_supports':len(supports)}

def dual_uniqueness_rank(b,n,B):
    """Rank of M|_K=0 equations for M=tI+sum y_e E_e - J."""
    N=b**n; m=B.shape[1]; edges=edge_list(b,n)
    cols=[B.reshape(-1)]
    for (i,j) in edges:
        X=np.zeros((N,m)); X[i]=B[j]; X[j]=B[i]; cols.append(X.reshape(-1))
    Amat=np.array(cols).T
    s=np.linalg.svd(Amat,compute_uv=False)
    rank=int(np.sum(s>1e-8))
    return {'unknowns':1+len(edges),'equation_rows':Amat.shape[0],'rank':rank,
            'nullity':1+len(edges)-rank,'smin':float(s[-1]),'smax':float(s[0]),'cond':float(s[0]/s[-1])}

def full_sdp(b,n):
    try:
        import cvxpy as cp
    except Exception as e:
        return {'skipped':'cvxpy unavailable: '+str(e)}
    N=b**n; A=strong_adj(b,n)
    X=cp.Variable((N,N),symmetric=True)
    cons=[X>>0, cp.trace(X)==1]
    for i in range(N):
        for j in range(i+1,N):
            if A[i,j]: cons.append(X[i,j]==0)
    prob=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    try:
        prob.solve(solver=cp.CLARABEL,tol_gap_abs=1e-10,tol_feas=1e-10,max_iter=200)
        Xv=X.value; ev=np.linalg.eigvalsh(Xv)
        return {'status':prob.status,'value':float(prob.value),
                'rank_gt_1e-7':int(np.sum(ev>1e-7)),
                'eig_bottom':ev[:8].tolist(),'eig_top':ev[-10:].tolist()}
    except Exception as e:
        return {'error':str(e)}

def n1_solution(b):
    theta=b*math.cos(math.pi/b)/(1+math.cos(math.pi/b))
    lam=[1+math.cos(2*math.pi*k/b)/math.cos(math.pi/b) for k in range(b)]
    k0=(b-1)//2
    p0=theta/b; pk=(1-p0)/2
    B=kernel_basis(b,1)
    A,rhs,pairs=face_matrix(b,1,B)
    sv=np.linalg.svd(A,compute_uv=False)
    return {'b':b,'theta':theta,'lambda':lam,'kernel_dim':int(B.shape[1]),
            'primal_X_formula':'p0 P_0 + pk(P_k0+P_-k0)', 'p0':p0,'pk':pk,
            'primal_unique_constraint_rank':int(np.sum(sv>1e-8)),
            'primal_unknowns_symmetric_Y':len(pairs),
            'primal_constraint_singular_values':sv.tolist(),
            'dual_uniqueness':dual_uniqueness_rank(b,1,B),
            'dual_positive_eigs_theta_lambda':[theta*lam[k] for k in range(b) if abs(lam[k])>1e-12 and k!=0],
            'dual_rank':sum(1 for k in range(b) if abs(lam[k])>1e-12 and k!=0)}

def n2_solution(b):
    theta=b*math.cos(math.pi/b)/(1+math.cos(math.pi/b)); t2=theta*theta
    lam=[1+math.cos(2*math.pi*k/b)/math.cos(math.pi/b) for k in range(b)]
    B=kernel_basis(b,2); A,rhs,pairs=face_matrix(b,2,B)
    sv=np.linalg.svd(A,compute_uv=False); rank=int(np.sum(sv>1e-8))
    df=dual_uniqueness_rank(b,2,B)
    N=b**2
    out={'b':b,'theta_squared':t2,'kernel_dim':int(B.shape[1]),
         'dual_rank':N-int(B.shape[1]),
         'face_dim':len(pairs)-rank,'face_constraint_rank':rank,
         'face_constraint_shape':list(A.shape),'face_small_singular_values':sv[-6:].tolist(),
         'dual_uniqueness':df,'real_symmetric_invariant_face':real_sym_invariant_face(b,2),
         'real_symmetric_invariant_vertex':solve_invariant_vertex(b,2)}
    return out

def main():
    th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
    out={'theta_c7':th,'lambda_c7':[1+math.cos(2*math.pi*k/7)/math.cos(math.pi/7) for k in range(7)],
         'theta_c5':math.sqrt(5)}
    out['n1']={f'C{b}':n1_solution(b) for b in (5,7)}
    out['n2']={}
    for b in (5,7):
        rec=n2_solution(b)
        rec['full_sdp']=full_sdp(b,2)
        out['n2'][f'C{b}^2']=rec
    # rank-8 real optimum witness for C7^2
    B=kernel_basis(7,2); V=np.load(ROOT/'rank8_factor_c7sq.npy')
    X=B@(V@V.T)@B.T; N=49
    edges=edge_list(7,2); edgevals=np.array([X[i,j] for i,j in edges])
    ev=np.linalg.eigvalsh(X)
    out['c7sq_rank8_witness']={'factor_shape':list(V.shape),'trace':float(np.trace(X)),
        'objective':float(X.sum()),'theta_sq':th*th,
        'eig_min':float(ev[0]),'rank_gt_1e-8':int(np.sum(ev>1e-8)),
        'max_abs_edge_entry':float(np.abs(edgevals).max()),
        'eig_positive':ev[-8:].tolist()}
    (ROOT/'theta_sdp_solutions.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'theta_c7':th,'n1_ranks':{k:(v['primal_unique_constraint_rank'],v['dual_rank']) for k,v in out['n1'].items()},
        'n2_C5_face_dim':out['n2']['C5^2']['face_dim'],'n2_C7_face_dim':out['n2']['C7^2']['face_dim'],
        'n2_C7_invariant_face':out['n2']['C7^2']['real_symmetric_invariant_face']['face_dim'],
        'n2_C7_invariant_vertex_rank':out['n2']['C7^2']['real_symmetric_invariant_vertex']['vertex_support_rank'],
        'rank8':out['c7sq_rank8_witness']},indent=2))

if __name__ == '__main__':
    main()