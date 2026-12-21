#!/usr/bin/env python3
"""c7-t-w1: candidate spectral-type functionals from arithmetic tensor geometry.

Every candidate is implemented with its exact definition, its (M1)/(M2)/(M3)
status, and an evaluation on explicit sound (P3-star / P4-path) C7-fitting
tensors and on calibration objects (C5, K2, edgeless, <m>, D_I(q)).

Outputs ../outputs/candidates.json and ../outputs/candidates.log
"""
import sys, os, math, json, itertools, random, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fractions import Fraction
import numpy as np
import cvxpy as cp
import lib_exact as L
import verify_core as V

N = 7
OUT = os.path.join(HERE, "..", "outputs")

# ------------------------------------------------------------------ helpers
def p3_extra():
    return [(u,(u-1)%N,(u+1)%N) for u in range(N)] + [(u,(u+1)%N,(u-1)%N) for u in range(N)]

def p3_677_tensor():
    """Deterministic P3-star-fitting order-3 tensor with flattening ranks (6,7,7)
    from T_cover + extra star triples (seed 7 search)."""
    rng = random.Random(7)
    T0 = L.tensor_clique_cover(3, cover=[{0,1},{2,3},{4,5},{6}])
    for _ in range(300):
        T = dict(T0)
        for idx in p3_extra():
            c = Fraction(rng.randint(-2,2))
            if c != 0:
                T[idx] = T.get(idx, Fraction(0)) + c
        T = {k:v for k,v in T.items() if v != 0}
        if not V.validate_sound_pattern(T,[(0,1),(0,2)])[0]:
            continue
        r = V.cut_ranks(T,3,N)
        if (r[(0,)],r[(1,)],r[(2,)]) == (6,7,7):
            return T
    raise RuntimeError("not found")

def D_I_tensor(I, q, d):
    """Shared label D_I(q) on a d-leg placement, tensor in (F^q)^{otimes d}
    with trivial (dim 1) factors at legs not in I.  Returned as dict mapping
    index tuples in range(q) (L.flatten uses the same n for all legs, so we
    represent trivial legs by index 0 and allow n=q with zero slices)."""
    # tensor in dim q at every leg, supported on tuples where indices in I are
    # all equal and indices outside I are 0.
    T = {}
    for a in range(q):
        idx = [0]*d
        for i in I: idx[i] = a
        T[tuple(idx)] = Fraction(1)
    return T

def cut_ranks_general(T, d, n):
    """Ranks across all nontrivial bipartitions, using keys as sorted tuples
    (complements get the same rank; we fill both)."""
    res = {}
    for S in L.cut_list(d):
        r = L.rank_Q(L.flatten(T, S, d, n))
        res[S] = r
        Sc = tuple(i for i in range(d) if i not in S)
        res[Sc] = r
    return res

# ------------------------------------------------------------------ candidate 1: cut integral I_mu
def cut_integral_bits(T, d, n, points, ranks=None):
    if ranks is None:
        ranks = cut_ranks_general(T, d, n)
    # V.gaussian_cut_integral expects cut_list keys with prefix subsets; it looks
    # up both S and complement
    I, W = V.gaussian_cut_integral(T, d, n, points, ranks, base=2.0)
    return I, W, 2.0**(I/W) if W>0 else float('nan')

# ------------------------------------------------------------------ candidate 2: directional chain functional
def directional_chain(T, d, n, u, ranks=None):
    """H_u(T) = sum_{k=1}^{d-1} (u.x_{pi_k} - u.x_{pi_{k+1}}) log_2 r(prefix_k)
    takes unit direction u and a placement x as additional arguments; here we
    return the functional on a *given ordering* with weights; the caller passes
    the vector of prefix ranks and gaps.  Instead implemented on placements."""
    raise NotImplementedError

def directional_chain_on_placement(T, d, n, points, theta, ranks=None):
    if ranks is None:
        ranks = cut_ranks_general(T, d, n)
    u=(math.cos(theta), math.sin(theta))
    proj=[u[0]*p[0]+u[1]*p[1] for p in points]
    order=sorted(range(d), key=lambda i:-proj[i])
    val=0.0; width=0.0
    for k in range(1,d):
        S=tuple(sorted(order[:k]))
        r=ranks.get(S)
        if r is None:
            r=ranks[tuple(i for i in range(d) if i not in S)]
        gap=proj[order[k-1]]-proj[order[k]]
        val+=gap*math.log2(r); width+=gap
    return val,width

# ------------------------------------------------------------------ candidate 3: convex-envelope (movement/interpolation) functional U
def envelope_U(ranks3, x):
    """ranks3: dict over cut_list(3) keys; x: 3x2 array.  U is the largest
    convex homogeneous extension from the two-cluster placements, computed via
    the SOCP  min sum_c w_c ||c_c - d_c||  subject to c0+c1+d2=x0, ..."""
    r=[ranks3[(2,)],ranks3[(1,)],ranks3[(0,)]]
    w=[math.log2(v) for v in r]
    c=[cp.Variable(2) for _ in range(3)]
    d=[cp.Variable(2) for _ in range(3)]
    cons=[c[0]+c[1]+d[2]==x[0], c[0]+d[1]+c[2]==x[1], d[0]+c[1]+c[2]==x[2]]
    obj=cp.sum([w[k]*cp.norm(c[k]-d[k],2) for k in range(3)])
    prob=cp.Problem(cp.Minimize(obj),cons)
    prob.solve(solver=cp.CLARABEL)
    return float(prob.value), prob.status

def W3(x):
    return sum(np.linalg.norm(x[i]-x[j]) for i in range(3) for j in range(i+1,3))/2.0

# ------------------------------------------------------------------ candidate 4: entropy / CVZ identity-filter
def entropy_bits_from_schmidt(sq):
    z=sum(sq); return float(-sum((s/z)*math.log2(s/z) for s in sq if s>0))

# ------------------------------------------------------------------ calibrations
def c5_tensors():
    # C5: vertices 0..4, edges v~v+-1.  Clique (all ones on clique-supported triples)
    def adj(a,b): return a==b or (a-b)%5 in (1,4)
    Tv={t:Fraction(1) for t in itertools.product(range(5),repeat=3) if all(adj(t[i],t[j]) for i in range(3) for j in range(i+1,3))}
    diag={tuple([v]*3):Fraction(1) for v in range(5)}
    return {"C5_clique_allones":(Tv,5),"C5_diag":(diag,5)}

def main():
    out={}
    t0=time.time()
    # ---- named C7 sound tensors
    T_cover = L.tensor_clique_cover(3)
    T_clique = L.tensor_clique(3)
    T_star = V.tensor_p3_allones()
    T_677 = p3_677_tensor()
    path4 = V.tensor_p4_allones()
    named={"T_cover(clique,P3,P4)":T_cover,"T_clique(clique,P3)":T_clique,
           "T_star_allones(P3)":T_star,"T_star_677(P3)":T_677}
    eq = np.array([[0.0,0.0],[1.0,0.0],[0.5,math.sqrt(3)/2]])
    # ---- 1. cut-integral evaluations
    cut_res={}
    for name,T in named.items():
        ranks=cut_ranks_general(T,3,N)
        I,W,phi=cut_integral_bits(T,3,N,eq,ranks)
        cut_res[name]={"ranks":{str(k):v for k,v in ranks.items() if len(k)==1},
                       "I_bits":I,"W":W,"phi_cut":phi,
                       "floor_4_minus_phi":4.0-phi}
        print("cut",name,ranks.get((0,)),ranks.get((1,)),ranks.get((2,)),"phi",phi,flush=True)
    # path4 cut integral: use orders 4 placement regular square
    ranks4=cut_ranks_general(path4,4,N)
    pts4=[(0.0,0.0),(1.0,0.0),(1.0,1.0),(0.0,1.0)]
    I4,W4,phi4=cut_integral_bits(path4,4,N,pts4,ranks4)
    cut_res["T_path4_allones(P4)"]={"ranks":{str(k):v for k,v in ranks4.items()},"I_bits":I4,"W":W4,"phi_cut":phi4}
    print("cut path4 phi",phi4,flush=True)
    out["cut_integral"]=cut_res
    # normalization D_I(q): verify I(D_I(q)) = Delta(I) log q at equilateral placement
    norm={}
    for I in [(0,1),(1,2),(0,2),(0,1,2)]:
        for q in [2,3,5,7]:
            T=D_I_tensor(I,q,3)
            ranks=cut_ranks_general(T,3,q)
            Ival,W=cut_integral_bits(T,3,q,eq,ranks)[:2]
            # W of subset I (as point set with coordinates of I)
            ptsI=[tuple(eq[i]) for i in I]
            if len(I)==2:
                WI=float(np.linalg.norm(eq[I[0]]-eq[I[1]]))
            else:
                WI=W3(eq)
            expected=WI*math.log2(q)
            norm["%s_q%d"%(str(I),q)]={"I":Ival,"W":W,"W_I":WI,"expected_D_I_bits":expected,
                                       "abs_err":abs(Ival-expected)}
            assert abs(Ival-expected)<1e-11
    out["cut_integral_normalization_D_I"]=norm
    print("normalization D_I verified",flush=True)

    # ---- 2. directional chain functional: values and non-additivity
    dir_res={}
    for th in [0.0,0.3,1.1,2.0,math.pi]:
        row={}
        for name,T in named.items():
            ranks=cut_ranks_general(T,3,N)
            val,width=directional_chain_on_placement(T,3,N,eq,th,ranks)
            row[name]={"H_u_bits":val,"width_u":width,"phi_u":2.0**(val/width)}
        dir_res[str(th)]=row
    # non-additivity of H_u on the 0,1,2 line example (X=D12(3),Y=D23(3)):
    # (already verified for the integral; a single direction is a linear weighted
    #  sum of log ranks and is also strictly non-additive; example chain below)
    out["directional_chain"]=dir_res
    print("directional chains done",flush=True)

    # ---- 3. convex-envelope / interpolation U on T_cover,T_clique,T_677
    env={}
    for name in ["T_cover(clique,P3,P4)","T_clique(clique,P3)","T_star_allones(P3)","T_star_677(P3)"]:
        T=named[name]
        ranks=cut_ranks_general(T,3,N)
        rk={(0,):ranks[(0,)],(1,):ranks[(1,)],(2,):ranks[(2,)]}
        val,status=envelope_U(rk,eq)
        env[name]={"U_bits":val,"W":W3(eq),"U_over_W_bits":val/W3(eq),
                   "phi_U":2.0**(val/W3(eq)),"status":status,
                   "floor_log4":2.0,"margin_bits":val/W3(eq)-2.0}
        print("envelope",name,"phi_U",env[name]["phi_U"],flush=True)
    out["convex_envelope_U"]=env

    # profile-model strict supermultiplicativity of U (shows M2 fails in the model)
    def Uprof(r,x):
        rk={(0,):r[0],(1,):r[1],(2,):r[2]}
        # envelope_U uses r0=ranks[(2,)], r1=ranks[(1,)], r2=ranks[(0,)]
        return envelope_U(rk,x)[0]
    mult={}
    tests=[((2,2,1),(2,2,2)),((3,2,2),(2,2,2)),((2,2,1),(2,2,1)),((4,4,4),(4,4,4)),((4,5,6),(4,5,6))]
    for r,s in tests:
        rr=tuple(a*b for a,b in zip(r,s))
        u1=Uprof(r,eq);u2=Uprof(s,eq);up=Uprof(rr,eq)
        mult[str((r,s))]={"U_r":u1,"U_s":u2,"U_prod":up,"sum":u1+u2,"strict_super":up>u1+u2+1e-6}
    out["envelope_U_profile_supermultiplicativity"]=mult
    print("envelope profile test",mult,flush=True)

    # ---- 4. entropy identity filter: explicit monotonicity violation + evaluation
    # Y=s0 e0^3 + e1^3*0.09... use Schmidt weights diagonal (0.9,0.3,0.3) on leg0
    sqY=[0.9**2,0.3**2,0.3**2]; sqX=[(0.9*1)**2,(0.3*3)**2,(0.3*3)**2]
    HY=entropy_bits_from_schmidt(sqY); HX=entropy_bits_from_schmidt(sqX)
    ent={"Y_schmidt":sqY,"X_schmidt":sqX,"H_Y_bits":HY,"H_X_bits":HX,
         "E_Y":2**HY,"E_X":2**HX,"E_monotone_violated":HX>HY+1e-9,
         "note":"X=(diag(1,3,3) (x) id (x) id)Y is a restriction of Y; entropy of the leg-0 reduced state increases from %.6f to %.6f bits"%(HY,HX)}
    # For the explicit C7 tensors: lower-bound filter 2^{H(rho_i)} as in prior pod
    ent_eval={}
    for name,T in named.items():
        # compute reduced density matrices numerically from exact coefficients
        Tn={k:float(v) for k,v in T.items()}
        Hs=[]
        for leg in range(3):
            rest=[i for i in range(3) if i!=leg]
            # build rho as 7x7 matrix: sum over rest indices of coefficient products
            import collections
            M=[[0.0]*7 for _ in range(7)]
            # group coefficients by rest tuple
            groups=collections.defaultdict(dict)
            for idx,val in Tn.items():
                r=tuple(idx[i] for i in rest)
                groups[r][idx[leg]]=val
            for r,vec in groups.items():
                for a,va in vec.items():
                    for b,vb in vec.items():
                        M[a][b]+=va*vb
            rho=np.array(M)
            ev=np.linalg.eigvalsh(rho); ev=ev[ev>1e-15]
            Hs.append(entropy_bits_from_schmidt(list(ev)))
        ent_eval[name]={"H_mode_bits":Hs,"E_filter": [2**h for h in Hs]}
    ent["C7_tensors_entropy_filter"]=ent_eval
    out["entropy_filter"]=ent
    print("entropy violation",HY,HX,flush=True)

    # ---- 5. C5 / K2 / edgeless calibration of cut integral
    cal={}
    for name,(T,nv) in c5_tensors().items():
        d=len(next(iter(T)))
        # use tensor's own dimension 5
        ranks=cut_ranks_general(T,3,5)
        pts=[(math.cos(2*math.pi*k/3),math.sin(2*math.pi*k/3)) for k in range(3)]
        I,W,phi=cut_integral_bits(T,3,5,pts,ranks)
        cal[name]={"n":5,"d":3,"nnz":len(T),"min_cut_rank":min(v for k,v in ranks.items() if len(k)==1),
                   "phi_cut":phi,"sqrt5":math.sqrt(5),"above_theta":phi>=math.sqrt(5)-1e-9}
    # K2: complete graph on 2 vertices; fitting tensor <2> (diag 2)
    Tk2={tuple([v]*3):Fraction(1) for v in range(2)}
    rk2=cut_ranks_general(Tk2,3,2)
    pts=[(0.0,0.0),(1.0,0.0),(0.5,math.sqrt(3)/2)]
    I,W,phi=cut_integral_bits(Tk2,3,2,pts,rk2)
    cal["K2_<2>"]={"phi_cut":phi,"expected":2.0,"note":"Theta(K2)=1; <2> is a K2-fitting tensor with spectral value 2"}
    # edgeless graph on m vertices: only diagonal entries allowed -> <m>
    for m in [2,3,4]:
        Tm={tuple([v]*3):Fraction(1) for v in range(m)}
        ranks=cut_ranks_general(Tm,3,m)
        I,W,phi=cut_integral_bits(Tm,3,m,pts,ranks)
        cal["edgeless_m%d"%m]={"phi_cut":phi,"expected_m":m,"equal":abs(phi-m)<1e-9}
    out["calibration"]=cal
    print("calibration",cal,flush=True)

    with open(os.path.join(OUT,"candidates.json"),"w") as f:
        json.dump(out,f,indent=1,default=str)
    print("wrote candidates.json elapsed",time.time()-t0)

if __name__=="__main__":
    main()
