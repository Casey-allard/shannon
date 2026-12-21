#!/usr/bin/env python3
"""c7-t-w1 core exact/numeric verifications for the arithmetic-tensor-geometry transfer.

Outputs outputs/verify_core.json
"""
import sys, os, json, math, itertools, random
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fractions import Fraction
import lib_exact as L
N = 7

# ------------------------------------------------------------------ P3-star / P4-path sound fitting families
def closed_adj(a,b):
    return a==b or (a-b)%N in (1,N-1)

def p3_star_support():
    out=[]
    for a in range(N):
        for b in range(N):
            if not closed_adj(a,b): continue
            for c in range(N):
                if not closed_adj(a,c): continue
                out.append((a,b,c))
    return out

def p4_path_support():
    out=[]
    for a in range(N):
        for b in range(N):
            if not closed_adj(a,b): continue
            for c in range(N):
                if not closed_adj(b,c): continue
                for e in range(N):
                    if not closed_adj(c,e): continue
                    out.append((a,b,c,e))
    return out

def tensor_support(supp, val=1):
    return {t: Fraction(val(t) if callable(val) else val) for t in supp}

def tensor_p3_allones():
    return tensor_support(p3_star_support(), 1)

def tensor_p4_allones():
    return tensor_support(p4_path_support(), 1)

def tensor_p3_circ(params):
    """D7-circulant P3-star-fitting order-3 tensor.  params: dict with
    diag scalar, and coefficients on the orbits of C7 x S2?  We simply use a
    deterministic rational pattern:
       diagonal = params['diag']
       for each parent vertex a and displacements (s,t) in {-1,0,1}^2:
          coefficient c[a,s,t]; take c[a,s,t] = p0 + p1*a + p2*s + p3*t
          (a mod 7 pattern with deterministic rational small ints).
    Nonzero diagonal guaranteed if diag != 0.
    """
    p0,p1,p2,p3 = params
    T={}
    for a in range(N):
        T[tuple([a]*3)] = Fraction(p0+p1*a)
    for a in range(N):
        for s in (-1,0,1):
            for t in (-1,0,1):
                if s==0 and t==0: continue
                b=(a+s)%N; c=(a+t)%N
                val = Fraction(p0+p1*a+p2*s+p3*t)
                if val!=0:
                    T[(a,b,c)] = val
    return T

def validate_sound_pattern(T, pattern):
    """pattern: list of edges (i,j) that must be closed-adjacent."""
    d=None; bad_diag=0; bad=0
    for v in range(N):
        # find order from pattern
        pass
    # infer order from max tuple length
    for idx,val in T.items():
        if d is None: d=len(idx)
        for (i,j) in pattern:
            if not closed_adj(idx[i],idx[j]):
                if val!=0: bad+=1
    for v in range(N):
        if T.get(tuple([v]*d),0)==0: bad_diag+=1
    return bad_diag==0 and bad==0, bad_diag, bad

# ------------------------------------------------------------------ Gaussian cut integral
def cut_ranks(T,d,n):
    res={}
    for S in L.cut_list(d):
        res[S]=L.rank_Q(L.flatten(T,S,d,n))
    return res

def _breakpoints(points):
    d=len(points)
    br=[]
    for i in range(d):
        for j in range(i+1,d):
            dx=points[i][0]-points[j][0]; dy=points[i][1]-points[j][1]
            if abs(dx)<1e-15 and abs(dy)<1e-15: continue
            phi=math.atan2(dy,dx)
            for add in (math.pi/2, -math.pi/2):
                th=(phi+add)%(2*math.pi)
                br.append(th)
    br=sorted(set(round(x,14) for x in br))
    # dedupe near-equal
    out=[]
    for x in br:
        if not out or x-out[-1]>1e-12: out.append(x)
    if not out or out[0]>1e-12: out=[0.0]+out
    if out[-1]<2*math.pi-1e-12: out.append(2*math.pi)
    return out

def gaussian_cut_integral(T,d,n,points,ranks=None, base=2.0):
    """Return (I, W) where
       I = (sqrt(2pi)/2) E_g int_R log r_T(S_t) dt   (base `base` logs)
       W = normalized mean width of the points.
    Exact piecewise trigonometric integration, binary64 evaluation."""
    if ranks is None: ranks=cut_ranks(T,d,n)
    pts=[tuple(float(v) for v in p) for p in points]
    br=_breakpoints(pts)
    total_I=0.0; total_W=0.0
    for k in range(len(br)-1):
        a,b=br[k],br[k+1]
        if b-a<1e-14: continue
        mid=(a+b)/2
        u=(math.cos(mid), math.sin(mid))
        proj=[u[0]*p[0]+u[1]*p[1] for p in pts]
        order=sorted(range(d), key=lambda i:-proj[i])
        # width integrand = u . (x_max - x_min)
        vx=pts[order[0]][0]-pts[order[-1]][0]
        vy=pts[order[0]][1]-pts[order[-1]][1]
        total_W += vx*(math.sin(b)-math.sin(a)) + vy*(math.cos(a)-math.cos(b))
        # h(theta) = sum_{k=1}^{d-1} (p_k - p_{k+1}) log r(prefix_k)
        #    = u . sum_k log r_k (x_{pi_k} - x_{pi_{k+1}})
        vx=0.0; vy=0.0
        for kk in range(1,d):
            S=tuple(sorted(order[:kk]))
            r=ranks.get(S)
            if r is None:
                # complement key
                S2=tuple(i for i in range(d) if i not in S)
                r=ranks.get(S2)
            lr=math.log(r)/math.log(base)
            i1=order[kk-1]; i2=order[kk]
            vx+=lr*(pts[i1][0]-pts[i2][0])
            vy+=lr*(pts[i1][1]-pts[i2][1])
        total_I += vx*(math.sin(b)-math.sin(a)) + vy*(math.cos(a)-math.cos(b))
    I=total_I/4.0
    W=total_W/4.0
    return I,W

# ------------------------------------------------------------------ placements
def placement_equilateral():
    return [(0.0,0.0),(1.0,0.0),(0.5,math.sqrt(3)/2)]

def placement_regular(d, radius=1.0):
    return [(radius*math.cos(2*math.pi*k/d), radius*math.sin(2*math.pi*k/d)) for k in range(d)]

def placement_collinear(d):
    return [(float(k),0.0) for k in range(d)]

def placement_regular_simplex3():
    # regular tetrahedron vertices in R^3
    return [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]

# 3D Gaussian cut integral for the 4-leg code example (general dimension is hard;
# here we use the fact that for points in R^3 the directions average is over S^2;
# instead we only use a 2D placement (square) for the strictness comparison.)

def main():
    out={}
    # ---- 1. named sound-fitting tensors, ranks
    tensors={
      "T_diag_3": L.tensor_diag(3),
      "T_clique_3": L.tensor_clique(3),
      "T_cover_3": L.tensor_clique_cover(3),
      "T_star_3_allones": tensor_p3_allones(),
      "T_path4_allones": tensor_p4_allones(),
      "T_star_3_circ_0_1_1_1": tensor_p3_circ((1,1,1,1)),
      "T_star_3_circ_1_2_1_3": tensor_p3_circ((1,2,1,3)),
    }
    info={}
    for name,T in tensors.items():
        d=len(next(iter(T)))
        pat=P3 if False else None
        if d==3:
            fits,bd,bz=validate_sound_pattern(T,[(0,1),(0,2)])
        elif d==4:
            fits,bd,bz=validate_sound_pattern(T,[(0,1),(1,2),(2,3)])
        else:
            fits,bd,bz=True,0,0
        ranks=cut_ranks(T,d,N)
        ok=L.validate_fitting(T,d) if d==3 else None
        info[name]={"order":d,"nnz":len(T),"sound_pattern_fits":fits,"bad_diag":bd,"bad_zero":bz,"clique_fits":ok,
                    "flattening_ranks":{str(k):v for k,v in ranks.items()},
                    "min_cut_rank":min(ranks.values())}
        print(name,info[name]["sound_pattern_fits"],"nnz",len(T),"ranks",list(ranks.values()),flush=True)
    out["tensors"]=info

    # ---- 2. T_cover is GL-equivalent to <4> (exact)
    cover=[{0,1},{2,3},{4,5},{6}]
    M=[[Fraction(0)]*7 for _ in range(7)]
    for j,C in enumerate(cover):
        for v in C: M[j][v]=Fraction(1, len(C))
    # apply M at each leg
    def apply_local(T,maps,d):
        outT={}
        for idx,val in T.items():
            # sparse row action
            rows=[]
            for j in range(d):
                rows.append([(o,maps[j][o][idx[j]]) for o in range(len(maps[j])) if maps[j][o][idx[j]]!=0])
            for comb in itertools.product(*rows):
                w=val
                for o,c in comb: w*=c
                key=tuple(o for o,c in comb)
                outT[key]=outT.get(key,Fraction(0))+w
        return {k:v for k,v in outT.items() if v!=0}
    MT=apply_local(L.tensor_clique_cover(3),[M,M,M],3)
    target={tuple([v]*3):Fraction(1) for v in range(4)}
    out["T_cover_equals_less4"]={"equal":MT==target,"support_size":len(MT),"nonzeros":{str(k):L.rational_str(v) for k,v in MT.items()}}

    # ---- 3. Gaussian cut integral on placements
    placements3={
      "equilateral":placement_equilateral(),
      "regular_heptagon? no d=3 uses equilateral-like":placement_regular(3,1.0),
      "collinear":placement_collinear(3),
      "scalene":[(0.0,0.0),(1.3,0.2),(0.4,0.9)],
    }
    cut_vals={}
    for name,T in tensors.items():
        d=len(next(iter(T)))
        if d!=3: continue
        ranks=cut_ranks(T,3,N)
        vals={}
        for pname,pts in placements3.items():
            I,W=gaussian_cut_integral(T,3,N,pts,ranks)
            phi=2.0**(I/W) if W>0 else float('nan')
            vals[pname]={"I_bits":I,"W":W,"phi_cut":phi,"ratio_I_over_W":I/W}
        cut_vals[name]={"ranks":{str(k):v for k,v in ranks.items()},"placements":vals}
        print("cut-integral",name,{pn:round(vv["phi_cut"],8) for pn,vv in vals.items()},flush=True)
    out["gaussian_cut_integral"]=cut_vals

    # ---- 4. non-additivity of the cut integral (paper's 1D example)
    # points 0,1,2 on a line; X = D_{12}(d), Y = D_{23}(d) placed on the 3 points
    # direct sum X (+) Y has at each cut rank r_X + r_Y.
    dsize=3
    # ranks of the direct sum across the 3 cuts (subsets of {0,1,2}):
    # X: shared label on legs {0,1}: r=dsize iff cut separates 0 and 1 else 1
    # Y: shared label on legs {1,2}: r=dsize iff cut separates 1 and 2 else 1
    # For a chain cut S={0} : X separates? {0} vs{1,2} separates 0,1 -> d; Y not ->1 ; sum=d+1
    # S={0,1}: X not ->1 ; Y separates 1,2 -> d ; sum=d+1
    pts=[(0.0,0.0),(1.0,0.0),(2.0,0.0)]
    # compute I for direct sum and for X,Y separately using synthetic ranks
    def I_from_ranks(ranks,d=3):
        I,W=gaussian_cut_integral(None,d,N,pts,ranks)
        return I,W
    rx={}; ry={}
    for S in L.cut_list(3):
        Sset=set(S)
        rx[S]=dsize if (0 in Sset)!=(1 in Sset) else 1
        ry[S]=dsize if (1 in Sset)!=(2 in Sset) else 1
    rsum={S:rx[S]+ry[S] for S in rx}
    Ix,Wx=I_from_ranks(rx); Iy,Wy=I_from_ranks(ry); Isum,_=I_from_ranks(rsum)
    # The integrand for a direct sum is log2(rX+rY); compare pointwise integral:
    out["nonadditivity_cut_integral"]={"d":dsize,"I_X":Ix,"I_Y":Iy,"I_XplusY":Isum,"sum_I":Ix+Iy,
        "difference_bits":Isum-Ix-Iy,"strict_violation":Isum> Ix+Iy+1e-12,
        "note":"paper p.7: X=D12(d),Y=D23(d) on 0,1,2; ranks across the middle cut add to d+1"}
    print("nonadditivity",out["nonadditivity_cut_integral"],flush=True)

    # ---- 5. F_theta is not a geometric compatible system value (strict class)
    # abelian code C = {(x,y,x,x+y) : x,y in Z/2} on 4 legs, order 4, dim 2 each
    code=[]
    for x in (0,1):
        for y in (0,1):
            code.append((x,y,x,(x+y)%2))
    Tcode={c:Fraction(1) for c in code}
    rank_code={}
    for S in L.cut_list(4):
        Mx=L.flatten(Tcode,S,4,2)
        rank_code[S]=L.rank_Q(Mx)
    # 2D placement square for the 4 legs (normalized mean width etc.)
    pts4=[(0.0,0.0),(1.0,0.0),(1.0,1.0),(0.0,1.0)]
    I4,W4=gaussian_cut_integral(Tcode,4,2,pts4,rank_code)
    phi_geom=2.0**(I4/W4)
    # F_theta(T_C)=2 for all theta: single leg reduced density matrix uniform on rank2
    out["code_vs_Ftheta"]={
      "code":"C={(x,y,x,x+y)} subset F_2^4",
      "cut_ranks":{str(k):v for k,v in rank_code.items()},
      "square_placement":{"I_bits":I4,"W":W4,"phi_geometric":phi_geom},
      "F_theta_all_theta":2.0,
      "strictly_different":abs(phi_geom-2.0)>1e-9,
      "note":"F_theta(T_C)=2 (flattening upper bound 2^{sum theta_i log|pi_i C|}), while every geometric compatible system has the cut-integral value; hence F_theta does not extend to a geometric system"
    }
    print("code vs Ftheta",out["code_vs_Ftheta"],flush=True)

    # ---- 6. entropy functional fails restriction monotonicity (explicit)
    # Y = sum_i s_i e_i (x) u_i (x) v_i, X=(A (x) id (x) id)Y with A=diag(1,3,3)
    s=[0.9,0.3,0.3]
    import numpy as _np
    rhoY=[x*x for x in s]; Z=sum(rhoY)
    rhoX=[(s[0]*1)**2, (s[1]*3)**2, (s[2]*3)**2]; ZX=sum(rhoX)
    def ent(p):
        p=_np.array(p,dtype=float); p=p/p.sum()
        return float(-sum((pi*_np.log2(pi) for pi in p if pi>0)))
    out["entropy_not_monotone"]={"schmidt_squares_Y":rhoY,"schmidt_squares_X":rhoX,
      "H_Y_bits":ent(rhoY),"H_X_bits":ent(rhoX),"E_Y":2**ent(rhoY),"E_X":2**ent(rhoX),
      "X_is_restriction_of_Y":True,"monotonicity_violated":ent(rhoX)>ent(rhoY)+1e-12}
    print("entropy",out["entropy_not_monotone"],flush=True)

    os.makedirs(os.path.join(HERE,"..","outputs"),exist_ok=True)
    with open(os.path.join(HERE,"..","outputs","verify_core.json"),"w") as f:
        json.dump(out,f,indent=1,default=str)
    print("wrote verify_core.json")

if __name__=="__main__":
    main()
