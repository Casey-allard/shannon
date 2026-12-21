"""Phase 7 (2): linear-subspace face points at s=u1.

For a linear subspace K <= F7^n with K\\{0} contained in the allowed
zero-mode frequency set A_n={v: some coord in {3,4}}, the annihilator
H=K^perp (|H|=7^{n-dimK}) has uniform p_H in ker(R_n) cap Delta, hence is a
GLOBAL minimizer at s=u1 with m=theta^{-n}.  We enumerate stable 1D lines for
n=3..6, sample 2D subspaces at n=6 (the polynomial bound allows dim K <= n/3),
compute exact-ish entropy/Delta/Lambda/I_q/TRMI ratio for each.
"""
import itertools, json, math, sys
from fractions import Fraction as F
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np
getcontext().prec = 70
HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)
u = Decimal('0.5549581320873712')
for _ in range(25): u = u - (u**3-2*u**2-u+1)/(3*u**2-4*u-1)
theta = Decimal(7)/(1+2*u); lnu=u.ln(); lntheta=theta.ln(); ln7=Decimal(7).ln()
u_float=float(u)

def dot(a,b): return sum(x*y for x,y in zip(a,b)) % 7
def allowed(v): return any(x in (3,4) for x in v)
def enumerate_stable_lines(n):
    N=7**n; seen=set(); lines=[]
    for idx in range(1,N):
        v=tuple((idx//(7**(n-1-t)))%7 for t in range(n))
        if v in seen: continue
        orb=set(tuple((a*x)%7 for x in v) for a in range(1,7))
        seen |= orb
        if all(allowed(w) for w in orb): lines.append(v)
    return lines

def subspace_stats(n, basis):
    k=len(basis)
    # |H|=7^(n-k); S over h in H cap {-1,0,1}^n weighted u^{wt}*wt
    S=Decimal(0); mults=[]; zero_count=0
    for signs in itertools.product((0,1,-1), repeat=n):
        if all(dot(b, tuple(x%7 for x in signs))==0 for b in basis):
            wt=sum(1 for x in signs if x!=0)
            u_weight=u**wt
            S += u_weight * wt
            mults.append((wt,1))
            if wt==0: zero_count+=1
    # E = S / (|H| * m), m=theta^{-n}; Lambda=E/n
    m=theta**(-n); Hsize=Decimal(7**(n-k))
    E=S/(Hsize*m); Lam=E/Decimal(n)
    Hp=ln7*Decimal(n-k)
    Delta=(Hp - Decimal(n)*lntheta)/Decimal(n)
    I=Decimal(n)*Lam*lnu + Decimal(n)*lntheta
    ratio=Decimal(n)*Delta/I if I>0 else None
    # aggregate wt counts
    from collections import Counter
    cnt=Counter(wt for wt,_ in mults)
    return {"n":n,"dimK":k,"basis":[list(b) for b in basis],"H_size":7**(n-k),
            "H_p":str(Hp),"Delta":str(Delta),"Delta_float":float(Delta),
            "Lambda":str(Lam),"Lambda_float":float(Lam),"I_q":str(I),"I_q_float":float(I),
            "TRMI_ratio":str(ratio) if ratio is not None else None,
            "TRMI_ratio_float":float(ratio) if ratio is not None else None,
            "wt_counts_in_Hamming_cube":dict(cnt),
            "H_floor_(2/3)nln7_ratio": float(Hp / (Decimal(2)/Decimal(3)*Decimal(n)*ln7))}

out={"u1":str(u),"theta":str(theta),"results":{}}
for n in [3,4,5,6]:
    lines=enumerate_stable_lines(n)
    print("n",n,"stable 1D lines",len(lines),flush=True)
    rows=[subspace_stats(n,[v]) for v in lines[:200]]  # cap output; for n6 many lines; store first 200 stats
    if n==6 and len(lines)>200:
        # choose a diverse deterministic sample:
        idxs=np.linspace(0,len(lines)-1,200).astype(int)
        rows=[subspace_stats(n,[lines[i]]) for i in sorted(set(idxs.tolist()))]
    # also direct-sum 2D subspaces for n=6 from stable lines in first block x second block
    extra=[]
    if n==6:
        lines3=enumerate_stable_lines(3)
        # direct sums (k1,0,0,0)&(0,0,0,k2) using coordinate split 3+3
        for k1 in lines3:
            for k2 in lines3:
                b1=tuple(k1)+(0,0,0); b2=(0,0,0)+tuple(k2)
                extra.append(subspace_stats(n,[b1,b2]))
        # random pairs of stable n=6 lines; check span all nonzero allowed
        rng=np.random.default_rng(777)
        other=[]; seen_keys=set()
        for _ in range(1200):
            a=tuple(int(x) for x in rng.integers(0,7,size=6)); b=tuple(int(x) for x in rng.integers(0,7,size=6))
            if a==(0,)*6 or b==(0,)*6: continue
            if all(x==0 for x in a) or all(x==0 for x in b): continue
            # canonical basis key (upper triangular RREF-ish simple)
            allok=True
            for al in range(7):
                for be in range(7):
                    if al==0 and be==0: continue
                    v=tuple((al*a[i]+be*b[i])%7 for i in range(6))
                    if not allowed(v): allok=False; break
                if not allok: break
            if not allok: continue
            # RREF canonicalization over F7
            basis=[list(a),list(b)]; piv=[]
            rows2=basis
            r=0
            for col in range(6):
                pivrow=None
                for rr in range(r,2):
                    if rows2[rr][col]%7!=0: pivrow=rr; break
                if pivrow is None: continue
                rows2[r],rows2[pivrow]=rows2[pivrow],rows2[r]
                inv=pow(rows2[r][col],-1,7)
                rows2[r]=[(x*inv)%7 for x in rows2[r]]
                for rr in range(2):
                    if rr!=r and rows2[rr][col]%7!=0:
                        fac=rows2[rr][col]%7
                        rows2[rr]=[(rows2[rr][i]-fac*rows2[r][i])%7 for i in range(6)]
                r+=1
                if r==2: break
            key=tuple(tuple(row) for row in sorted(tuple(row) for row in rows2))
            if key not in seen_keys:
                seen_keys.add(key); other.append(key)
        other_stats=[subspace_stats(n,[tuple(row) for row in key]) for key in other]
        all6=rows+extra+other_stats
        ratios=[r["TRMI_ratio_float"] for r in all6 if r["TRMI_ratio_float"] is not None]
        out["results"]["6"]={"n_stable_lines":len(lines),"n_dim1_sampled":len(rows),
                             "n_direct_sum_2D":len(extra),"n_other_2D_found_random":len(other_stats),
                             "min_TRMI_ratio_1D":min(r["TRMI_ratio_float"] for r in rows),
                             "min_TRMI_ratio_2D_direct":min(r["TRMI_ratio_float"] for r in extra),
                             "min_TRMI_ratio_2D_other":(min(r["TRMI_ratio_float"] for r in other_stats) if other_stats else None),
                             "min_TRMI_ratio_all":min(ratios),
                             "max_dim_found":max(r["dimK"] for r in all6),
                             "min_Delta_float":min(r["Delta_float"] for r in all6),
                             "H_floor_minus_Delta":float(Decimal(2)/Decimal(3)*Decimal(6)*ln7 - Decimal(str(min(r["Delta_float"] for r in all6)))),
                             "examples_best":sorted(all6,key=lambda r:r["TRMI_ratio_float"])[:3]}
        print("n=6 direct2D",len(extra),"other2D",len(other_stats),"min ratio",min(ratios),flush=True)
    else:
        ratios=[r["TRMI_ratio_float"] for r in rows]
        out["results"][str(n)]={"n_stable_lines":len(lines),"n_dim1_sampled":len(rows),
                                "min_TRMI_ratio":min(ratios),"max_TRMI_ratio":max(ratios),
                                "min_Delta_float":min(r["Delta_float"] for r in rows),
                                "max_Delta_float":max(r["Delta_float"] for r in rows),
                                "examples_best":sorted(rows,key=lambda r:r["TRMI_ratio_float"])[:3]}
        print("n",n,"min ratio",min(ratios),"max",max(ratios),"minDelta",min(r["Delta_float"] for r in rows),flush=True)
# summary comparisons
out["summary"]={"known_hyperplane_3_ratio":0.09341109194701235,
                "known_delta0":0.09801154512348406,
                "note":"uniform on H=K^perp for linear K subset allowed; polynomial bound dim K <= n/3 (lead verified). Direct sums of 3-block lines give same ratio .093411091947 and Delta=delta0 at n=6."}
(OUT/"01_linear_subgroups.json").write_text(json.dumps(out,indent=2))
print("wrote",OUT/"01_linear_subgroups.json")
