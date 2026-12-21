#!/usr/bin/env python3
"""Exact-rational Fraction-interval Krawczyk audit of w3 broader certificates
in c7-t-w3/outputs/p4_krawczyk64_certificates.json, using the persisted xstar
maps and free/fixed variable lists (no numeric re-solve needed).
Usage: python audit_krawczyk_w3_batch.py 8 30
Outputs ../outputs/audit_krawczyk_w3_E77_<idx>.json/.log
"""
import sys, os, json, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fractions import Fraction
import numpy as np
import krawczyk_general as KG
import audit_krawczyk_w3 as AW3

P = [1000003, 1000033]
W3 = AW3.W3

def audit_idx(idx):
    t0=time.time()
    T, Tn, supp = AW3.build_T(idx)
    with open(os.path.join(W3, "outputs", "p4_krawczyk64_certificates.json")) as fh:
        certs = json.load(fh)
    keys = [k for k in certs if k.startswith("E77_%d_" % idx)]
    out = {"candidate_index": idx, "T_nnz": len(supp), "cert_keys": keys}
    if not keys:
        out["verdict"] = "REJECT: no certificate record"
        _save(out, idx); return out
    rec = certs[keys[0]]
    out["candidate"] = keys[0]
    out["w3_reported"] = {k: rec.get(k) for k in ["numeric_residual_best","max_maps_only_rank","zmax","radius","krawczyk_inclusion_64","min_margin","status"]}
    xstar = np.array(rec["xstar_maps_flat_float_84"], dtype=float)
    assert xstar.shape == (84,)
    free = rec["free_vars"]; fixed = rec["fixed_vars"]
    assert len(free)==64 and len(fixed)==20 and sorted(free+fixed)==list(range(84))
    xc = [Fraction(float(v)) for v in xstar]
    Jex = KG.jac_frac(xc, supp, list(range(84)))
    rk1 = KG.rank_mod_rows(KG.frac_m(Jex, P[0]), P[0])[0]
    rk2 = KG.rank_mod_rows(KG.frac_m(Jex, P[1]), P[1])[0]
    out["exact_rank_of_full_J_at_xstar_centers_mod_p"] = [rk1, rk2]
    Jsel = KG.jac_frac(xc, supp, free)
    Jsel_np = np.array([[float(Jsel[i][j]) for j in range(64)] for i in range(64)])
    out["Jsel_float_cond"] = float(np.linalg.cond(Jsel_np))
    Ynp = np.linalg.inv(Jsel_np)
    G0 = [a - Fraction(b) for a, b in zip(KG.phi_frac(xc, supp),
        [1 if (i == j == k) else 0 for i in range(4) for j in range(4) for k in range(4)])]
    out["max_abs_G_at_center_float"] = float(max(abs(v) for v in G0))
    out["num_nonzero_G_at_center"] = sum(1 for v in G0 if v != 0)
    trials=[]; verdict=None
    for yden in [10**7, 10**9, 10**6]:
        Yrat = [[Fraction(float(Ynp[i][j])).limit_denominator(yden) for j in range(64)] for i in range(64)]
        ry1 = KG.rank_mod_rows(KG.frac_m(Yrat, P[0]), P[0])[0]
        ry2 = KG.rank_mod_rows(KG.frac_m(Yrat, P[1]), P[1])[0]
        if ry1 < 64 or ry2 < 64: continue
        zvec=[]
        for i in range(64):
            ssum=Fraction(0)
            for j in range(64): ssum += Yrat[i][j]*G0[j]
            zvec.append(ssum)
        Yiv=[[(Yrat[i][j],Yrat[i][j]) for j in range(64)] for i in range(64)]
        Iiv=[[(Fraction(1),Fraction(1)) if i==j else (Fraction(0),Fraction(0)) for j in range(64)] for i in range(64)]
        for r in [Fraction(1,10**10), Fraction(1,10**9), Fraction(1,10**8), Fraction(1,10**7), Fraction(1,10**6), Fraction(1,10**5)]:
            xiv=[(v,v) for v in xc]
            for c in free: xiv[c]=(xc[c]-r, xc[c]+r)
            Jiv=KG.jac_interval(xiv, supp, free)
            YJ=KG.iv_matmul(Yiv, Jiv)
            Mmat=[[KG.iv_sub(Iiv[i][j], YJ[i][j]) for j in range(64)] for i in range(64)]
            dx=[(-r,r) for _ in range(64)]
            Mdx=KG.iv_matvec(Mmat, dx)
            Kiv=[]
            for i in range(64):
                base=xc[free[i]]-zvec[i]
                Kiv.append((base+Mdx[i][0], base+Mdx[i][1]))
            included=all(Kiv[i][0]>xc[free[i]]-r and Kiv[i][1]<xc[free[i]]+r for i in range(64))
            margins=[min(Kiv[i][0]-(xc[free[i]]-r),(xc[free[i]]+r)-Kiv[i][1]) for i in range(64)]
            maxw=max(Kiv[i][1]-Kiv[i][0] for i in range(64))
            tr={"Y_den_limit":yden,"Y_rank_mod_p":[ry1,ry2],"radius":str(r),"krawczyk_inclusion_64":bool(included),
                "min_margin_exact":str(min(margins)),"min_margin_float":float(min(margins)),"max_K_width_float":float(maxw)}
            trials.append(tr)
            print("idx",idx,"den",yden,"r",r,"included",included,"margin",float(min(margins)),flush=True)
            if included:
                verdict="ACCEPT: exact-rational Krawczyk inclusion on all 64 equations, full 64x64 square subsystem"
                break
        if verdict: break
    out["trials"]=trials
    out["verdict"]=verdict if verdict else "REJECT: exact-rational Krawczyk inclusion failed for tested rational preconditioners/radii"
    out["elapsed_s"]=time.time()-t0
    _save(out, idx)
    print("VERDICT", idx, out["verdict"], flush=True)
    return out

def _save(out, idx):
    os.makedirs(os.path.join(HERE,"..","outputs"),exist_ok=True)
    with open(os.path.join(HERE,"..","outputs","audit_krawczyk_w3_E77_%d.json"%idx),"w") as fh:
        json.dump(out, fh, indent=1)

if __name__=="__main__":
    for a in sys.argv[1:]:
        audit_idx(int(a))
