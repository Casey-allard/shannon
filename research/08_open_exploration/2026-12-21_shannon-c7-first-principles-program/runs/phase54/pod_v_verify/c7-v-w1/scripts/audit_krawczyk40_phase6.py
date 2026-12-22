#!/usr/bin/env python3
"""Exact-rational Krawczyk40 audit of Pod T phase6 symmetric ansatz certificates.
E77_* T invariant under swap (a,b), maps[a]=maps[b]=M, remaining C; 56 vars.
40 distinct output rows cover all 64 by exact swap symmetry. Exact Fraction
interval verification (center den1e6, exact F0/J, rational B den1e8, exact X box).
"""
from __future__ import annotations
import hashlib, json, sys
from fractions import Fraction
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path: sys.path.insert(0, str(ROOT))
if str(Path(__file__).resolve().parent) not in sys.path: sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_krawczyk40_exact as a40
F = Fraction
PHASE6 = ROOT.parents[1]; RUNS = ROOT.parents[2]
P = PHASE6 / "pod_t_tensor" / "agents" / "c7-t-w3" / "outputs" / "p6_krawczyk40_all.json"
E77P = RUNS / "phase2" / "pod_t_tensor" / "agents" / "c7-t-w4" / "outputs" / "escape77_milp.json"
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):
    with open(p,encoding="utf-8") as f: return json.load(f)
def distinct_rows(swap):
    rows=[]
    for o0 in range(4):
        for o1 in range(4):
            for o2 in range(4):
                o=[o0,o1,o2]
                if o[swap[0]]<=o[swap[1]]: rows.append(o0*16+o1*4+o2)
    return rows
def get_T(name):
    e=load(E77P); i=int(name.split("_")[1]); O=[tuple(int(x) for x in t) for t in e["supports"][i]["O"]]
    T={(v,v,v):F(1) for v in range(7)}
    for t in O: T[t]=F(1)
    return T
def main():
    data=load(P); out={"script":"scripts/audit_krawczyk40_phase6.py","source":str(P),"source_sha256":sha(P),"families":{}}
    names=sys.argv[1:] if len(sys.argv)>1 else sorted([nm for nm,r in data.get("families",{}).items() if r.get("status")=="KRAWCZYK40_PASS_ALL_40_DISTINCT_EQUATIONS"])
    for nm in names:
        r=data["families"][nm]
        if not r.get("xstar_maps_flat_float_56"):
            out["families"][nm]={"error":"no persisted xstar"}; continue
        swap=tuple(r["swap"]); T=get_T(nm); xst=r["xstar_maps_flat_float_56"]
        D=10**6; x0=[F(int(round(float(v)*D)),D) for v in xst]
        rows=distinct_rows(swap); triples=[(q//16,(q//4)%4,q%4) for q in rows]
        free=list(r["free_vars"]); fixed=list(r["fixed_vars"])
        Phi=a40.phi_exact(x0,swap,T)
        F0=[Phi[o]-(F(1) if o[0]==o[1]==o[2] else F(0)) for o in triples]
        cols=[]
        for c in free:
            if c<28:
                row,u=divmod(c,7); d=a40.deriv_exact(x0,swap,T,"M",row,u)
            else:
                row,u=divmod(c-28,7); d=a40.deriv_exact(x0,swap,T,"C",row,u)
            cols.append([d[o] for o in triples])
        J=[[cols[j][i] for j in range(40)] for i in range(40)]
        import numpy as np
        Jnum=np.array([[float(J[i][j]) for j in range(40)] for i in range(40)]); Bf=np.linalg.inv(Jnum)
        attempts={}; accepted=None
        for Bden in (10**8,10**10):
            B=[[F(int(round(float(Bf[i][j])*Bden)),Bden) for j in range(40)] for i in range(40)]
            for r0 in (F(1,10**6),F(2,10**6),F(3,10**6)):
                X=[None]*56
                for k in range(56):
                    X[k]=(x0[k]-r0,x0[k]+r0) if k in set(free) else (x0[k],x0[k])
                Miv=[[X[r*7+c] for c in range(7)] for r in range(4)]
                Civ=[[X[28+r*7+c] for c in range(7)] for r in range(4)]
                mapsiv=[None,None,None]; mapsiv[swap[0]]=Miv; mapsiv[swap[1]]=Miv
                rem=[k for k in range(3) if k not in swap][0]; mapsiv[rem]=Civ
                ivcols=[]
                for c in free:
                    if c<28:
                        row,u=divmod(c,7); d=a40.deriv_interval(mapsiv,T,"M",row,u,swap)
                    else:
                        row,u=divmod(c-28,7); d=a40.deriv_interval(mapsiv,T,"C",row,u,swap)
                    ivcols.append([d[o] for o in triples])
                Jiv=[[ivcols[j][i] for j in range(40)] for i in range(40)]
                Biv=[[(B[i][j],B[i][j]) for j in range(40)] for i in range(40)]
                ziv=[a40.iv_matvec([Biv[i]],F0iv)[0] for i in range(40)] if False else None
                F0iv=[(v,v) for v in F0]
                ziv=[a40.iv_matvec([Biv[i]],F0iv)[0] for i in range(40)]
                BJ=a40.iv_matmul(Biv,Jiv)
                Iiv=[[(F(1),F(1)) if i==j else (F(0),F(0)) for j in range(40)] for i in range(40)]
                Mmat=[[a40.iv_sub(Iiv[i][j],BJ[i][j]) for j in range(40)] for i in range(40)]
                m_ivs=[(x0[free[t]],x0[free[t]]) for t in range(40)]
                Xsel=[(x0[free[t]]-r0,x0[free[t]]+r0) for t in range(40)]
                dx=[a40.iv_sub(Xsel[t],m_ivs[t]) for t in range(40)]
                Mdx=a40.iv_matvec(Mmat,dx)
                Kx=[a40.iv_add(a40.iv_sub(m_ivs[t],ziv[t]),Mdx[t]) for t in range(40)]
                inc=all(Kx[t][0]>Xsel[t][0] and Kx[t][1]<Xsel[t][1] for t in range(40))
                margins=[min(Kx[t][0]-Xsel[t][0],Xsel[t][1]-Kx[t][1]) for t in range(40)]
                key=f"Bden={Bden},r={r0}"
                attempts[key]={"inclusion":bool(inc),"min_margin_float":float(min(margins))}
                print(nm,key,inc,float(min(margins)),flush=True)
                if inc and accepted is None:
                    accepted={"B_denominator":Bden,"radius_exact":str(r0),"min_margin_exact_float":float(min(margins)),"min_margin_exact_str":str(min(margins))}
                    break
            if accepted: break
        out["families"][nm]={"swap":list(swap),"n_distinct_equations":40,"all64_covered_by_swap_symmetry":len(rows)==40,"center_denominator":D,"exact_F0_max_abs_float":float(max(abs(v) for v in F0)),"attempts":attempts,"accepted":accepted,"exact_rational_krawczyk_inclusion":bool(accepted),"certifies":"real symmetric (A,B,C) with (A⊗B⊗C)T=D4 on all64 equations; Q(T)>=4"}
    out["status"]="EXACT_RATIONAL_KRAWCZYK40_PHASE6_COMPLETE"
    out["script_sha256"]=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (ROOT/"outputs"/"krawczyk40_phase6_exact_audit.json").write_text(json.dumps(out,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print("WROTE outputs/krawczyk40_phase6_exact_audit.json")
    return 0
if __name__=="__main__": raise SystemExit(main())
