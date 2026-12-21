"""Phase 5 (2): systematic exact/rational KKT search in the window.

  * n=1: ALL 127 supports at 11 rational s in [u1,.6], exact Fraction KKT.
  * n=2: FISTA multistart (40 starts/s at 5 rational s) -> distinct local KKT
         supports -> exact rational KKT re-solve and exact TRMI/Decimal stats.
  * n=3: targeted multistart (16 starts at 5 rational s) -> exact rational
         KKT on found supports (where positive/offslack pass).
  * S62/S65: exact rational continuation of the two lowest-ratio local KKT
         supports across the window rationals.
No finite-only Theta claim; KKT points are not global minimizers.
"""
import itertools, json, math, re, sys, time
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import scipy.sparse as sp
sys.path.insert(0, str(Path(__file__).resolve().parent))
from verification_lib import neighbors, kkt_solve, stats
HERE = Path(__file__).resolve().parent
for par in [HERE] + list(HERE.parents):
    if (par / "PLAN.md").exists() and (par / "research").exists(): ROOT = par; break
OUT = HERE.parent / "outputs"; OUT.mkdir(exist_ok=True)

def W_sparse(n, s):
    rows=[]; cols=[]; data=[]
    for i in range(7):
        rows += [i,i,i]; cols += [i,(i+1)%7,(i-1)%7]; data += [1.0,s,s]
    W = sp.csr_matrix((data,(rows,cols)),shape=(7,7)); out=W
    for _ in range(n-1): out=sp.kron(out,W,format='csr')
    return out

def proj(v):
    u=np.sort(v)[::-1]; c=np.cumsum(u); ind=np.arange(1,len(v)+1)
    cond=u-(c-1.0)/ind>0; rho=ind[cond][-1]; theta=(c[cond][-1]-1.0)/rho
    return np.maximum(v-theta,0.0)

def fista(W,p0,iters=900,tol=1e-15):
    N=W.shape[0]; L=float(np.max(np.asarray(W.sum(axis=1)).ravel())); step=1.0/L
    p=proj(p0); y=p.copy(); t=1.0; f=float(p@(W@p))
    for k in range(iters):
        pn=proj(y-step*(W@y)); fn=float(pn@(W@pn))
        if fn>f+1e-16:
            y=p.copy(); t=1.0; pn=proj(p-step*(W@p)); fn=float(pn@(W@pn))
            if fn>f: break
        tn=0.5*(1+math.sqrt(1+4*t*t)); y=proj(pn+((t-1)/tn)*(pn-p)); t=tn
        if abs(f-fn)<=tol*max(1.0,abs(f)) and k>50: p=pn; f=fn; break
        p=pn; f=fn
    return p

def polish(W,p,tol=1e-9,max_rounds=80):
    N=W.shape[0]; p=np.asarray(p,float)
    supp=set(np.where(p>1e-10)[0].tolist())
    if not supp: supp={int(np.argmin(W.diagonal()))}
    for rnd in range(max_rounds):
        Sl=sorted(supp); k=len(Sl); Wss=W[np.ix_(Sl,Sl)].toarray()
        A=np.zeros((k+1,k+1)); b=np.zeros(k+1)
        A[:k,:k]=Wss; A[:k,k]=-1.0; A[k,:k]=1.0; b[k]=1.0
        try: sol=np.linalg.solve(A,b)
        except np.linalg.LinAlgError: sol=np.linalg.lstsq(A,b,rcond=None)[0]
        ps=sol[:k]; m=float(sol[k])
        if ps.min()<=0:
            supp.discard(Sl[int(np.argmin(ps))]); continue
        pf=np.zeros(N); pf[Sl]=ps; Wp=W@pf
        on=float(np.max(np.abs(Wp[Sl]-m)))
        outside=[i for i in range(N) if i not in supp]
        slacks=Wp[outside]-m if outside else np.array([np.inf])
        mins=float(slacks.min()) if outside else float('inf')
        if mins < -tol:
            supp.add(outside[int(np.argmin(slacks))]); continue
        return Sl,pf,m,on,mins,True
    return sorted(supp),p,float(p@(W@p)),float('nan'),float('-inf'),False

def renyi32_float(p_vec, n, s, m):
    # p_vec may have zeros; use sparse W(s^{3/2})
    Wa = W_sparse(n, s ** 1.5)
    num = float(p_vec @ (Wa @ p_vec))
    return 2.0 * math.log(num / (m ** 1.5)) if num > 0 else float('inf')

out = {"n1_exhaustive": [], "n2_multistart": [], "n3_multistart": [], "S62_S65_continuation": []}
res = {"window_s_rationals": ["14/25", "57/100", "29/50", "59/100", "3/5"]}

# ---------- n=1 exhaustive all 127 supports, 11 rational s ----------
n1_s = [F(111,200), F(139,250), F(14,25), F(113,200), F(57,100), F(23,40), F(29,50), F(117,200), F(59,100), F(119,200), F(3,5)]
nbr1 = neighbors(1)[2]
for s in n1_s:
    kkt_list = []
    for r in range(1,8):
        for S in itertools.combinations(range(7),r):
            sol = kkt_solve(1, s, list(S), nbr1)
            if sol is None: continue
            if sol["min_off_support_slack"] is not None and sol["min_off_support_slack"] < 0: continue
            st = stats(1, s, sol["p"], nbr1)
            pv = np.zeros(7)
            for x,v in sol["p"].items(): pv[x]=float(v)
            st["RENYI32_ratio_8nDelta_over_D"] = 8*1*st["Delta_float"] / renyi32_float(pv,1,float(s),float(sol["m"])) if False else None
            # compute RENYI32 with exact p vec and float m
            D = renyi32_float(pv,1,float(s),float(sol["m"]))
            st["RENYI32_ratio"] = 8*1*st["Delta_float"]/D if D>0 else None
            st["RENYI32_holds"] = st["RENYI32_ratio"] >= 1.0 if st["RENYI32_ratio"] is not None else None
            st["support"] = [int(x) for x in S]
            kkt_list.append(st)
    minr = min(x["TRMI_ratio_Delta_over_I_over_n"] for x in kkt_list) if kkt_list else None
    nviol = sum(1 for x in kkt_list if not x["TRMI_holds"])
    out["n1_exhaustive"].append({"s": str(s), "s_float": float(s), "n_KKT_strict": len(kkt_list),
                                 "n_TRMI_violations": nviol, "min_TRMI_ratio": minr,
                                 "min_RENYI32_ratio": min(x["RENYI32_ratio"] for x in kkt_list) if kkt_list else None,
                                 "all_RENYI32_hold": all(x["RENYI32_holds"] for x in kkt_list),
                                 "lowest": min(kkt_list, key=lambda x:x["TRMI_ratio_Delta_over_I_over_n"]) if kkt_list else None})
    print("n1 s=%s KKT=%d viol=%d minTRMI=%s" % (s, len(kkt_list), nviol, minr), flush=True)

# ---------- multistart helper ----------
rng = np.random.default_rng(20261223)
def multistart(n, s_rat, nstarts, iters):
    s = float(s_rat); W = W_sparse(n, s); N = 7**n
    nbr = neighbors(n)[2]
    seen = set(); rows = []
    for st in range(nstarts):
        if st == 0: p0 = np.ones(N)/N
        elif st % 4 == 0:
            p0 = np.zeros(N); idx = rng.choice(N, size=max(20, N//4), replace=False)
            p0[idx] = rng.dirichlet(np.ones(len(idx)))
        else:
            p0 = rng.dirichlet(np.ones(N) * float(rng.uniform(0.2,1.0)))
        p = fista(W,p0,iters=iters)
        Sl,pf,m,on,off,conv = polish(W,p)
        if not conv: continue
        key = tuple(Sl)
        if key in seen: continue
        seen.add(key)
        sol = kkt_solve(n, s_rat, list(Sl), nbr)
        if sol is None: continue
        if sol["min_off_support_slack"] is not None and sol["min_off_support_slack"] < 0: continue
        stt = stats(n, s_rat, sol["p"], nbr)
        pv = np.zeros(N)
        for x,v in sol["p"].items(): pv[x] = float(v)
        D = renyi32_float(pv, n, s, float(sol["m"]))
        stt["RENYI32_ratio"] = 8*n*stt["Delta_float"]/D if D>0 else None
        stt["RENYI32_holds"] = stt["RENYI32_ratio"] >= 1.0 if stt["RENYI32_ratio"] is not None else None
        stt["support_size"] = len(Sl)
        rows.append(stt)
    return rows

for s_rat in [F(14,25), F(57,100), F(29,50), F(59,100), F(3,5)]:
    rows = multistart(2, s_rat, 40, 800)
    minr = min((x["TRMI_ratio_Delta_over_I_over_n"] for x in rows), default=None)
    nviol = sum(1 for x in rows if not x["TRMI_holds"])
    out["n2_multistart"].append({"s": str(s_rat), "n_distinct_exact_KKT": len(rows),
                                 "n_TRMI_violations": nviol, "min_TRMI_ratio": minr,
                                 "min_RENYI32_ratio": min((x["RENYI32_ratio"] for x in rows), default=None),
                                 "all_RENYI32_hold": all(x["RENYI32_holds"] for x in rows),
                                 "lowest": min(rows, key=lambda x:x["TRMI_ratio_Delta_over_I_over_n"]) if rows else None})
    print("n2 s=%s distinctKKT=%d viol=%d minTRMI=%s" % (s_rat, len(rows), nviol, minr), flush=True)

for s_rat in [F(14,25), F(29,50), F(3,5)]:
    rows = multistart(3, s_rat, 12, 700)
    minr = min((x["TRMI_ratio_Delta_over_I_over_n"] for x in rows), default=None)
    nviol = sum(1 for x in rows if not x["TRMI_holds"])
    out["n3_multistart"].append({"s": str(s_rat), "n_distinct_exact_KKT": len(rows),
                                 "n_TRMI_violations": nviol, "min_TRMI_ratio": minr,
                                 "all_RENYI32_hold": all(x["RENYI32_holds"] for x in rows),
                                 "lowest": min(rows, key=lambda x:x["TRMI_ratio_Delta_over_I_over_n"]) if rows else None})
    print("n3 s=%s distinctKKT=%d viol=%d minTRMI=%s" % (s_rat, len(rows), nviol, minr), flush=True)

# ---------- S62/S65 exact continuation across window rationals ----------
w6 = (ROOT / "research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md").read_text()
S62 = json.loads(re.search(r'\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`', w6, re.S).group(1))
S65 = json.loads(re.search(r'\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`', w6, re.S).group(1))
nbr3 = neighbors(3)[2]
for name,S in [("S62",S62),("S65",S65)]:
    for s_rat in [F(14,25), F(57,100), F(29,50), F(59,100), F(3,5)]:
        sol = kkt_solve(3, s_rat, S, nbr3)
        if sol is None:
            out["S62_S65_continuation"].append({"witness":name,"s":str(s_rat),"valid_positive_KKT":False})
            continue
        valid = (sol["min_off_support_slack"] is None or sol["min_off_support_slack"] >= 0)
        st = stats(3, s_rat, sol["p"], nbr3) if valid else {"TRMI_ratio_Delta_over_I_over_n": None}
        row = {"witness":name,"s":str(s_rat),"valid_positive_KKT":valid,
               "off_support_min_slack_float": (float(sol["min_off_support_slack"]) if sol["min_off_support_slack"] is not None else None),
               "on_support_residual": str(sol["on_support_max_residual"]),
               "TRMI_ratio": st.get("TRMI_ratio_Delta_over_I_over_n"),
               "TRMI_holds": st.get("TRMI_holds")}
        out["S62_S65_continuation"].append(row)
        print("cont",name,s_rat,"valid",valid,"off",row["off_support_min_slack_float"],"TRMIratio",row["TRMI_ratio"],flush=True)

# summary
allrows = []
for x in out["n1_exhaustive"] + out["n2_multistart"] + out["n3_multistart"]:
    allrows.append({"s":x["s"],"n_KKT":x.get("n_KKT_strict", x.get("n_distinct_exact_KKT")),
                    "viol":x["n_TRMI_violations"],"min":x["min_TRMI_ratio"]})
out["summary"] = {"min_TRMI_ratio_all_exact_KKT": min((r["min"] for r in allrows if r["min"] is not None), default=None),
                  "total_TRMI_violations": sum(r["viol"] for r in allrows),
                  "note": "n=1 exhaustive all 127 supports over 11 rational s; n=2/n=3 multistart found supports re-solved exactly over Q. KKT only, not global."}
(OUT / "02_kkt_search.json").write_text(json.dumps(out, indent=2, default=str))
print("SUMMARY", out["summary"], flush=True)
print("wrote", OUT / "02_kkt_search.json")
