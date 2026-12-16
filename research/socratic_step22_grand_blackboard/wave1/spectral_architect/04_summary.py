"""04: combine type-class data (n=2,3): lambda(P), alpha(T_P), Haemers, H_f, comparison to lambda(p*)."""
import json, math, itertools
from collections import defaultdict

lam = json.load(open("results/02b_type_lambdas.json"))
tc  = json.load(open("results/03_minrank_typeclasses.json"))
tc1 = json.load(open("results/02a_typeclasses.json"))
mm  = json.load(open("results/01_marton.json"))
pstar = mm["pstar"]; lamstar = mm["lambda_pstar_TH"]

# map counts -> lam
def key(c): return ",".join(map(str,c))
for n in ("2","3"):
    assert set(lam[n].keys()) == set(key(c) for c in itertools.product(range(int(n)+1), repeat=5) if sum(c)==int(n))

# sanity: splitting identity lambda(P)+lambda(sigma P)=H(P), sigma i->2i
sigma=[0,2,4,1,3]
bad=0; maxbad=0
for n in ("2","3"):
    for k,v in lam[n].items():
        c=list(map(int,k.split(",")))
        cs=[0]*5
        for i in range(5): cs[sigma[i]] += c[i]
        ps=lam[n][key(cs)]
        resid=v["lam_TH"]+ps["lam_TH"]-v["H"]
        maxbad=max(maxbad,abs(resid))
        if abs(resid)>1e-6: bad+=1
print("splitting identity lambda(P)+lambda(sigma P)=H(P): max |resid| =",maxbad,"bad:",bad)

# alpha/haemers map from tc: group representative
sigmap={}
for n in ("2","3"):
    for rec in tc[n]:
        for c in rec["all_counts"]:
            sigmap[(n,key(c))]=rec

rows=[]
for n in ("2","3"):
    for k,v in lam[n].items():
        rec=sigmap[(n,k)]
        a=rec["alpha"]; Hf=rec.get("H_F2") or rec.get("H_Q_rand") or rec.get("alpha")
        # we argued H_f = alpha for all these small classes; take H^F values
        rate=math.log(a)/int(n) if a>0 else 0.0
        rows.append(dict(n=int(n), counts=list(map(int,k.split(","))), lam=v["lam_TH"], H=v["H"],
                         alpha=a, H2=rec.get("H_F2"), H3=rec.get("H_F3"), HQ=rec.get("H_Q_rand"),
                         rate=rate, gap=v["lam_TH"]-rate, L1_to_pstar=sum(abs(int(x)/int(n)-y) for x,y in zip(k.split(","),pstar))))

# per-type results
print("n=2,3 type count:",len(rows))
from collections import Counter
print(Counter((r["n"], r["alpha"], round(r["lam"],6)) for r in rows))
print()
print("Cases with BOUND STRICTLY BELOW lambda(P): rate < lam(P):")
pos=[r for r in rows if r["gap"]>1e-9]
for r in pos[:80]:
    print("  n=%d counts=%s lam=%.6f alpha=%d rate=%.6f gap=%.6f"%(r["n"],r["counts"],r["lam"],r["alpha"],r["rate"],r["gap"]))
print("num below:",len(pos)," / ",len(rows))
print("cases equal:",sum(1 for r in rows if abs(r["gap"])<=1e-9))

# nearest types to pstar
print()
print("pstar=",pstar,"lambda(pstar)=",lamstar)
for n in (2,3,4,5,6,10,20):
    k="nearest_type_n%d"%n
    print(k, mm[k]["counts"], "L1", round(mm[k]["L1_to_pstar"],4), "lambda", round(mm[k]["lambda_TH"],6))
# exact n=2,3 nearest:
for n in (2,3):
    r=min(rows,key=lambda r:(r["n"]!=n, r["L1_to_pstar"]))
    print("nearest n=%d:"%n, r)

# W32.3-window / calibration numbers
out=dict(pstar=pstar, lamstar=lamstar, rows=rows,
         below=[r for r in pos], equal_count=sum(1 for r in rows if abs(r["gap"])<=1e-9),
         splitting_maxresid=maxbad)
json.dump(out, open("results/04_summary.json","w"), indent=1)
