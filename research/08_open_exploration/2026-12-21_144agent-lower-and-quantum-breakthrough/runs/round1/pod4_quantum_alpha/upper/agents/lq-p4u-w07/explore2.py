import math, json
import numpy as np
import explore_local as E

rng = np.random.default_rng(20261222)
E.rng = rng
N = 60000
cand = {
 "psi-d": lambda z: z["psi"] - z["d"],
 "psi-normR": lambda z: z["psi"] - z["normR"],
 "normR^2/(1+sqrt(t))^2-psi": lambda z: z["normR"]**2/(1+math.sqrt(max(z["t"],0)))**2 - z["psi"],
 "p-1": lambda z: z["p"]-1,
 "q-t": lambda z: z["q"]-z["t"],
 "normR-(2-d)": lambda z: z["normR"]-(2-z["d"]),
 "F-sqrt(t)": lambda z: z["F"]-math.sqrt(max(z["t"],0)),
 "t-F": lambda z: z["t"]-z["F"],
 "F^2-s": lambda z: z["s"]-z["F"]**2,
 "F^2-u": lambda z: z["u"]-z["F"]**2,
 "s-rho": lambda z: z["s"]-z["rho"],
 "s-(rho+u)/2": lambda z: z["s"]-(z["rho"]+z["u"])/2,
 "u-s": lambda z: z["u"]-z["s"],
 "s-t": lambda z: z["s"]-z["t"],
 "psi-2d+normR": lambda z: z["psi"] - (2*z["d"]-z["normR"]),
 "psi-(1-sqrt(t))^2": lambda z: (1-math.sqrt(max(z["t"],0)))**2 - z["psi"],
 "F-s": lambda z: z["F"]-z["s"],
 "u-t^2": lambda z: z["t"]**2-z["u"],
 "d^2-u": lambda z: z["u"]-z["d"]**2,
 "psi*2 - d": lambda z: 2*z["psi"]-z["d"],
 "(d-psi)*2 - (p-q?)": lambda z: (z["d"]-z["psi"]) - z["d"],
}
keys=["d","t","p","q","psi","F","rho","s","u","normR"]
mins={k:1e30 for k in keys}; maxs={k:-1e30 for k in keys}
viol={k:{"max":-1e30,"count":0,"worst":None} for k in cand}
ratio_store={}
ratios={"p/q":lambda z:z["p"]/z["q"] if z["q"]>1e-13 else None,
        "F/sqrt(t)":lambda z:z["F"]/math.sqrt(z["t"]) if z["t"]>1e-13 else None,
        "psi/d":lambda z:z["psi"]/z["d"] if z["d"]>1e-13 else None,
        "psi/normR":lambda z:z["psi"]/z["normR"] if z["normR"]>1e-13 else None,
        "psi*rho/s?":lambda z: z["psi"]/z["d"] if z["d"]>1e-13 else None,
        "(F-t)/q":lambda z:(z["F"]-z["t"])/z["q"] if z["q"]>1e-13 else None,
        "(d-psi)/q":lambda z:(z["d"]-z["psi"])/z["q"] if z["q"]>1e-13 else None,
        "q/d":lambda z:z["q"]/z["d"] if z["d"]>1e-13 else None,
        "u/t^2":lambda z:z["u"]/z["t"]**2 if z["t"]>1e-13 else None,
        "s/t":lambda z:z["s"]/z["t"] if z["t"]>1e-13 else None,
        "psi/(normR^2/(1+sqrt(t))^2)":lambda z: z["psi"]/(z["normR"]**2/(1+math.sqrt(max(z["t"],0)))**2) if z["normR"]>1e-13 else None,
        }
ratio_stats={k:{"min":1e30,"max":-1e30,"min_sample":None,"max_sample":None} for k in ratios}
bad=0
for it in range(N):
    H,As=E.sample_local()
    ok=np.linalg.eigvalsh(H).min()>=-1e-10
    for A in As:
        ok=ok and np.linalg.eigvalsh(E.herm(A)).min()>=-1e-9 and np.linalg.eigvalsh(E.herm(H-A)).min()>=-1e-8
    for i in range(len(As)):
        for j in range(i): ok=ok and np.linalg.norm(As[i]@As[j])<1e-7
    if not ok:
        bad+=1; continue
    z=E.quant(H,As)
    for k in keys:
        mins[k]=min(mins[k],z[k]); maxs[k]=max(maxs[k],z[k])
    for name,f in cand.items():
        v=f(z)
        if v>viol[name]["max"]:
            viol[name]["max"]=v; viol[name]["worst"]=(it,{k:z[k] for k in keys})
        if v>1e-7: viol[name]["count"]+=1
    for name,rf in ratios.items():
        r=rf(z)
        if r is None or not math.isfinite(r): continue
        st=ratio_stats[name]
        if r<st["min"]:
            st["min"]=r; st["min_sample"]=(it,{k:z[k] for k in keys})
        if r>st["max"]:
            st["max"]=r; st["max_sample"]=(it,{k:z[k] for k in keys})
print("bad",bad,"N",N)
print("mins",{k:round(v,6) for k,v in mins.items()})
print("maxs",{k:round(v,6) for k,v in maxs.items()})
for name in cand:
    print(f"{name:30s} max={viol[name]['max']:.6g} count={viol[name]['count']} worst={viol[name]['worst'][1] if viol[name]['worst'] else None}")
for name in ratios:
    st=ratio_stats[name]
    print(f"ratio {name:28s} min={st['min']:.6g} @ {st['min_sample'][1] if st['min_sample'] else None}")
    print(f"      {'':28s} max={st['max']:.6g} @ {st['max_sample'][1] if st['max_sample'] else None}")
