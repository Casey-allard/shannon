#!/usr/bin/env python3
"""Independent verification of RENYI(3/2) ratios 8 n Delta / D_{3/2} at exact
phase0 KKT/global points, using the exact supports/weights and the formula
D_{3/2}(q||p x p)=2 ln( p^T W_{s^{3/2}}^{tensor n} p / m^{3/2} )."""
import itertools, json, math, os, sys
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verify_entropy_points as V
def renyi32(rec, support, weights, s, n):
    ST=V.states(n)
    p = {ST[support[i]]: float(weights[i]) for i in range(len(support))}
    m = rec["m_float"] if "m_float" in rec else rec["m"]
    m = float(m)
    t = float(s) ** 1.5
    Et = 0.0
    for x, px in p.items():
        for y, py in p.items():
            a = V.a_of(x, y)
            if a is None: continue
            Et += px * py * (t ** a)
    D = 2.0 * (math.log(Et) - 1.5 * math.log(m))
    ratio = 8.0 * n * rec["Delta"] / D
    return {"Et": Et, "D32": D, "ratio_8nDelta_over_D": ratio}
out = {}
# n=1 s=3/5 exact
rec = V.eval_point("n1", 1, F(3,5), [0,1,2,3,5], [F(25,101),F(10,101),F(10,101),F(25,101),F(31,101)])
out["n1_s3over5"] = renyi32(rec, [0,1,2,3,5], [F(25,101),F(10,101),F(10,101),F(25,101),F(31,101)], F(3,5), 1)
# n=2 exact points
P0E=V.P0E
with open(os.path.join(P0E,"c7-e-w4","outputs","n2_exact.json")) as f: d=json.load(f)
for r in d["results"]:
    if r.get("s")==[1,1] or r.get("name")=="n2_s_1_code": continue
    s=F(r["s"][0],r["s"][1]); support=r["support"]; ws=[F(w) for w in r["weights"]]
    rec=V.eval_point(r["name"],2,s,support,ws)
    out[r["name"]]=renyi32(rec,support,ws,s,2)
# n=3 p*
with open(os.path.join(P0E,"c7-e-w4","outputs","n3_pstar_exact.json")) as f: d=json.load(f)
rec=V.eval_point("n3pstar",3,F(3,5),d["support"],[F(w) for w in d["weights"]])
out["n3_pstar"]=renyi32(rec,d["support"],[F(w) for w in d["weights"]],F(3,5),3)
# n2 S13 crystals s=.7,.75,.8 (formula from verify_crystal_s13)
S13=[0,1,3,7,8,12,17,22,27,32,35,37,47]
for s in (F(7,10),F(3,4),F(4,5)):
    m=1/(9+4/(1+s)**2)
    ws=[m/(1+s)**2 if x in {0,1,7,8} else m for x in S13]
    rec=V.eval_point("cr",2,s,S13,ws)
    out["S13_s"+str(s)]=renyi32(rec,S13,ws,s,2)
print(json.dumps(out,indent=2,default=str))
