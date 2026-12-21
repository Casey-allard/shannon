#!/usr/bin/env python3
"""Independent verification of Pod E w1/w4 endpoint-MGF sufficient reduction for RENYI(3/2):
for a in {1..n}, s^{a/2} <= [(n-a)/(n-1)]s^{1/2}+[(a-1)/(n-1)]s^{n/2} (convexity),
so M=E_q[s^{a/2}] <= q0 + A s^{1/2}+B s^{n/2}=:U, A=[n(1-q0)-mu]/(n-1), B=[mu-(1-q0)]/(n-1),
q0=qx=sum p_x^2/m, mu=n Lambda. RENYI(3/2) follows if
D_conv := 2 ln U - ln m <= 8 n Delta.  (Actual D32=2 ln(m M)-1.5 ln m >= D_conv.)"""
import json, math, os, sys
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verify_entropy_points as V
def endpoint(rec, support, weights, s, n):
    m=float(rec["m_float"]); p=[float(w) for w in weights]
    q0=sum(x*x for x in p)/m
    mu=n*float(rec["Lambda"])
    A=(n*(1-q0)-mu)/(n-1) if n>1 else 0.0
    B=(mu-(1-q0))/(n-1) if n>1 else 0.0
    U=q0 + (1-q0)*math.sqrt(float(s)) if n==1 else q0 + A*math.sqrt(float(s)) + B*(float(s)**(n/2))
    Dconv=2*math.log(U)-math.log(m)
    return {"qx":q0,"mu":mu,"A":A,"B":B,"U":U,"D_conv":Dconv,
            "ratio_8nDelta_over_Dconv":8*n*rec["Delta"]/Dconv,
            "Dconv_le_8nDelta":Dconv <= 8*n*rec["Delta"]+1e-12,
            "endpoint_holds":(A>=-1e-15 and B>=-1e-15)}
out={}
# n=1
s=F(3,5); sup=[0,1,2,3,5]; ws=[F(25,101),F(10,101),F(10,101),F(25,101),F(31,101)]
rec=V.eval_point("n1",1,s,sup,ws); out["n1_s3over5"]=endpoint(rec,sup,ws,s,1)
# n=2
with open(os.path.join(V.P0E,"c7-e-w4","outputs","n2_exact.json")) as f: d=json.load(f)
for r in d["results"]:
    if r.get("s")==[1,1] or r.get("name")=="n2_s_1_code": continue
    s=F(r["s"][0],r["s"][1]); sup=r["support"]; ws=[F(w) for w in r["weights"]]
    rec=V.eval_point(r["name"],2,s,sup,ws); out[r["name"]]=endpoint(rec,sup,ws,s,2)
# n=3 p*
with open(os.path.join(V.P0E,"c7-e-w4","outputs","n3_pstar_exact.json")) as f: d=json.load(f)
s=F(3,5); sup=d["support"]; ws=[F(w) for w in d["weights"]]
rec=V.eval_point("n3pstar",3,s,sup,ws); out["n3_pstar"]=endpoint(rec,sup,ws,s,3)
# crystals S13 s=.7,.75,.8
S13=[0,1,3,7,8,12,17,22,27,32,35,37,47]
for s in (F(7,10),F(3,4),F(4,5)):
    m=1/(9+4/(1+s)**2); ws=[m/(1+s)**2 if x in {0,1,7,8} else m for x in S13]
    rec=V.eval_point("cr",2,s,S13,ws); out["S13_s"+str(s)]=endpoint(rec,S13,ws,s,2)
print(json.dumps(out,indent=2,default=str))
