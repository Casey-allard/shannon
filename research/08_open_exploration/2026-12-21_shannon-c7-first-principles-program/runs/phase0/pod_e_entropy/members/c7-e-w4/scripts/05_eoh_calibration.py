#!/usr/bin/env python3
"""Calibration of the EOH (excess-entropy / overlap) candidate:
      Delta_n(s) >= c * Lambda_n(s)^alpha,  c=9/20, alpha=1/2,
on all exact C7 calibration points (n=1 many s; n=2 s=1,3/5,near u1; n=3 p* at 3/5)
and on C5 (n=1, even n>=2 degenerate).
Also computes the conditional root x0 of F_s(x)=h2(x)+x ln(2s)=c sqrt(x) and the
conditional gap that EOH on [14/25,3/5] would imply via R30-1.  These are NOT
unconditional Theta bounds: EOH is a conjecture / missing all-n lemma.
"""
import json, math
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
C=F(9,20); ALPHA=0.5

def h2(x):
    if x<=0 or x>=1: return 0.0
    return -x*math.log(x)-(1-x)*math.log(1-x)
def Fs(x,s):
    return h2(x)+x*math.log(2.0*s)

points=[]  # (label, n, s, Delta, Lambda)
with open(OUT/"n1_exact.json") as f: d1=json.load(f)
for r in d1["results"]:
    mm=r["minimizers"][0]; mf=float(F(r["m"]))
    H=mm["H"]; Delta=H+math.log(mf); Lam=mm["Lambda"]
    points.append(("C7 n=1 s=%s"%r["s"],[r["s"][0],r["s"][1]],r["s_float"],Delta,Lam,"n1_exact.json"))
with open(OUT/"n2_exact.json") as f: d2=json.load(f)
for o in d2["results"]:
    points.append((o["name"],o["s"],o["s_float"],o["Delta"],o["Lambda_float"],"n2_exact.json"))
with open(OUT/"n3_pstar_exact.json") as f: d3=json.load(f)
points.append(("C7 n=3 p* s=3/5",d3["s"],0.6,d3["Delta"],d3["Lambda_float"],"n3_pstar_exact.json"))
with open(OUT/"c5_calibration.json") as f: d5=json.load(f)
for r in d5["n1_results"]:
    points.append(("C5 n=1 s=%s"%r["s"],r["s"],r["s_float"],r["Delta"],r["Lambda"],"c5_calibration.json"))
rows=[]; worst=None
for label,ss,sf,D,L,src in points:
    if L==0:
        row={"label":label,"s":ss,"n":int(label.split()[1].split("=")[1]) if "n=" in label else None,
             "Delta":D,"Lambda":L,"ratio_Delta_over_sqrtLambda":None,"pass_0_ge_0":True,"source":src}
    else:
        # determine n from label
        n=1 if label.startswith(("C7 n=1","C5 n=1")) else (2 if label.startswith("n2_") else 3)
        ratio=D/math.sqrt(L)
        Fv=Fs(L,sf)
        row={"label":label,"s":ss,"n":n,"Delta":D,"Lambda":L,
             "ratio_Delta_over_sqrtLambda":ratio,"c_required":float(C),"pass":ratio>=float(C),
             "F_s_Lambda_upper":Fv,"Delta_le_Fs":D<=Fv+1e-12,"source":src}
        if worst is None or ratio<worst[0]: worst=(ratio,label)
    rows.append(row)
# conditional x0 for c=9/20, alpha=1/2 on [s1,s2]=[14/25,3/5]
def root_x0(s,c=float(C),alpha=ALPHA):
    # solve F_s(x)=c x^alpha on (0, upper); take the smaller positive root (lower bound region)
    # F/ x^alpha ->0 at 0+, ->inf at1 (since c< F_s(1)/(1)=ln(2s)>0.13). find first crossing
    lo=1e-14; f=lambda x: Fs(x,s)-c*(x**alpha)
    # f negative near 0, find first sign change by scanning
    prev=lo; fp=f(prev)
    x=lo
    for k in range(1,200000):
        x=10**(-14+14*k/200000)
        fx=f(x)
        if fx>=0 and fp<0:
            a,b=prev,x
            for _ in range(100):
                mid=(a+b)/2
                if f(mid)>=0: b=mid
                else: a=mid
            return (a+b)/2
        prev=x; fp=fx
    return None
x0s={}
for s in [0.56,0.57,0.58,0.59,0.60]:
    x0s[str(s)]=root_x0(s)
xmin=min(x0s.values())
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
u1=1/(2*math.cos(math.pi/7))
integral=xmin*math.log(0.60/0.56)
conditional_bound=theta*math.exp(-integral)
out={"candidate":"EOH: Delta_n(s) >= c Lambda_n(s)^(1/2)","c":float(C),"c_fraction":str(C),"alpha":ALPHA,
     "min_ratio_among_nonzero_points":worst[0],"min_ratio_point":worst[1],
     "all_checked_points_pass":all(r.get("pass",True) for r in rows),
     "rows":rows,
     "x0_by_s":x0s,"x0_min_on_interval":xmin,
     "interval":[0.56,0.60],
     "conditional_integral_floor":integral,
     "conditional_Theta_bound_if_EOH_proved_everywhere_on_interval":conditional_bound,
     "theta":theta,"u1":u1,
     "note":"conditional numbers only; EOH is unproved. C5 even powers have Delta=Lambda=0 and satisfy 0>=0."}
with open(OUT/"eoh_calibration.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("all pass:",out["all_checked_points_pass"],"min ratio",worst)
print("x0s",x0s)
print("conditional integral",integral,"conditional Theta bound",conditional_bound,"theta",theta)
