#!/usr/bin/env python3
"""Phase-12 task 1: H2(q), sum q^2, quartic ratio, H2(p), H2(p)+H2(q), norm
for known u1-face/global candidates and tensor products; verify Fourier-width
lemma failures and collision bound ||p||^2<=7^{-2n/3}."""
import json, math, itertools
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
RUNS=HERE.parents[4]; P6=RUNS/"phase6/pod_e_entropy/members/c7-e-w4"/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
def fstats(p,n,label,status=""):
    p=np.asarray(p,float); p=p/p.sum()
    P=np.fft.fftn(p.reshape((7,)*n)); abs2=np.abs(P)**2; S=abs2.sum()
    q=abs2/S; sq2=float(np.sum(q*q)); H2q=-math.log(sq2)
    H2p=-math.log(float(np.sum(p*p)))
    quartic_ratio=sq2*(7**(n/3.0))
    # direct quartic formula
    direct=float(np.sum(abs2**2))/((7**(5*n/3.0))*(float(np.sum(p*p))**2))
    assert abs(quartic_ratio-direct)<1e-9*max(1,abs(direct))
    target=(n/3.0)*math.log(7)
    norm=float(np.sum(p*p)); bound=7**(-2*n/3.0)
    return {"label":label,"n":n,"status":status,"H2_p":H2p,"norm_sq":norm,"collision_bound":bound,
            "collision_pass":bool(norm<=bound+1e-12),"H2_q":H2q,"sum_q2":sq2,
            "target_nOver3_ln7":target,"fourier_width_pass":bool(H2q<=target+1e-12),
            "excess":H2q-target,"quartic_ratio":quartic_ratio,
            "renyi2_sum":H2p+H2q,"renyi2_uncertainty_lb":n*math.log(7),
            "renyi2_pass":bool(H2p+H2q>=n*math.log(7)-1e-10),
            "q_support":int(np.sum(q>1e-14))}
def prod(*arrs):
    out=np.array([1.0])
    for a in arrs: out=np.kron(out,a)
    return out
with open(P6/"u1_known_products.json") as f: d=json.load(f)
p1=np.array(d["p1"]); p2=np.array(d["p2"])
pH=np.zeros(343)
for idx,x in enumerate(itertools.product(range(7),repeat=3)):
    if (x[0]+2*x[1]+3*x[2])%7==0: pH[idx]=1/49
rows=[]
# n1
rows.append(fstats(p1,1,"p1","u1 face vertex/global"))
rows.append(fstats(np.ones(7)/7,1,"uniform n1","u1 face/global"))
# n2
rows.append(fstats(p2,2,"p2","u1 face nonlinear vertex/global"))
rows.append(fstats(prod(p1,p1),2,"p1^2","u1 face/global product"))
rows.append(fstats(np.ones(49)/49,2,"uniform n2","u1 face/global"))
# n3
for lab,p in [("p1^3",prod(p1,p1,p1)),("p1xp2",prod(p1,p2)),("H (hyperplane)",pH),("uniform n3",np.ones(343)/343)]:
    rows.append(fstats(p,3,lab,"u1 face/global"))
# n4
for lab,p in [("p1^4",prod(p1,p1,p1,p1)),("p1^2xp2",prod(p1,p1,p2)),("p2^2",prod(p2,p2)),("uniform n4",np.ones(2401)/2401)]:
    rows.append(fstats(p,4,lab,"u1 face/global product/face"))
# n4,n5 linear K^perp uniform subgroups
def subgroup_uniform(n,v):
    states=list(itertools.product(range(7),repeat=n)); inds=[i for i,x in enumerate(states) if sum(a*b for a,b in zip(v,x))%7==0]
    p=np.zeros(7**n); p[inds]=1/len(inds); return p
rows.append(fstats(subgroup_uniform(4,[1,2,3,3]),4,"K^perp n4 (K=343)","u1 face linear subgroup"))
rows.append(fstats(subgroup_uniform(5,[1,2,3,3,3]),5,"K^perp n5 (K=2401)","u1 face linear subgroup"))
# n5 p1^5 optional
rows.append(fstats(prod(p1,p1,p1,p1,p1),5,"p1^5","u1 face/global product"))
# n6 HxH and p1^6 maybe huge 117649 FFT okay; include HxH
rows.append(fstats(prod(pH,pH),6,"HxH","u1 face/global direct sum"))
rows.append(fstats(np.ones(7**6)/7**6,6,"uniform n6","u1 face/global"))
# summaries
fails=[r for r in rows if not r["fourier_width_pass"]]
coll_fails=[r for r in rows if not r["collision_pass"]]
ren_fails=[r for r in rows if not r["renyi2_pass"]]
out={"rows":rows,"n_rows":len(rows),"fourier_width_failures":len(fails),"collision_failures":len(coll_fails),
     "renyi2_failures":len(ren_fails),"max_H2q":max(rows,key=lambda r:r["H2_q"]),
     "min_quartic_ratio":min(rows,key=lambda r:r["quartic_ratio"]),
     "max_norm":max(rows,key=lambda r:r["norm_sq"]),
     "note":"H2(q)<= (n/3)ln7 is FALSE at p1,p2,p1^3,p1xp2,p1^4,p2^2,p1^5; quartic ratio<1 there. H and HxH equality; linear K^perp narrow q. Collision ||p||^2<=7^{-2n/3} holds at all listed points."}
with open(OUT/"fourier_width.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("rows",len(rows),"fourier fails",len(fails),"collision fails",len(coll_fails),"renyi2 fails",len(ren_fails))
for r in rows:
    print("%-24s n=%d H2p=%.6f H2q=%.6f target=%.6f excess=%+.6f sumq2=%.6f R4=%.6f norm=%.8f<=%.8f sum=%.6f>=%.6f"%(
        r["label"],r["n"],r["H2_p"],r["H2_q"],r["target_nOver3_ln7"],r["excess"],r["sum_q2"],r["quartic_ratio"],r["norm_sq"],r["collision_bound"],r["renyi2_sum"],r["renyi2_uncertainty_lb"]))
