#!/usr/bin/env python3
"""Structured families: products p1^n, p2 x p1, p2 x p2, hyperplane/coset mixtures; target table."""
import json, math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
out={}
for n in [1,2,3,4]:
    out[f"n{n}"]={"H_floor":(2/3)*n*math.log(7),"collision_target":7**(-2*n/3),"zero_fourier_constraints":5**n-1,"face_dim":7**n-5**n}
u1=1/(2*math.cos(math.pi/7)); den=5-u1-u1*u1; a=1/den; b=(1-u1)/den; c=(1+u1-u1*u1)/den
p1=np.zeros(7); p1[[0,1,2,3,5]]=[a,b,b,a,c]
def stats(p):
    p=p[p>1e-15]; return float(-np.sum(p*np.log(p))), float(np.sum(p*p))
H1,col1=stats(p1); out["p1"]={"H":H1,"collision":col1}
d8=HERE.parents[3]/"phase8/pod_s_spectral/w2_entropy_search/outputs"
with open(d8/"03_collision_n2.json") as f: dcol=json.load(f)
with open(d8/"01_search_n2.json") as f: ds=json.load(f)
p2c=np.array(dcol["best_collision_p"]); p2c[p2c<1e-12]=0
p2e=np.array(ds["best_p"]); p2e[p2e<1e-12]=0
for nm,p2 in [("p2_maxcollision",p2c),("p2_minentropy",p2e)]:
    H2,col2=stats(p2); out[nm]={"H":H2,"collision":col2}
    out[nm+"_x_p1"]={"n":3,"H":H2+H1,"collision":col2*col1,"passes_H":H2+H1>=out["n3"]["H_floor"],"passes_collision":col2*col1<=out["n3"]["collision_target"]}
    out[nm+"_x_"+nm]={"n":4,"H":2*H2,"collision":col2*col2,"passes_H":2*H2>=out["n4"]["H_floor"],"passes_collision":col2*col2<=out["n4"]["collision_target"]}
out["p1_tensor4"]={"n":4,"H":4*H1,"collision":col1**4,"passes_H":4*H1>=out["n4"]["H_floor"],"passes_collision":col1**4<=out["n4"]["collision_target"]}
out["hyperplane_n3"]={"H":math.log(49),"collision":1/49,"support":49,"target_collision":out["n3"]["collision_target"],"equality":True,"note":"rank A_H=49 full columns => p_H is a vertex; mass on H<=1 gives unique maximizer of inner product with p_H; coset mixtures collision sum lambda_i^2/49<=1/49"}
with open(OUT/"02_structured.json","w") as f: json.dump(out,f,indent=2)
print(json.dumps(out,indent=1))
