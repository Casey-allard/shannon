"""Phase 33: verify Hermite/Gaussian two-point G3 formula; raw vs conservative adjusted on all crystals."""
import json,math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
ROOT=HERE.parents[5]  # campaign root
P32=ROOT/"runs/phase32/pod_e_entropy/members/c7-e-w2/outputs/05_support_conditioned.json"
with open(P32) as fh: d=json.load(fh)
ln=math.log; L3=ln(3); tol=1e-8
def moments_from_joint(j):
    items=[]
    for k,p in j.items():
        cs,ss=k.split(",s="); c=float(cs.split("=")[1]); items.append((c,p))
    ps=[p for c,p in items]; Y=[-ln(c) for c,p in items]
    mu=sum(p*y for p,y in zip(ps,Y)); m2=sum(p*y*y for p,y in zip(ps,Y)); v=m2-mu*mu; m3=sum(p*y*y*y for p,y in zip(ps,Y)); k3=m3-3*mu*m2+2*mu**3
    return mu,v,k3,m2,m3
def G3_level(mu,v,k3):
    if v<=1e-18: return {"G3":0.0,"raw_G3":0.0,"adjusted":0.0,"gamma":None,"a":None,"b":None,"p":None,"nodes_inside":True,"boundary_fallback":False}
    gamma=k3/(v**1.5); p=(1-gamma/math.sqrt(gamma*gamma+4))/2
    if p<=1e-14 or p>=1-1e-14: inside=False; a=b=float('nan'); dd=float('nan')
    else:
        dd=math.sqrt(v/(p*(1-p))); a=mu-p*dd; b=mu+(1-p)*dd
        inside=(a>=-1e-12 and b<=L3+1e-12)
    if inside:
        G3=mu+math.log((1-p)*math.exp(-a)+p*math.exp(-b))
        return {"G3":G3,"raw_G3":G3,"adjusted":G3-tol,"gamma":gamma,"a":a,"b":b,"p":p,"nodes_inside":True,"boundary_fallback":False}
    # fallback G2 with L3 is valid lower bound if nodes outside; use G2
    dd2=L3-mu; G2=math.log((dd2*dd2*math.exp(v/dd2)+v*math.exp(-dd2))/(dd2*dd2+v)) if dd2>1e-14 else 0.0
    return {"G3":G2,"raw_G3":None,"adjusted":G2-tol,"gamma":gamma,"a":a,"b":b,"p":p,"nodes_inside":False,"boundary_fallback":True}
res={"formula":"G3(mu,v,gamma)=mu+ln[(1-p)e^{-a}+p e^{-b}], p=(1-gamma/sqrt(gamma^2+4))/2, d=sqrt(v/(p(1-p))), a=mu-p d, b=mu+(1-p)d; cubic Hermite interpolant q<=e^{-y} since f^{4}>0; valid if nodes in[0,ln3]","tol":tol,"crystals":{}}
for name,cd in d["crystals"].items():
    levels=cd["levels"]; rows=[]; sum_raw=0.0; sum_adj=0.0; sum_g=0.0; bad=[]
    for r in levels:
        mu,v,k3,m2,m3=moments_from_joint(r["joint_distribution"])
        gg=G3_level(mu,v,k3)
        # compare mu,v to stored
        g=r["g"]; sum_g+=g; sum_raw+=gg["raw_G3"] if gg["raw_G3"] is not None else gg["G3"]; sum_adj+=gg["adjusted"]
        rows.append({"i":r["i"],"mu":mu,"v":v,"k3":k3,"gamma":gg["gamma"],"a":gg["a"],"b":gg["b"],"p":gg["p"],"nodes_inside":gg["nodes_inside"],"G3_raw":gg["raw_G3"],"G3_use":gg["G3"],"G3_adj":gg["adjusted"],"g_actual":g,"loss_raw":(g-gg["raw_G3"] if gg["raw_G3"] is not None else None)})
        if not gg["nodes_inside"]: bad.append(r["i"])
    RJ=cd["R_J"]; R2=cd["R2"]; n=cd["n"]
    res["crystals"][name]={"n":n,"D":cd["D_size"],"R_J":RJ,"R2":R2,"sum_g":sum_g,"sum_G3_raw":sum_raw,"sum_G3_adj":sum_adj,"RJ_plus_G3_raw":RJ+sum_raw,"RJ_plus_G3_adj":RJ+sum_adj,"c3_adj":(RJ+sum_adj)/n,"c3_raw":(RJ+sum_raw)/n,"nodes_outside_levels":bad,"levels":rows}
    print(name,"n",n,"raw",sum_raw,"adj",sum_adj,"RJ+raw",RJ+sum_raw,"RJ+adj",RJ+sum_adj,"outside",bad,flush=True)
(OUT/"01_g3_crystals.json").write_text(json.dumps(res,indent=2,default=str))
print("DONE",flush=True)
