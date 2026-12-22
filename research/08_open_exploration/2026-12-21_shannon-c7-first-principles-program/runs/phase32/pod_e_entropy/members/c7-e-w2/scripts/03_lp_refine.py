"""Phase 32: refined LP candidate envelopes (deterministic mass, support classes, third moment)."""
import json,math
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
d=json.load(open(OUT/"02_support_envelope.json")); levels=d["levels"]; L=math.log(3)
# reconstruct joint dists from output strings keys
def getjoint(r):
    j={}
    for k,p in r["joint_distribution"].items():
        # key "C=0.650...,s=3"
        cs,ss=k.split(",s="); c=float(cs.split("=")[1]); s=int(ss); j[(c,s)]=p
    return j
RJ=-0.02082257009973376
out={"grid_refinements":[],"support_class_LP":[],"third_LP":[]}
for ngrid in [401,1201,4801]:
    grid=np.linspace(0,L,ngrid); e=np.exp(-grid)
    sumDet=0.0; sumThird=0.0; sumClass=0.0; ok=0
    for i,r in enumerate(levels):
        mu=r["mu"]; v=r["variance"]; m3=r["third_moment"]; p0=sum(p for (c,s),p in getjoint(r).items() if s==1)
        # deterministic mass LP grid [0,L]
        res=linprog(e,A_eq=np.vstack([np.ones(ngrid),grid,grid*grid]),b_eq=np.array([1-p0,mu,mu*mu+v]),bounds=[(0,None)]*ngrid,method="highs")
        if res.success: sumDet+=mu+math.log(p0+float(res.fun))
        # third moment LP grid [0,L]
        res3=linprog(e,A_eq=np.vstack([np.ones(ngrid),grid,grid*grid,grid**3]),b_eq=np.array([1,mu,mu*mu+v,m3]),bounds=[(0,None)]*ngrid,method="highs")
        if res3.success: sumThird+=mu+math.log(float(res3.fun))
        # support-class LP: class1 mass at0; class2 Y in[0,ln2]; class3 Y in[0,ln3]
        j=getjoint(r); ps={s:0.0 for s in [1,2,3]}
        for (c,s),p in j.items(): ps[s]=ps.get(s,0.0)+p
        g2=np.linspace(1e-9,math.log(2),max(50,ngrid//3)); g3=np.linspace(1e-9,L,ngrid)
        n2=len(g2); n3=len(g3); n=n2+n3
        # vars class2,class3; class1 fixed mass p1 at0
        Aeq=np.zeros((4,n)); beq=np.zeros(4)
        # class2 mass, class3 mass, mean, second
        Aeq[0,:n2]=1; beq[0]=ps.get(2,0.0); Aeq[1,n2:]=1; beq[1]=ps.get(3,0.0)
        yy=np.concatenate([g2,g3]); Aeq[2,:]=yy; beq[2]=mu; Aeq[3,:]=yy*yy; beq[3]=mu*mu+v
        cobj=np.concatenate([np.exp(-g2),np.exp(-g3)])
        rc=linprog(cobj,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*n,method="highs")
        if rc.success: sumClass+=mu+math.log(ps.get(1,0.0)+float(rc.fun))
    out["grid_refinements"].append({"ngrid":ngrid,"sum_det_mass":sumDet,"sum_third":sumThird,"sum_support_class":sumClass,
       "safe_det":bool(sumDet>=-RJ),"safe_third":bool(sumThird>=-RJ),"safe_class":bool(sumClass>=-RJ)})
    print("grid",ngrid,"det",sumDet,"third",sumThird,"class",sumClass,flush=True)
# Also evaluate exact third-moment LP via 4-point extremal could be extrapolated; just report values
(OUT/"03_lp_refine.json").write_text(json.dumps(out,indent=2))
