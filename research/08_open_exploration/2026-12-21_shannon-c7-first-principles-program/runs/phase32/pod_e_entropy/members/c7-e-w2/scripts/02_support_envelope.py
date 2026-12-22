"""Phase 32: support-stratified, deterministic-mass and third-moment envelope candidates at n9 baseline."""
import itertools,json,math
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
rows=[(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)]
byS={}
for h in itertools.product((-1,0,1),repeat=9):
    hv=[x%7 for x in h]; wt=sum(1 for x in h if x!=0)
    s=tuple(sum(rows[t][i]*hv[i] for i in range(9))%7 for t in range(3)); byS.setdefault(s,[]).append((tuple(h),u**wt))
D=byS[(0,0,0)]; q=[w/sum(w for d,w in D) for d,w in D]
joint=[{} for _ in range(9)]
def rec(i,indices,prob):
    if i==9: return
    groups={}
    for j in indices: groups.setdefault(D[j][0][i],[]).append(j)
    ws={a:sum(q[j] for j in idxs) for a,idxs in groups.items()}; tot=sum(ws.values())
    if tot<=0: return
    C=sum((w/tot)**2 for w in ws.values()); s=len([w for w in ws.values() if w>0])
    key=(round(C,12),s); joint[i][key]=joint[i].get(key,0.0)+prob
    if i<8:
        for a,idxs in groups.items():
            w=ws[a]
            if w>0: rec(i+1,idxs,prob*w/tot)
rec(0,list(range(len(D))),1.0)
def Gform(mu,v,L):
    d=L-mu
    if d<=1e-15: return 0.0 if v<=1e-15 else float('inf')
    a=mu-v/d
    if a<-1e-12: return None
    return ln((d*d*math.exp(v/d)+v*math.exp(-d))/(d*d+v))
def eval_moments(items):
    # items list (C,prob); Y=-lnC
    ps=[p for c,p in items]; Y=[-ln(c) for c,p in items]
    mu=sum(p*y for p,y in zip(ps,Y)); m2=sum(p*y*y for p,y in zip(ps,Y)); v=m2-mu*mu; m3=sum(p*y**3 for p,y in zip(ps,Y)); EC=sum(p*c for c,p in items); g=mu+ln(EC)
    return mu,v,m3,g,EC
out={"u1":u,"levels":[],"bounds":{}}
L=ln(3); grid=np.linspace(0,L,1201)
sumG=sumGs=sumGp=sumG3=sumg=0.0
for i in range(9):
    raw=list(joint[i].items())
    items=[(c,p) for (c,s),p in raw]
    mu,v,m3,g,EC=eval_moments(items)
    Gi=Gform(mu,v,L); sumG+=Gi; sumg+=g
    # support-stratified: condition on s
    bys={}
    for (c,s),p in raw: bys.setdefault(s,[]).append((c,p))
    Gs=0.0; parts=[]
    for s,lst in sorted(bys.items()):
        ps=sum(p for c,p in lst); mus,vs,m3s,gs,ECs=eval_moments(lst)
        if s==1 or ps<=0: gsb=0.0
        else: gsb=Gform(mus,vs,ln(s))
        Gs+=ps*gsb; parts.append({"s":s,"mass":ps,"mu":mus,"v":vs,"g_cond":gs,"G_cond":gsb,"L":ln(s)})
    sumGs+=Gs
    # deterministic mass constraint LP: mass p0 at Y=0, remaining total 1-p0 on grid [0,L]
    s1mass=sum(p for (c,s),p in raw if s==1); p0=s1mass
    n=len(grid); e=np.exp(-grid)
    Aeq=np.vstack([np.ones(n),grid,grid*grid]); beq=np.array([1-p0,mu,mu*mu+v])
    res=linprog(e,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*n,method="highs")
    if res.success:
        Emin=p0+float(res.fun); Gp=mu+ln(Emin)
    else: Gp=None
    if Gp is not None: sumGp+=Gp
    # third moment LP on grid
    Aeq3=np.vstack([np.ones(n),grid,grid*grid,grid**3]); beq3=np.array([1,mu,mu*mu+v,m3])
    res3=linprog(e,A_eq=Aeq3,b_eq=beq3,bounds=[(0,None)]*n,method="highs")
    if res3.success: G3=mu+ln(float(res3.fun)); sumG3+=G3
    else: G3=None
    out["levels"].append({"i":i+1,"mu":mu,"variance":v,"third_moment":m3,"g":g,"G_Lln3":Gi,"G_stratified":Gs,"G_det_mass":Gp,"G_third_moment":G3,
      "short_BASE":max(0,g-Gi),"short_strat":max(0,g-Gs),"short_det":(g-Gp if Gp is not None else None),"short_third":(g-G3 if G3 is not None else None),
      "support_classes":parts,"joint_distribution":{f"C={c},s={s}":p for (c,s),p in raw}})
    print(i+1,"g %.8f G %.8f Gs %.8f Gp %s G3 %s"%(g,Gi,Gs,("%.8f"%Gp if Gp is not None else None),("%.8f"%G3 if G3 is not None else None)),flush=True)
RJ=-0.02082257009973376; R2=0.006290758767103277; gap=R2-RJ
out["bounds"]={"sum_g":sumg,"sum_G_Lln3":sumG,"sum_G_stratified":sumGs,"sum_G_det_mass":sumGp,"sum_G_third":sumG3,
 "R_J":RJ,"R2":R2,"actual_gap":gap,"shortfall_G_vs_negRJ":sumG+RJ,"shortfall_strat_vs_negRJ":sumGs+RJ,"shortfall_det_vs_negRJ":sumGp+RJ,"shortfall_third_vs_negRJ":sumG3+RJ,
 "G_improvement_needed":-RJ-sumG,"safe_bounds":{ "Lln3":bool(sumG>= -RJ),"stratified":bool(sumGs>=-RJ),"det_mass":bool(sumGp>=-RJ),"third":bool(sumG3>=-RJ)}}
(OUT/"02_support_envelope.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY",out["bounds"],flush=True)
