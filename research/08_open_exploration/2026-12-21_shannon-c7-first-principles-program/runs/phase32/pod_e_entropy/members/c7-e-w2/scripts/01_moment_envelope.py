"""Phase 32: per-level Y=-ln C_i distributions at n9 best-R2 crystal; G envelope tests."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
rows=[(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)]
# D9 -> syndrome groups; D0 only for vertex
byS={}
for h in itertools.product((-1,0,1),repeat=9):
    hv=[x%7 for x in h]; wt=sum(1 for x in h if x!=0)
    s=tuple(sum(rows[t][i]*hv[i] for i in range(9))%7 for t in range(3))
    byS.setdefault(s,[]).append((tuple(h),u**wt,wt))
D=byS[(0,0,0)]
qweights=[w for d,w,wt in D]; z=sum(qweights); q=[w/z for w in qweights]
# recursion collecting per-level distribution of (C,support); stop at depth9
dist=[{} for _ in range(9)]; suppdist=[{} for _ in range(9)]
def add(dic,key,val): dic[key]=dic.get(key,0.0)+val
def rec(i,indices,prob):
    if i==9: return
    groups={}
    for j in indices: groups.setdefault(D[j][0][i],[]).append(j)
    ws={a:sum(q[j] for j in idxs) for a,idxs in groups.items()}; tot=sum(ws.values())
    if tot<=0: return
    C=sum((w/tot)**2 for w in ws.values()); s=len([w for w in ws.values() if w>0])
    key=round(C,12); add(dist[i],key,prob); add(suppdist[i],s,prob)
    # E C_i, etc from this distribution
    if i<8:
        for a,idxs in groups.items():
            w=ws[a]
            if w>0: rec(i+1,idxs,prob*w/tot)
rec(0,list(range(len(D))),1.0)
def Gform(mu,v,L):
    d=L-mu
    if d<=0: return float('nan')
    return ln((d*d*math.exp(v/d)+v*math.exp(-d))/(d*d+v))
rowsout=[]; sumG=0.0; sumG_Ls=0.0
for i in range(9):
    dd=dist[i]; Cvals=sorted(dd); ps=[dd[c] for c in Cvals]
    Y=[-ln(c) for c in Cvals]; mu=sum(p*y for p,y in zip(ps,Y)); v=sum(p*(y-mu)**2 for p,y in zip(ps,Y)); EC=sum(p*c for p,c in zip(ps,Cvals)); g=mu+ln(EC)
    maxs=max(suppdist[i].keys()); pdet=suppdist[i].get(1,0.0); smean=sum(s*pp for s,pp in suppdist[i].items())
    Li=ln(3); Gi=Gform(mu,v,Li); sumG+=Gi
    Li2=ln(maxs) if maxs>1 else 0.0; Gi2=Gform(mu,v,Li2) if maxs>1 else 0.0; sumG_Ls+=Gi2
    rowsout.append({"i":i+1,"mu":mu,"variance":v,"g":g,"EC":EC,"C_dist":{str(c):float(p) for c,p in dd.items()},"support_dist":{str(s):float(p) for s,p in suppdist[i].items()},"max_support":maxs,"det_mass":pdet,"mean_support":smean,"G_Lln3":Gi,"G_Llnmaxs":Gi2,"Lmaxs":Li2,
       "G_short":g-Gi,"Gshort_ratio":(Gi/g if g>0 else None)})
    print(i+1,"mu %.8f v %.8f g %.8f maxs %.2f det %.3f G %.8f Gshort %.8f"%(mu,v,g,maxs,pdet,Gi,g-Gi),flush=True)
sumg=sum(r["g"] for r in rowsout); sumG=sum(r["G_Lln3"] for r in rowsout); sumGs=sum(r["G_Llnmaxs"] for r in rowsout)
# baseline values from phase31 known R_J,R2
RJ=-0.02082257009973376; R2=0.006290758767103277; gap=R2-RJ
out={"u1":u,"baseline":{"R_J":RJ,"R2":R2,"gap_R2_minus_RJ":gap,"actual_sumg":sumg,"sumG_Lln3":sumG,"sumG_Lmaxs":sumGs,"shortfall_sumG_vs_negRJ":sumG+RJ,"shortfall_sumGmaxs_vs_negRJ":sumGs+RJ,"root_sumG_minus_negRJ":sumG-(-RJ)},
 "levels":rowsout,"D0_size":len(D)}
# independent numerical test of G formula by direct optimization over distributions on a grid / 2-3 atom parameterizations
def objective_from_atoms(ys,ws):
    return sum(w*y for w,y in zip(ws,ys))+ln(sum(w*math.exp(-y) for w,y in zip(ws,ys)))
def moment_constraints(ys,ws):
    mu=sum(w*y for w,y in zip(ws,ys)); v=sum(w*y*y for w,y in zip(ws,ys))-mu*mu
    return mu,v
# test at each level: compare formula to two-point at bounds? solve 3-atom fixed including 0,mu,L or grid LP
def best_2pt(mu,v,L):
    # two point support a,b with weights p,1-p
    best=float('inf'); arg=None
    for t in np.linspace(1e-4,1-1e-4,401):
        # mean mu with a,b; choose a=0? try boundary and interior; general use parameter p
        p=t; # weight at a? solve a,b via mean/var: a=mu-sqrt(v*(1-p)/p), b=mu+sqrt(v*p/(1-p))
        a=mu-math.sqrt(v*(1-p)/p); b=mu+math.sqrt(v*p/(1-p))
        if a>= -1e-12 and b<=L+1e-12:
            val=p*objective_from_atoms([a,b],[1-p,p]) # careful weights
            val=objective_from_atoms([a,b],[1-p,p])
            if val<best: best=val;arg=(a,b,p)
    return best,arg
# note weight assignment above: p at a? mismatch; brute discrete weights with a=0? do grid weights symmetric correctly
def best_2pt2(mu,v,L):
    best=float('inf'); arg=None
    for p in np.linspace(1e-4,1-1e-4,801): # weight at a
        a=mu-math.sqrt(v*p/(1-p)) if False else None
    # solve using weight at b = p: a=mu-sqrt(v*(1-p)/p), b=mu+sqrt(v*p/(1-p))
    for p in np.linspace(1e-4,1-1e-4,801): # weight at a=p
        a=mu-math.sqrt(v*(1-p)/p); b=mu+math.sqrt(v*p/(1-p)); w=[p,1-p]
        if a>=-1e-12 and b<=L+1e-12:
            val=objective_from_atoms([a,b],w)
            if val<best: best=val;arg=(a,b,p)
    return best,arg
# solve moment LP on discrete grid for each level via scipy minimize over weights with constraints? use 3-atom random/L-BFGS may be slow; use 2pt best + 3pt with endpoints 0,L and interior
def best_3pt(mu,v,L):
    best=float('inf'); arg=None
    # support includes 0 and/or L candidates; enumerate interior c and weights using moments
    # three points 0,c,L with weights p0,pc,pL; mean mu, second moment m2=v+mu^2
    for c in np.linspace(1e-3,L-1e-3,201):
        # solve weights from p0+pc+pL=1, c pc+L pL=mu, c^2 pc+L^2 pL=m2
        A=np.array([[1,1,1],[0,c,L],[0,c*c,L*L]],float); rhs=np.array([1,mu,v+mu*mu])
        try: w=np.linalg.solve(A,rhs)
        except: continue
        if np.all(w>=-1e-10):
            w=np.maximum(w,0); w/=w.sum(); ys=[0,c,L]
            val=objective_from_atoms(ys,w)
            if val<best: best=val;arg=(ys,w.tolist())
    return best,arg
tests=[]
for r in rowsout:
    mu,v,L=r["mu"],r["variance"],ln(3); Gf=r["G_Lln3"]
    if r["g"]<1e-12: tests.append({"i":r["i"],"G_formula":Gf,"best2":0.0,"best3":0.0,"diff":0.0}); continue
    b2,a2=best_2pt2(mu,v,L); b3,a3=best_3pt(mu,v,L)
    tests.append({"i":r["i"],"G_formula":Gf,"best_2pt":b2,"best3_0cL":b3,"arg_best3":a3,"diff_formula_minus_best3":Gf-min(b2,b3)})
    print("test i",r["i"],"Gformula",Gf,"best2",b2,"best3",b3,flush=True)
out["formula_numeric_tests"]=tests
(OUT/"01_moment_envelope.json").write_text(json.dumps(out,indent=2,default=str))
print("SUM g",sumg,"G",sumG,"Gmaxs",sumGs,"RJ+sumG",sumG+RJ,"short",sumG-(-RJ),"time",flush=True)
