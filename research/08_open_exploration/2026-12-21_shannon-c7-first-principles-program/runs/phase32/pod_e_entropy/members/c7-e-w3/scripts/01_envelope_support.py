#!/usr/bin/env python3
"""Phase 32 (c7-e-w3): n9 best-R2 per-level C_i/Y_i moments, support sizes, G(mu,v;L=ln3)."""
import itertools,json,math
from pathlib import Path
from collections import defaultdict
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
n=9; u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log; ln1u=math.log(1/u)
R=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
box=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int64)
cond=np.all((box@R.T)%7==0,axis=1); S=box[cond]
D=[]
for row in S:
    wt=sum(1 for x in row if x!=0); d=tuple(int(1 if x==1 else (-1 if x==6 else 0)) for x in row)
    D.append((d,u**wt,wt))
Z=sum(w for d,w,a in D); Ea=sum(w*a for d,w,a in D)/Z; target=Ea*ln1u
print("D",len(D),"Z",Z,"Ea",Ea,"target",target)
levels=[]
for i in range(n):
    groups=defaultdict(lambda: defaultdict(float))
    for d,w,a in D: groups[d[:i]][d[i]]+=w/Z
    records=[] # (mass, support, C, Y)
    for pref,mp in groups.items():
        wp=sum(mp.values()); C=sum((v/wp)**2 for v in mp.values()); s=sum(1 for v in mp.values() if v>1e-15)
        records.append((wp,s,C,-ln(C)))
    mass_by_s={1:0.0,2:0.0,3:0.0}
    for wp,s,C,Y in records: mass_by_s[s]=mass_by_s.get(s,0)+wp
    mu=sum(wp*Y for wp,s,C,Y in records)
    v=sum(wp*(Y-mu)**2 for wp,s,C,Y in records)
    EY2=sum(wp*Y*Y for wp,s,C,Y in records)
    Eneg=mu; EC=sum(wp*C for wp,s,C,Y in records); g=Eneg+ln(EC)
    levels.append(dict(i=i+1,num_prefixes=len(records),max_support=max(s for _,s,_,_ in records),support_mass=mass_by_s,EC=EC,Eneg=mu,VarY=v,EY2=EY2,g=g,records=[(round(wp,12),s,C,Y) for wp,s,C,Y in records]))

def G(mu,v,L):
    d=L-mu
    if d<=1e-15: return 0.0
    # formula
    num=math.exp(v/d)*d*d + math.exp(-d)*v
    if v<=0: return 0.0
    val=math.log(num/(d*d+v))
    return val
L3=math.log(3)
sumG=0; print("level  EC       E[-lnC]   VarY     g       G_L3     maxs  supportmass1/2/3")
for r in levels:
    Gv=G(r["Eneg"],r["VarY"],L3)
    sumG+=Gv
    print("%d  %.8f %.8f %.8f %.8f %.8f %d  %.4f/%.4f/%.4f"%(r["i"],r["EC"],r["Eneg"],r["VarY"],r["g"],Gv,r["max_support"],r["support_mass"].get(1,0),r["support_mass"].get(2,0),r["support_mass"].get(3,0)))
# support-conditioned envelope: within each support-size class s use L_s=ln s and conditional mean/variance
sumG_support=0.0; support_details=[]
for r in levels:
    recs=r["records"]; tot=sum(w for w,s,C,Y in recs)
    mu=r["Eneg"]
    groups=defaultdict(list)
    for w,s,C,Y in recs: groups[s].append((w,Y,C))
    lower=0.0; parts=[]
    for s,arr in groups.items():
        mass=sum(w for w,Y,C in arr)/tot
        mus=sum(w*Y for w,Y,C in arr)/sum(w for w,Y,C in arr)
        vs=sum(w*(Y-mus)**2 for w,Y,C in arr)/sum(w for w,Y,C in arr)
        Ls=math.log(s) if s>1 else 0.0
        Gs=G(mus,vs,Ls) if s>1 else 0.0
        lower+=mass*math.exp(Gs-mus)
        parts.append(dict(s=s,mass=mass,mu=mus,var=vs,L=Ls,G=Gs))
    Gcond=mu+math.log(lower)
    sumG_support+=Gcond
    support_details.append(dict(i=r["i"],g=r["g"],Gcond=Gcond,short=r["g"]-Gcond,parts=parts))

RJ=sum(-ln(r["EC"]) for r in levels)-target
R2=sum(r["Eneg"] for r in levels)-target
gap=R2-RJ
print("sumG_support",sumG_support,"gap",gap,"shortfall",gap-sumG_support,"RJ+sumG_support",RJ+sumG_support)
print("sumG",sumG,"gap",gap,"shortfall",gap-sumG,"RJ+sumG",(RJ+sumG),"c_env",(RJ+sumG)/9)
print("RJ",RJ,"R2",R2)
# per-level L=ln(max_support) (valid because Y<=ln s <= ln maxs)
sumGmax=0; details=[]
for r in levels:
    Ls=math.log(r["max_support"]) if r["max_support"]>1 else 0.0
    Gv=G(r["Eneg"],r["VarY"],Ls) if Ls>0 else 0.0
    sumGmax+=Gv
    details.append(dict(i=r["i"],L=Ls,G=Gv,short=(r["g"]-Gv)))
print("sumG_levelmaxs",sumGmax,"shortfall",gap-sumGmax,"RJ+sumG",RJ+sumGmax)
out=dict(n=9,K=R.tolist(),D_size=len(D),Z=Z,Ea=Ea,target=target,R_J=RJ,R2=R2,gap=gap,L=math.log(3),sumG=sumG,shortfall=gap-sumG,RJ_plus_sumG=RJ+sumG,c_env=(RJ+sumG)/9,
         levels=levels,level_Ls_G=details,sumG_levelmaxs=sumGmax,
         sumG_support=sumG_support,support_shortfall=gap-sumG_support,RJ_plus_sumG_support=RJ+sumG_support,
         support_details=support_details)
with open(OUT/"01_envelope_support.json","w") as f:json.dump(out,f,indent=1)
