"""Corrected n6 mixture/HxH three-step M and path ratios (raw W rows; p_y counted once)."""
import json,math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u=1.0/(2*math.cos(math.pi/7)); cH=0.027083737029551063; ln=math.log
def W1():
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=u; W[i,(i-1)%7]=u
    return W
W3=W1()
for _ in range(2): W3=np.kron(W3,W1())
def supp(k,c=0): return np.array([x for x in range(343) if sum(k[t]*((x//(7**(2-t)))%7) for t in range(3))%7==c])
H1=supp((1,2,3)); H2=supp((1,2,4)); unionblock=sorted(set(int(v) for v in list(H1)+list(H2)))
nbu={}
for x in unionblock:
    arr=[]; xd=[(x//(7**(2-t)))%7 for t in range(3)]
    for y in unionblock:
        if W3[x,y]!=0:
            yd=[(y//(7**(2-t)))%7 for t in range(3)]; a=sum(1 for t in range(3) if (yd[t]-xd[t])%7 in (1,6)); arr.append((int(y),float(W3[x,y]),a))
    nbu[x]=arr
def build_mix(lam,HA,HB):
    pd={}
    for x1 in HA:
        for x2 in HA: pd[(int(x1),int(x2))]=pd.get((int(x1),int(x2)),0.0)+lam/2401
    for x1 in HB:
        for x2 in HB: pd[(int(x1),int(x2))]=pd.get((int(x1),int(x2)),0.0)+(1-lam)/2401
    p6=np.zeros(117649)
    for (x1,x2),v in pd.items(): p6[x1*343+x2]=v
    p6/=p6.sum(); posset=set(int(x1*343+x2) for (x1,x2) in pd); supp6=sorted(posset)
    row={}
    for x in supp6:
        x1,x2=divmod(x,343); ent=[]
        for y1,w1,a1 in nbu[x1]:
            for y2,w2,a2 in nbu[x2]:
                y=y1*343+y2
                if y in posset: ent.append((y,w1*w2))
        row[x]=ent
    m=sum(float(p6[y])*w for y,w in row[supp6[0]])
    # Lambda via derivative a
    E=0.0
    for x in supp6:
        for y,w in row[x]:
            pass
    # use a by re-deriving digits
    E=0.0
    for x in supp6:
        x1,x2=divmod(x,343); pxx=float(p6[x]); xd1=[(x1//(7**(2-t)))%7 for t in range(3)]; xd2=[(x2//(7**(2-t)))%7 for t in range(3)]
        for y,w in row[x]:
            y1,y2=divmod(y,343); yd1=[(y1//(7**(2-t)))%7 for t in range(3)]; yd2=[(y2//(7**(2-t)))%7 for t in range(3)]
            a=sum(1 for t in range(3) if (yd1[t]-xd1[t])%7 in (1,6))+sum(1 for t in range(3) if (yd2[t]-xd2[t])%7 in (1,6))
            E+=pxx*float(p6[y])*w*a
    Lam=E/(m*6); return p6,row,m,Lam
def analyze(p,row,m,Lam,kind):
    target=6*Lam*ln(1/u); Rblock=math.exp(-3*Lam*ln(1/u)-3*cH); blocks=2
    supp=np.where(p>1e-14)[0]; digs=np.array([[(x//(7**(5-t)))%7 for t in range(6)] for x in range(117649)],dtype=np.int8)
    maxM={0:0.0,3:0.0}; maxCpath=0.0; maxK=0.0; maxCx=0.0
    for x in supp:
        px=float(p[x]); ent=[(y,float(p[y])*w) for y,w in row[int(x)] if p[y]>1e-14]; rs=sum(v for y,v in ent)
        if rs<=0: continue
        rr=[(y,v/rs) for y,v in ent]
        def blockM(i,pref):
            groups={}
            for y,v in rr:
                dy=digs[y]
                if all(int(dy[t])==pref[t] for t in range(i)): groups[int(dy[i])]=groups.get(int(dy[i]),0.0)+v
            tot=sum(groups.values())
            if tot<=0: return 0.0
            C=sum((val/tot)**2 for val in groups.values())
            base=(i//3)*3
            if i+1>=min(base+3,6): return C
            ss=0.0
            for a,val in groups.items():
                if val>0: ss+=(val/tot)*blockM(i+1,pref+(a,))
            return C*ss
        M0=blockM(0,()); maxM[0]=max(maxM[0],M0)
        # prefixes length3
        prefixes={():1.0}
        for i in range(3):
            nxt={}
            for pref,w in prefixes.items():
                for y,v in rr:
                    dy=digs[y]
                    if all(int(dy[t])==pref[t] for t in range(i)): nxt[pref+(int(dy[i]),)]=nxt.get(pref+(int(dy[i]),),0.0)+v
            prefixes=nxt
        for pref,w in prefixes.items():
            if w>0: maxM[3]=max(maxM[3],blockM(3,pref))
        def leaves(i,pref,prodC,prob):
            nonlocal maxCpath,maxK
            if i==6:
                maxCpath=max(maxCpath,prodC); maxK=max(maxK,prob); return
            groups={}
            for y,v in rr:
                dy=digs[y]
                if all(int(dy[t])==pref[t] for t in range(i)): groups[int(dy[i])]=groups.get(int(dy[i]),0.0)+v
            tot=sum(groups.values())
            if tot<=0: return
            C=sum((val/tot)**2 for val in groups.values())
            for a,val in groups.items():
                if val>0: leaves(i+1,pref+(a,),prodC*C,val)
        leaves(0,(),1.0,1.0)
        Cx=sum(v*v for y,v in rr); maxCx=max(maxCx,Cx)
    mm=max(maxM.values()); ratioM=mm/Rblock; ratioC=maxCpath/(Rblock**blocks); ratioK=maxK/(Rblock**blocks)
    return {"kind":kind,"m":m,"Lambda":Lam,"target":target,"Rblock":Rblock,"max_M_levels":{str(k):v for k,v in maxM.items()},
            "max_normalized_M":ratioM,"max_C_path_ratio":ratioC,"max_K_path_ratio":ratioK,
            "V1_fails":bool(ratioM>1+1e-12),"pathC_fails":bool(ratioC>1+1e-12),"pathK_fails":bool(ratioK>1+1e-12),
            "max_Cx":maxCx,"max_Cx_ratio_to_Rblock":maxCx/(Rblock**blocks)}
res={"c_H":cH,"points":{}}
p,row,m,Lam=build_mix(1.0,H1,H1); res["points"]["HxH"]=analyze(p,row,m,Lam,"HxH"); print("HxH",res["points"]["HxH"],flush=True)
p,row,m,Lam=build_mix(0.8,H1,H2); res["points"]["mix_0.8_H_H2"]=analyze(p,row,m,Lam,"mix_0.8_H_H2"); print("mix",res["points"]["mix_0.8_H_H2"],flush=True)
(OUT/"03_corrected_multipliers.json").write_text(json.dumps(res,indent=2,default=str))
