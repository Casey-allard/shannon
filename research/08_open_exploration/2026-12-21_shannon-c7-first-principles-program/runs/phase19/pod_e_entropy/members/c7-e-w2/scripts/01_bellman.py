"""Phase 19: three-step prefix multipliers M_i(pi), max-product/path and path-prob tests."""
import itertools, json, math, re, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
for par in [HERE]+list(HERE.parents):
    if (par/"PLAN.md").exists() and (par/"research").exists(): ROOT=par; break
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log; c=0.027083737029551063
def W1(s):
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W
def build_W(n,s):
    W=W1(s)
    for _ in range(n-1): W=np.kron(W,W1(s))
    return W

def analyze(p,n,s,kind,row_entries=None,m=None,Lam=None):
    p=np.maximum(np.asarray(p,float),0); p/=p.sum()
    if row_entries is None:
        W=build_W(n,s); N=7**n
        digs=np.array([[(x//(7**(n-1-t)))%7 for t in range(n)] for x in range(N)],dtype=np.int8)
        supp=np.where(p>1e-14)[0]
        row_entries={x:[(y,float(W[x,y])) for y in supp if W[x,y]!=0.0] for x in supp}
        m=float(p@(W@p))
    else:
        N=7**n
        digs=np.array([[(x//(7**(n-1-t)))%7 for t in range(n)] for x in range(N)],dtype=np.int8)
        supp=np.where(p>1e-14)[0]
    if m is None: m=float(p@(build_W(n,s)@p))
    # Lambda via derivative operator (n<=3); for n6 HxH pass Lam
    if Lam is None:
        D1=np.zeros((7,7))
        for i in range(7): D1[i,(i+1)%7]=s; D1[i,(i-1)%7]=s
        W=build_W(n,s); M1=np.zeros_like(W)
        for site in range(n):
            mats=[D1 if j==site else W1(s) for j in range(n)]
            M=mats[0]
            for j in range(1,n): M=np.kron(M,mats[j])
            M1+=M
        Lam=float(p@(M1@p))/(m*n)
    bl=min(3,n); blocks=n//bl
    target=n*Lam*ln(1/s); Rblock=math.exp(-bl*Lam*ln(1/s)-bl*c); Rblock_c0=math.exp(-bl*Lam*ln(1/s));
    # per-x traversal
    maxM_by_level={i:0.0 for i in range(0,n-bl+1,bl)}; argmax_by_level={i:None for i in range(0,n-bl+1,bl)}
    # distribution weighted (mean) of M at level0/block starts not needed
    maxCpath=0.0; maxKpath=0.0; maxKratio=0.0; maxCpath_ratio=0.0; maxMratio=0.0
    maxCfull_x=0.0; sumCfull=0.0; maxPathCprod=0.0; maxKpath_all=0.0
    for x in supp:
        px=float(p[x]); ent=[(y,float(p[y])*w) for y,w in row_entries[int(x)] if p[y]>1e-14]
        rs=sum(v for y,v in ent)
        if rs<=0: continue
        row=[(y,v/rs) for y,v in ent]
        # recursive expectation over next 3 symbols of product C; also full path max
        def blockM(i,pref):
            # returns M_i(pref)
            groups={}
            for y,v in row:
                dy=digs[y]
                if all(dy[t]==pref[t] for t in range(i)):
                    groups[int(dy[i])]=groups.get(int(dy[i]),0.0)+v
            tot=sum(groups.values())
            if tot<=0: return 0.0
            C=sum((val/tot)**2 for val in groups.values())
            if i==n-1 or (i-(i//3)*3)==0 and False: pass
            if i==n-1: return C
            # if next level completes block? We need product over 3 levels
            # determine how many more levels in this block
            base=(i//bl)*bl
            if i+1>=min(base+bl,n): return C
            ssum=0.0
            for a,val in groups.items():
                if val<=0: continue
                ssum+=(val/tot)*blockM(i+1,pref+(a,))
            return C*ssum
        # all block-start prefixes positive; level i=0 and i=3 for n6
        for start in range(0,n-bl+1,bl):
            if start==0:
                M=blockM(0,())
                if M>maxM_by_level[start]: maxM_by_level[start]=M; argmax_by_level[start]={"x":int(x)}
            else:
                # enumerate prefixes y_<start with positive prob
                prefixes={():1.0}
                for i in range(start):
                    nxt={}
                    for pref,w in prefixes.items():
                        if w<=0: continue
                        groups={}
                        for y,v in row:
                            dy=digs[y]
                            if all(dy[t]==pref[t] for t in range(i)): groups[int(dy[i])]=groups.get(int(dy[i]),0.0)+v
                        for a,val in groups.items():
                            if val>0: nxt[pref+(a,)]=nxt.get(pref+(a,),0.0)+val
                    prefixes=nxt
                for pref,w in prefixes.items():
                    if w<=0: continue
                    M=blockM(start,pref)
                    # average over x with weight px*w? For max over positive prefixes, track max
                    if M>maxM_by_level[start]: maxM_by_level[start]=M; argmax_by_level[start]={"x":int(x),"pref":pref}
        # leaves: traverse all y paths prob K_x(y); compute path max C product and max K
        def leaves(i,pref,prodC,prob):
            nonlocal maxCpath,maxKpath,maxKratio,maxCpath_ratio,maxPathCprod,maxKpath_all
            if i==n:
                if prob>1e-15:
                    if prodC>maxPathCprod: maxPathCprod=prodC
                    if prob>maxKpath_all: maxKpath_all=prob
                return
            groups={}
            for y,v in row:
                dy=digs[y]
                if all(dy[t]==pref[t] for t in range(i)): groups[int(dy[i])]=groups.get(int(dy[i]),0.0)+v
            tot=sum(groups.values())
            if tot<=0: return
            C=sum((val/tot)**2 for val in groups.values())
            for a,val in groups.items():
                if val>0: leaves(i+1,pref+(a,),prodC*C,val)
        leaves(0,(),1.0,1.0)
        # C_x=sum row^2
        Cx=sum(v*v for y,v in row); sumCfull+=px*Cx; maxCfull_x=max(maxCfull_x,Cx)
    # C_full = sum p_x C_x; R_full
    Cfull=sumCfull; Rfull=-ln(Cfull)-target
    res={"kind":kind,"n":n,"s":s,"m":m,"Lambda":Lam,"target":target,"R_block":Rblock,"R_block_c0":Rblock_c0,
         "C_full":Cfull,"R_full":Rfull,
         "max_M_by_level":maxM_by_level,"argmax_by_level":argmax_by_level,
         "max_M_ratio_to_Rblock":max(maxM_by_level.values())/Rblock if maxM_by_level else None,
         "max_M_ratio_to_Rblock_c0":max(maxM_by_level.values())/Rblock_c0 if maxM_by_level else None,
         "max_C_path_product":maxPathCprod,"max_C_path_product_ratio":maxPathCprod/(Rblock**blocks),
         "max_K_path":maxKpath_all,"max_K_path_ratio_to_Rblock_blocks":maxKpath_all/(Rblock**blocks),
         "max_Cx":maxCfull_x,"max_Cx_ratio_to_Rblock":maxCfull_x/Rblock,
         "V1_C_expect_fails":bool(maxM_by_level and max(maxM_by_level.values())>Rblock+1e-12),
         "V1_path_C_fails":bool(maxPathCprod>Rblock**blocks+1e-12),
         "V1_path_K_fails":bool(maxKpath_all>Rblock**blocks+1e-12),
         "block_c":c}
    return res
out={"u1":u,"theta":theta,"c":c,"points":[]}
def add(p,n,s,kind,row_entries=None,m=None,Lam=None):
    st=analyze(p,n,s,kind,row_entries,m,Lam); out["points"].append(st); return st
# reconstruct candidates n3
W=W1(u); A=W-(1/theta)*np.ones((7,7)); U,sv,Vt=np.linalg.svd(A); null=Vt[np.sum(sv>1e-10):].T
p0=np.ones(7)/7; d=null.shape[1]; Csum=np.ones(7)@null; uu,ss,vv=np.linalg.svd(Csum.reshape(1,d)); Bf=null@vv[np.sum(ss>1e-12):].T; fdim=Bf.shape[1]
p1=None; best=None
for Z in itertools.combinations(range(7),fdim):
    Zl=list(Z)
    if fdim>0:
        if np.linalg.matrix_rank(Bf[Zl,:])<fdim: continue
        t=np.linalg.solve(Bf[Zl,:],-p0[Zl]); pp=p0+Bf@t
    else: pp=p0.copy()
    if pp.min()>-1e-10:
        pp=np.maximum(pp,0); pp/=pp.sum(); H=float(-np.sum(pp[pp>0]*np.log(pp[pp>0])))
        if best is None or H<best: best=H; p1=pp
n2dat=json.loads((ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json").read_text())
p2=np.array(min(n2dat,key=lambda e:abs(e["s"]-u))["p"],float); p2/=p2.sum()
def kron(*arrs):
    r=arrs[0]
    for a in arrs[1:]: r=np.kron(r,a)
    return r
Hp=np.array([1/49 if sum([1,2,3][t]*((x//(7**(2-t)))%7) for t in range(3))%7==0 else 0.0 for x in range(343)])
for kind,p in [("H_u1",Hp),("p1^3",kron(p1,p1,p1)),("p1_x_p2",kron(p1,p2)),("uniform_n3",np.ones(343)/343)]:
    st=add(p,3,u,kind); print(kind,"maxMratio %.6f maxCratio %.6f maxKratio %.6f Rfull %.6f sumCfull %.8f EZ? maxCpath %.6f maxK %.6f"%(st["max_M_ratio_to_Rblock"],st["max_C_path_product_ratio"],st["max_K_path_ratio_to_Rblock_blocks"],st["R_full"],st["C_full"],st["max_C_path_product"],st["max_K_path"]),flush=True)
# p2 2-step analogue (pad block length 2): analyze with target exp(-2Lam ln1/s-2c)
st=add(p2,2,u,"p2_n2"); print("p2 n2 maxMratio (2-step) %.6f Rfull %.6f"%((max(st["max_M_by_level"].values())/math.exp(-2*st["Lambda"]*ln(1/u)-2*c)),st["R_full"]),flush=True)
# s=.6 Hdef,p*,S62,S65,n2 S20
s6=0.6
for name,sup in []: pass
add(Hp,3,s6,"Hdef_s0.6")
n3m=json.loads((ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/n3_minimizers.json").read_text())
gp=next((g for g in n3m["grid"] if abs(g["s"]-s6)<1e-12),None)
if gp is not None: add(np.array(gp["p"],float),3,s6,"pstar_s0.6")
cand20=min(n2dat,key=lambda e:abs(e["s"]-s6)); add(np.array(cand20["p"],float),2,s6,"n2_S20_s0.6")
w6=(ROOT/"research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md").read_text()
S62=json.loads(re.search(r'\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`',w6,re.S).group(1))
S65=json.loads(re.search(r'\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`',w6,re.S).group(1))
W6=build_W(3,s6)
for name,sup in [("S62",S62),("S65",S65)]:
    sup=list(sup); k=len(sup); Wss=W6[np.ix_(sup,sup)]
    A=np.zeros((k+1,k+1)); b=np.zeros(k+1); A[:k,:k]=Wss; A[:k,k]=-1; A[k,:k]=1; b[k]=1
    sol=np.linalg.solve(A,b); ps=sol[:k]; pp=np.zeros(343); pp[sup]=np.maximum(ps,0); pp/=pp.sum()
    add(pp,3,s6,f"{name}_s0.6")
# n6 HxH
Hsupp=np.where(Hp>1e-14)[0]; p6=np.zeros(117649)
for x1 in Hsupp:
    for x2 in Hsupp: p6[x1*343+x2]=1.0/2401
# row entries n6 HxH: neighbor y in H per block
def block_neighbors_H(x3):
    # y in H confusable with x3
    dx=[(x3//(7**(2-t)))%7 for t in range(3)]; out=[]
    for y in Hsupp:
        dy=[(y//(7**(2-t)))%7 for t in range(3)]
        ok=True; a=0
        for t in range(3):
            dd=(dy[t]-dx[t])%7
            if dd==0: pass
            elif dd in (1,6): a+=1
            else: ok=False; break
        if ok: out.append((int(y),u**a))
    return out
nb={int(x):block_neighbors_H(int(x)) for x in Hsupp}
supp6=[x1*343+x2 for x1 in Hsupp for x2 in Hsupp]; supp6s=set(supp6)
row6={}
for x in supp6:
    x1,x2=divmod(x,343); ent=[]
    for y1,w1 in nb[x1]:
        for y2,w2 in nb[x2]:
            y=y1*343+y2
            if y in supp6s: ent.append((y,w1*w2))
    row6[x]=ent
st=add(p6,6,u,"HxH_n6",row_entries=row6,m=theta**(-6),Lam=0.25474932103706683)
print("HxH n6 maxMratio %.8f maxCpathratio %.8f maxKratio %.8f Rfull %.8f Cfull %.8f maxCpath %.8f maxK %.8f"%(st["max_M_ratio_to_Rblock"],st["max_C_path_product_ratio"],st["max_K_path_ratio_to_Rblock_blocks"],st["R_full"],st["C_full"],st["max_C_path_product"],st["max_K_path"]),flush=True)
# non-product n6 mixture: lambda HxH + (1-lambda) H2xH2 with H2=ker((1,2,4).x)
k2=(1,2,4)
H2p=np.array([1/49 if sum(k2[t]*((x//(7**(2-t)))%7) for t in range(3))%7==0 else 0.0 for x in range(343)])
H2supp=np.where(H2p>1e-14)[0]; unionblock=np.array(sorted(set(int(v) for v in list(Hsupp)+list(H2supp))))
# block neighbors in unionblock using W3
nbu={}
for x in unionblock:
    arr=[]
    for y in unionblock:
        if build_W(3,u)[x,y]!=0:
            dx=[(int(x)//(7**(2-t)))%7 for t in range(3)]; dy=[(int(y)//(7**(2-t)))%7 for t in range(3)]
            a=sum(1 for t in range(3) if (dy[t]-dx[t])%7 in (1,6))
            arr.append((int(y),float(build_W(3,u)[x,y]),a))
    nbu[int(x)]=arr
lam_mix=0.8
p6=np.zeros(117649)
for x1 in Hsupp:
    for x2 in Hsupp: p6[x1*343+x2]+=lam_mix/2401
for x1 in H2supp:
    for x2 in H2supp: p6[x1*343+x2]+=(1-lam_mix)/2401
p6/=p6.sum(); supp6=np.where(p6>1e-15)[0]; posset=set(int(v) for v in supp6)
rowmix={}; msum=None; Esum=0.0
for x in supp6:
    x1,x2=divmod(int(x),343); ent=[]
    for y1,w1,a1 in nbu[x1]:
        for y2,w2,a2 in nbu[x2]:
            y=y1*343+y2
            if y in posset:
                ent.append((y,w1*w2*p6[y],a1+a2))
    rowmix[int(x)]=[(y,w) for y,w,a in ent]
    rs=sum(w for y,w,a in ent)
    if msum is None: msum=rs
    Esum+=float(p6[x])*sum(w*a for y,w,a in ent)
m=mixm=msum; Lam=Esum/(m*6)
st=add(p6,6,u,"nonproduct_mix_H_H2_lambda0.8",row_entries=rowmix,m=m,Lam=Lam)
print("nonproduct mix n6 maxMratio %.8f maxCpathratio %.8f maxKratio %.8f Rfull %.8f Cfull %.8f m %.8f Lam %.8f"%(st["max_M_ratio_to_Rblock"],st["max_C_path_product_ratio"],st["max_K_path_ratio_to_Rblock_blocks"],st["R_full"],st["C_full"],st["m"],st["Lambda"]),flush=True)

# summary
rows=out["points"]
out["summary"]={"count":len(rows),
 "max_M_ratio_overall":max(r["max_M_ratio_to_Rblock"] for r in rows),
 "max_C_path_ratio_overall":max(r["max_C_path_product_ratio"] for r in rows),
 "max_K_path_ratio_overall":max(r["max_K_path_ratio_to_Rblock_blocks"] for r in rows),
 "V1_C_expect_fail_points":[r["kind"] for r in rows if r["V1_C_expect_fails"]],
 "V1_path_C_fail_points":[r["kind"] for r in rows if r["V1_path_C_fails"]],
 "V1_path_K_fail_points":[r["kind"] for r in rows if r["V1_path_K_fails"]],
 "min_R_full":min(rows,key=lambda r:r["R_full"])}
(OUT/"01_bellman.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY",{k:out["summary"][k] for k in ["count","max_M_ratio_overall","max_C_path_ratio_overall","max_K_path_ratio_overall","V1_C_expect_fail_points","V1_path_C_fail_points","V1_path_K_fail_points"]},flush=True)
