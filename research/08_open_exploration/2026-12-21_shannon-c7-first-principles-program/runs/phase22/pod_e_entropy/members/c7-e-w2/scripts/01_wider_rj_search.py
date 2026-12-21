"""Phase 22: wider targeted search for R_J<=0 or below-H .08125121 across
n3 LP vertices/mixtures/deformed H, n2/n1, products, non-product n6 mixtures, s in window."""
import itertools,json,math,re,time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
for par in [HERE]+list(HERE.parents):
    if (par/"PLAN.md").exists() and (par/"research").exists(): ROOT=par; break
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log; HMIN=0.08125121108865274
def W1(s):
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W
def build_ops(n,s):
    W=W1(s); D=np.zeros((7,7))
    for i in range(7): D[i,(i+1)%7]=s; D[i,(i-1)%7]=s
    for _ in range(n-1): W=np.kron(W,W1(s))
    M1=np.zeros_like(W)
    for site in range(n):
        mats=[D if j==site else W1(s) for j in range(n)]
        M=mats[0]
        for j in range(1,n): M=np.kron(M,mats[j])
        M1+=M
    digs=np.array([[(x//(7**(n-1-t)))%7 for t in range(n)] for x in range(7**n)],dtype=np.int8)
    return W,M1,digs
def evalj(p,ops,s,kind):
    W,M1,digs=ops; n=int(round(math.log(len(p),7))); p=np.maximum(np.asarray(p,float),0); p/=p.sum()
    m=float(p@(W@p)); E=float(p@(M1@p))/m; Lam=E/n; target=n*Lam*ln(1/s)
    supp=np.where(p>1e-14)[0]; EC=np.zeros(n)
    # precompute row raw weights for each x support: use W matrix row nonzero
    for x in supp:
        px=float(p[x]); ys=np.where((W[x]>0)&(p>1e-14))[0]
        if len(ys)==0: continue
        wx=[(int(y),float(W[x,y])*float(p[y])) for y in ys]; rs=sum(v for y,v in wx)
        if rs<=0: continue
        row=[(y,v/rs) for y,v in wx]
        def rec(i,pref,prob):
            if i==n: return
            groups={}
            for y,v in row:
                if i==0 or tuple(int(t) for t in digs[y][:i])==pref:
                    a=int(digs[y][i]); groups[a]=groups.get(a,0.0)+v
            tot=sum(groups.values())
            if tot<=0: return
            C=sum((val/tot)**2 for val in groups.values()); EC[i]+=px*prob*C
            if i<n-1:
                for a,val in groups.items():
                    if val>0: rec(i+1,pref+(a,),val)
        rec(0,(),1.0)
    RJ=float(-np.sum(np.log(EC))-target)
    return {"kind":kind,"n":n,"s":s,"R_J":RJ,"R_J_over_n":RJ/n,"EC":[float(x) for x in EC],"Lambda":Lam,"target":target,"support":int(len(supp)),"min_p":float(p.min())}
out={"HMIN":HMIN,"u1":u,"points":[]}
def add(p,ops,s,kind):
    st=evalj(p,ops,s,kind); out["points"].append(st); return st
# reconstruct p1,p2,H
uops={n:build_ops(n,u) for n in [1,2,3]}
W1m=W1(u); A=W1m-(1/theta)*np.ones((7,7)); U,sv,Vt=np.linalg.svd(A); null=Vt[np.sum(sv>1e-10):].T
p0=np.ones(7)/7; fdim=null.shape[1]; Csum=np.ones(7)@null; uu,ss,vv=np.linalg.svd(Csum.reshape(1,fdim)); Bf=null@vv[np.sum(ss>1e-12):].T; fdim2=Bf.shape[1]
p1=None; best=None
for Z in itertools.combinations(range(7),fdim2):
    Zl=list(Z)
    if fdim2>0:
        if np.linalg.matrix_rank(Bf[Zl,:])<fdim2: continue
        t=np.linalg.solve(Bf[Zl,:],-p0[Zl]); pp=p0+Bf@t
    else: pp=p0.copy()
    if pp.min()>-1e-10:
        pp=np.maximum(pp,0); pp/=pp.sum(); H=float(-np.sum(pp[pp>0]*np.log(pp[pp>0])))
        if best is None or H<best: best=H; p1=pp
n2dat=json.loads((ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json").read_text())
p2=np.array(min(n2dat,key=lambda e:abs(e["s"]-u))["p"],float); p2/=p2.sum()
Hp=np.array([1/49 if sum([1,2,3][t]*((x//(7**(2-t)))%7) for t in range(3))%7==0 else 0.0 for x in range(343)])
kron=lambda *a: __import__('functools').reduce(np.kron,a)
base3={"H":Hp,"uniform":np.ones(343)/343,"p1^3":kron(p1,p1,p1),"p1_x_p2":kron(p1,p2)}
t0=time.time()
for k,p in base3.items(): add(p,uops[3],u,"base_"+k)
# n2 base + LP + mixtures
pts2=[p2,kron(p1,p1),np.ones(49)/49]
for k,p in [("p2",p2),("p1^2",pts2[1])]: add(p,uops[2],u,"base_"+k)
W2=uops[2][0]; N=49; Aeq=np.vstack([W2,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-2)),[1.0]])
rng=np.random.default_rng(2222); lp2=[]
for t in range(80):
    rr=linprog(rng.normal(size=N),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if rr.success:
        pp=np.maximum(rr.x,0); pp/=pp.sum()
        if np.max(np.abs(W2@pp-theta**(-2)))<1e-7: lp2.append(pp)
for j,pp in enumerate(lp2): add(pp,uops[2],u,f"n2_LP_{j}")
for t in range(30):
    k=int(rng.integers(2,4)); idx=rng.choice(3+len(lp2),size=k,replace=False); pool=pts2+lp2; w=rng.dirichlet(np.ones(k)); pp=sum(w[j]*pool[idx[j]] for j in range(k)); add(pp,uops[2],u,f"n2_mix_{t}")
print("n2 done",len(lp2),"time",time.time()-t0,flush=True)
# n3 LP 120
W3,M13,d3=uops[3]; Aeq=np.vstack([W3,np.ones((1,343))]); beq=np.concatenate([np.full(343,theta**(-3)),[1.0]])
rng=np.random.default_rng(2323); lp3=[]
for t in range(120):
    rr=linprog(rng.normal(size=343),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*343,method="highs")
    if rr.success:
        pp=np.maximum(rr.x,0); pp/=pp.sum()
        if np.max(np.abs(W3@pp-theta**(-3)))<1e-7: lp3.append(pp)
for j,pp in enumerate(lp3): add(pp,uops[3],u,f"n3_LP_{j}")
print("n3 LP done",len(lp3),"time",time.time()-t0,flush=True)
pool3=list(base3.values())+lp3
# random mixtures 120
for t in range(120):
    k=int(rng.integers(2,6)); idx=rng.choice(len(pool3),size=k,replace=False); w=rng.dirichlet(np.ones(k)); pp=sum(w[j]*pool3[idx[j]] for j in range(k)); add(pp,uops[3],u,f"n3_mix_{t}")
# deformed H directions 80: t log-uniform 1e-4..0.9 with q random pool
for t in range(80):
    q=pool3[int(rng.integers(len(pool3)))]; tt=10**(-4+ (rng.random())*(math.log10(0.9)+4))
    pp=(1-tt)*Hp+tt*q; add(pp,uops[3],u,f"deform_H_{t}_t{tt:.2g}")
print("n3 mixtures/deform done time",time.time()-t0,flush=True)
# other window s: Hdef at .56,.57,.58,.59,.6 and n3_minimizers grid p at .56,.58,.6; n2 grid
n3m=json.loads((ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/n3_minimizers.json").read_text())
for s in [0.56,0.57,0.58,0.59,0.6]:
    ops=build_ops(3,s); add(Hp,ops,s,f"Hdef_s{s:.2f}")
for g in n3m.get("grid",[]):
    s=float(g["s"])
    if 0.5549<=s<=0.6001:
        ops=build_ops(3,s); add(np.array(g["p"],float),ops,s,f"n3_grid_s{s:.2f}")
# n2 minimizers grid other s
for e in n2dat:
    s=float(e["s"])
    if 0.5549<=s<=0.6001 and abs(s-u)>1e-9:
        ops=uops[2]; add(np.array(e["p"],float),ops,s,f"n2_grid_s{s:.2f}")
print("window s done time",time.time()-t0,flush=True)
# non-product n6 mixtures: evaluate R_J for lam=.8 and .5 with H2=ker((1,2,4))
# build block support rows
def supp(k,c=0): return np.array([x for x in range(343) if sum(k[t]*((x//(7**(2-t)))%7) for t in range(3))%7==c])
H1=supp((1,2,3)); H2=supp((1,2,4)); unionblock=sorted(set(int(v) for v in list(H1)+list(H2)))
W3s=build_W3=build_ops(3,u)[0]
nbu={}
for x in unionblock:
    arr=[]; xd=[(x//(7**(2-t)))%7 for t in range(3)]
    for y in unionblock:
        if W3s[x,y]!=0:
            yd=[(y//(7**(2-t)))%7 for t in range(3)]; a=sum(1 for t in range(3) if (yd[t]-xd[t])%7 in (1,6)); arr.append((int(y),float(W3s[x,y]),a))
    nbu[x]=arr
def mix_point(lam,HA,HB):
    pd={}
    for x1 in HA:
        for x2 in HA: pd[(int(x1),int(x2))]=pd.get((int(x1),int(x2)),0.0)+lam/2401
    for x1 in HB:
        for x2 in HB: pd[(int(x1),int(x2))]=pd.get((int(x1),int(x2)),0.0)+(1-lam)/2401
    posset=set(int(x1*343+x2) for (x1,x2) in pd); supplist=sorted(posset); p6=np.zeros(117649)
    for (x1,x2),v in pd.items(): p6[x1*343+x2]+=v
    # row raw W
    row={}
    for x in supplist:
        x1,x2=divmod(x,343); ent=[]
        for y1,w1,a1 in nbu[x1]:
            for y2,w2,a2 in nbu[x2]:
                y=y1*343+y2
                if y in posset: ent.append((y,w1*w2,a1+a2))
        row[x]=ent
    m=sum(float(p6[y])*w for y,w,a in row[supplist[0]])
    E=0.0
    for x in supplist:
        for y,w,a in row[x]: E+=float(p6[x])*float(p6[y])*w*a
    Lam=E/(m*6); target=6*Lam*ln(1/u)
    EC=np.zeros(6)
    for x in supplist:
        px=float(p6[x]); ent=[(y,float(p6[y])*w) for y,w,a in row[x] if p6[y]>0]; rs=sum(v for y,v in ent); rr=[(y,v/rs) for y,v in ent]
        digs6=np.array([[(y//(7**(5-t)))%7 for t in range(6)] for y,v in rr],dtype=np.int8)
        def rec(i,pref,prob):
            groups={}
            for idx,(y,v) in enumerate(rr):
                if i==0 or tuple(int(t) for t in digs6[idx][:i])==pref: groups[int(digs6[idx][i])]=groups.get(int(digs6[idx][i]),0.0)+v
            tot=sum(groups.values())
            if tot<=0: return
            C=sum((val/tot)**2 for val in groups.values()); EC[i]+=px*prob*C
            if i<5:
                for a,val in groups.items():
                    if val>0: rec(i+1,pref+(a,),val)
        rec(0,(),1.0)
    RJ=float(-np.sum(np.log(EC))-target)
    return {"kind":f"nonproduct_n6_lam{lam}","n":6,"s":u,"R_J":RJ,"R_J_over_n":RJ/6,"EC":[float(x) for x in EC],"Lambda":Lam,"target":target,"support":len(supplist),"min_p":float(p6.min())}
for lam in [0.8,0.5]:
    st=mix_point(lam,H1,H2); out["points"].append(st); print("mix n6",lam,"RJ",st["R_J"],"EC",[round(x,5) for x in st["EC"]],"time",time.time()-t0,flush=True)
# summary
rows=out["points"]
def minrow(n=None,skey=None):
    r=[x for x in rows if n is None or x["n"]==n]
    return min(r,key=lambda x:x["R_J"]) if r else None
out["summary"]={"count":len(rows),"min_R_J":minrow(),"any_R_J_le_0":any(x["R_J"]<=0 for x in rows),
 "below_H":any(x["R_J"]<HMIN-1e-9 for x in rows),"below_H_points":[x["kind"] for x in rows if x["R_J"]<HMIN-1e-9],
 "min_by_n":{str(n):minrow(n=n) for n in [1,2,3,6]},
 "count_LP_n3":len(lp3),"count_LP_n2":len(lp2),
 "known_H":HMIN}
(OUT/"01_wider_rj_search.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY count",len(rows),"min",(out["summary"]["min_R_J"]["kind"],out["summary"]["min_R_J"]["R_J"]),"anyneg",out["summary"]["any_R_J_le_0"],"belowH",out["summary"]["below_H"],out["summary"]["below_H_points"],"time",time.time()-t0,flush=True)
