"""Phase 18: direct n=3 u1-face optimization/search for R_J<=0 or R_full<=0
(face dim218; affine nullspace parameterization, LP vertices, mixtures, Powell/SLSQP)."""
import itertools, json, math, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, minimize
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log; ln7=ln(7)
def W1(s=u):
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W
W=W1()
for _ in range(2): W=np.kron(W,W1())
N=343; m=theta**(-3); target_factor=ln(1/u)
D1=np.zeros((7,7))
for i in range(7): D1[i,(i+1)%7]=u; D1[i,(i-1)%7]=u
M1=np.zeros_like(W)
for site in range(3):
    mats=[D1 if j==site else W1() for j in range(3)]
    M=mats[0]
    for j in range(1,3): M=np.kron(M,mats[j])
    M1+=M
digs=np.array([[(x//(7**(2-t)))%7 for t in range(3)] for x in range(N)],dtype=np.int8)
row_entries=[]
for x in range(N):
    ent=[]
    dx=digs[x]
    for y in range(N):
        if W[x,y]!=0:
            ent.append((y,float(W[x,y])))
    row_entries.append(ent)
# nullspace of W3
U,sv,Vt=np.linalg.svd(W,full_matrices=True)
rank=int(np.sum(sv>1e-9)); Nul=Vt[rank:].T  # 343 x 218
# H vector
Hp=np.array([1/49 if sum([1,2,3][t]*digs[x][t] for t in range(3))%7==0 else 0.0 for x in range(N)])

def evalfull(p):
    p=np.maximum(np.asarray(p,float),0); p/=p.sum(); mp=float(p@(W@p))
    E=float(p@(M1@p))/mp; Lam=E/3; target=3*Lam*ln(1/u)
    Cfull=float(np.sum(p[:,None]*(p[None,:]**2)*(W**2)))/(mp*mp)
    Rfull=-ln(Cfull)-target
    return Rfull,Cfull,target,Lam,mp
def evalj(p):
    p=np.maximum(np.asarray(p,float),0); p/=p.sum(); mp=float(p@(W@p))
    E=float(p@(M1@p))/mp; Lam=E/3; target=3*Lam*ln(1/u)
    supp=np.where(p>1e-14)[0]
    EC=[0.0,0.0,0.0]
    for x in supp:
        px=float(p[x]); wx=[(y,w*float(p[y])) for y,w in row_entries[x] if p[y]>1e-14]
        rs=sum(v for y,v in wx)
        if rs<=0: continue
        row=[(y,v/rs) for y,v in wx]
        def rec(i,pref,prob):
            if i==3: return
            groups={}
            for y,v in row:
                if i==0 or tuple(digs[y][:i])==pref:
                    a=int(digs[y][i]); groups[a]=groups.get(a,0.0)+v
            tot=sum(groups.values())
            if tot<=0: return
            C=sum((val/tot)**2 for val in groups.values())
            EC[i]+=px*prob*C
            if i<2:
                for a,val in groups.items(): rec(i+1,tuple(list(pref)+[a]),val)
        rec(0,(),1.0)
    RJ=-sum(ln(c) for c in EC)-target
    return RJ,EC,target,Lam,mp
out={"u1":u,"theta":theta,"rank_W3":rank,"nullity":Nul.shape[1],"face_dim":Nul.shape[1],"points":[]}
def ev(p,kind):
    rf,cf,t,l,mp=evalfull(p); rj,ec,t2,l2,mp2=evalj(p)
    st={"kind":kind,"R_full":rf,"C_full":cf,"R_J":rj,"EC":ec,"target":t,"Lambda":l,"m":mp,
        "Rfull_le_0":bool(rf<=0),"RJ_le_0":bool(rj<=0),"support":int(np.sum(np.asarray(p)>1e-12)),
        "min_p":float(np.min(np.asarray(p)))}
    out["points"].append(st); return st
print("rank null",rank,Nul.shape,flush=True)
# base points
t0=time.time()
base={"H":Hp,"uniform":np.ones(N)/N,"interior_0.99H_0.01U":0.99*Hp+0.01*np.ones(N)/N}
# p1^3,p1x p2 reconstruct
n2dat=json.loads(Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json").read_text())
p2=np.array(min(n2dat,key=lambda e:abs(e["s"]-u))["p"],float); p2/=p2.sum()
W1m=W1(); A=W1m-(1/theta)*np.ones((7,7)); Uu,ss,VV=np.linalg.svd(A); null=VV[np.sum(ss>1e-10):].T
p0=np.ones(7)/7; fdim=null.shape[1]; Csum=np.ones(7)@null; uu,ss2,vv=np.linalg.svd(Csum.reshape(1,fdim)); Bf=null@vv[np.sum(ss2>1e-12):].T; fdim2=Bf.shape[1]
p1=None; bestH=None
for Z in itertools.combinations(range(7),fdim2):
    Zl=list(Z)
    if fdim2>0:
        if np.linalg.matrix_rank(Bf[Zl,:])<fdim2: continue
        tt=np.linalg.solve(Bf[Zl,:],-p0[Zl]); pp=p0+Bf@tt
    else: pp=p0.copy()
    if pp.min()>-1e-10:
        pp=np.maximum(pp,0); pp/=pp.sum(); H=float(-np.sum(pp[pp>0]*np.log(pp[pp>0])))
        if bestH is None or H<bestH: bestH=H; p1=pp
base["p1^3"]=np.kron(np.kron(p1,p1),p1); base["p1_x_p2"]=np.kron(p1,p2)
# LP vertices n3
Aeq=np.vstack([W,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-3)),[1.0]])
rng=np.random.default_rng(1818); lps=[]
for t in range(10):
    rr=linprog(rng.normal(size=N),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if rr.success:
        pp=np.maximum(rr.x,0); pp/=pp.sum()
        if np.max(np.abs(W@pp-theta**(-3)))<1e-7: lps.append(pp)
for j,pp in enumerate(lps): base[f"LP_{j}"]=pp
print("lps",len(lps),"base",len(base),"time",time.time()-t0,flush=True)
for k,p in base.items():
    st=ev(p,k)
    if k in ["H","uniform","p1^3","p1_x_p2","interior_0.99H_0.01U"] or st["R_full"]<.085 or st["R_J"]<.085:
        print(k,"RJ %.8f Rfull %.8f EC %s"%(st["R_J"],st["R_full"],[round(x,5) for x in st["EC"]]),flush=True)
# random convex mixtures of base points
basekeys=list(base.keys())
mixpts=[]
for t in range(60):
    k=int(rng.integers(2,6)); idx=rng.choice(len(basekeys),size=k,replace=False)
    w=rng.dirichlet(np.ones(k)); pp=sum(w[j]*base[basekeys[idx[j]]] for j in range(k)); mixpts.append(pp)
    st=ev(pp,f"mix_{t}")
for t in range(20):
    # mixtures biased near H: lambda H + (1-lambda) q, lambda~U(.8,1)
    lam=0.8+0.2*rng.random(); q=base[basekeys[int(rng.integers(len(basekeys)))]]
    pp=lam*Hp+(1-lam)*q; mixpts.append(pp); ev(pp,f"H_bias_mix_{t}")
print("after mixtures: overall min RJ %.8f min Rfull %.8f time %.1f"%(min(x["R_J"] for x in out["points"]),min(x["R_full"] for x in out["points"]),time.time()-t0),flush=True)
# slopes along H->q directions
slopes=[]
for name in ["uniform","p1^3","p1_x_p2"]+[f"LP_{j}" for j in range(min(4,len(lps)))]:
    q=base[name]; ts=[1e-4,1e-3,5e-3,0.01,0.02,0.05,0.1,0.2,0.4,0.8,1.0]
    R0j,R0f=out["points"][0]["R_J"],out["points"][0]["R_full"]
    vals=[]
    for t in ts:
        pp=(1-t)*Hp+t*q; rfj,_,_,_,_=evalfull(pp); rjj,_,_,_,_=evalj(pp); vals.append((t,rjj,rfj))
    # initial right slope t=1e-4
    t1,rj1,rf1=vals[0]
    slopes.append({"dir":name,"t1":t1,"slope_RJ_1e-4":(rj1-R0j)/t1,"slope_Rfull_1e-4":(rf1-R0f)/t1,
                   "min_RJ":min(v[1] for v in vals),"min_Rfull":min(v[2] for v in vals),"values":vals})
    print("slope",name,"at1e-4 RJ %.4f Rfull %.4f"%(slopes[-1]["slope_RJ_1e-4"],slopes[-1]["slope_Rfull_1e-4"]),flush=True)
out["slopes_at_H"]=slopes
# convex-hull SLSQP over small base set using softmax logits (include H,uniform,interior,2 LP,p1^3,p1x p2)
sel=["H","uniform","interior_0.99H_0.01U","p1^3","p1_x_p2"]+[f"LP_{j}" for j in range(min(3,len(lps)))]
V=np.array([base[k] for k in sel]); soft=[]
def makeP(z):
    z=np.asarray(z,float); z=z-np.max(z); e=np.exp(z); w=e/e.sum(); p=w@V; p=np.maximum(p,0); p/=p.sum(); return p
def objfull(z):
    p=makeP(z); return evalfull(p)[0]
def objj(z):
    p=makeP(z); return evalj(p)[0]
z0=np.zeros(len(sel))
try:
    r=minimize(objfull,z0,method="SLSQP",options={"maxiter":30,"ftol":1e-10}); print("SLSQP full",r.fun,r.success,r.message,flush=True)
    st=ev(makeP(r.x),"SLSQP_Rfull"); st["success"]=bool(r.success); st["opt_message"]=str(r.message)
except Exception as e: print("SLSQP full fail",e,flush=True)
try:
    r=minimize(objj,z0,method="SLSQP",options={"maxiter":15,"ftol":1e-9}); print("SLSQP J",r.fun,r.success,r.message,flush=True)
    st=ev(makeP(r.x),"SLSQP_RJ"); st["success"]=bool(r.success); st["opt_message"]=str(r.message)
except Exception as e: print("SLSQP J fail",e,flush=True)
# Powell convex weights (fewer evals)
try:
    r=minimize(objfull,z0,method="Powell",options={"maxiter":2,"xtol":1e-4,"ftol":1e-8}); print("Powell full",r.fun,r.success,flush=True)
    st=ev(makeP(r.x),"Powell_Rfull"); st["success"]=bool(r.success)
except Exception as e: print("Powell full fail",e,flush=True)
# projected gradient on interior point in nullspace for R_full; finite diff directional gradient dim218
p_int=base["interior_0.99H_0.01U"]
g=np.zeros(Nul.shape[1])
eps=1e-5
for j in range(Nul.shape[1]):
    v=Nul[:,j]
    pp=p_int+eps*v; pm=p_int-eps*v
    if pp.min()<0 or pm.min()<0:
        g[j]=0.0; continue
    g[j]=(evalfull(pp)[0]-evalfull(pm)[0])/(2*eps)
gnorm=float(np.linalg.norm(g)); print("projected Rfull gradient norm at interior %.6g maxabs %.6g"%(gnorm,float(np.max(np.abs(g)))),flush=True)
out["gradient_at_interior_Rfull"]={"norm":gnorm,"max_abs":float(np.max(np.abs(g))),"dim":len(g)}
# line search along -g in affine nullspace
bestRF,R0f=out["points"][0]["R_full"],evalfull(p_int)[0]
dirn=-g/gnorm if gnorm>1e-14 else g*0
ps=p_int.copy(); step=1e-3; bestval=evalfull(p_int)[0]; cur=ps.copy()
for it in range(5):
    cand=cur+step*Nul@dirn
    if cand.min()<0: step*=0.3; continue
    v=evalfull(cand)[0]
    if v<bestval: bestval=v; cur=cand; step*=1.3
    else: step*=0.3
    if step<1e-8: break
out["interior_projected_gradient_result"]={"start_R_full":evalfull(p_int)[0],"best_R_full":bestval,"improvement":evalfull(p_int)[0]-bestval,"min_p":float(cur.min())}
print("interior grad line",out["interior_projected_gradient_result"],flush=True)
# summarize
rows=out["points"]
out["summary"]={"count":len(rows),"min_R_J":min(rows,key=lambda r:r["R_J"]),"min_R_full":min(rows,key=lambda r:r["R_full"]),
 "any_RJ_le_0":any(r["RJ_le_0"] for r in rows),"any_Rfull_le_0":any(r["Rfull_le_0"] for r in rows),
 "known_H_RJ":out["points"][0]["R_J"],"known_H_Rfull":out["points"][0]["R_full"],
 "min_slope_RJ":min(s["slope_RJ_1e-4"] for s in slopes),"max_slope_RJ":max(s["slope_RJ_1e-4"] for s in slopes),
 "min_slope_Rfull":min(s["slope_Rfull_1e-4"] for s in slopes),"max_slope_Rfull":max(s["slope_Rfull_1e-4"] for s in slopes)}
(OUT/"01_face_opt.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY minRJ",(out["summary"]["min_R_J"]["kind"],out["summary"]["min_R_J"]["R_J"]),"minRfull",(out["summary"]["min_R_full"]["kind"],out["summary"]["min_R_full"]["R_full"]),"anyneg",out["summary"]["any_RJ_le_0"],out["summary"]["any_Rfull_le_0"],"slopes",out["summary"]["min_slope_Rfull"],out["summary"]["min_slope_RJ"],"time",time.time()-t0,flush=True)
