"""Phase 26: search arbitrary p n1/n2/n3 for violation of Delta=R_J(p)-sum w_a R_J(p_a)."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
def W1(s=u):
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W
def build(n):
    W=W1(); D=np.zeros((7,7))
    for i in range(7): D[i,(i+1)%7]=u; D[i,(i-1)%7]=u
    for _ in range(n-1): W=np.kron(W,W1())
    M1=np.zeros_like(W)
    for site in range(n):
        mats=[D if j==site else W1() for j in range(n)]
        M=mats[0]
        for j in range(1,n): M=np.kron(M,mats[j])
        M1+=M
    digs=np.array([[(x//(7**(n-1-t)))%7 for t in range(n)] for x in range(7**n)],dtype=np.int8)
    rows=[[(y,float(W[x,y])) for y in range(7**n) if W[x,y]!=0] for x in range(7**n)]
    return W,M1,digs,rows
OPS={n:build(n) for n in [1,2,3]}
def evalRJ(p,n):
    W,M1,digs,rows=OPS[n]; p=np.maximum(np.asarray(p,float),0); p/=p.sum(); m=float(p@(W@p)); E=float(p@(M1@p))/m; Lam=E/n; target=n*Lam*ln(1/u)
    supp=np.where(p>1e-14)[0]; EC=np.zeros(n)
    for x in supp:
        px=float(p[x]); ent=[(y,float(p[y])*w) for y,w in rows[x] if p[y]>1e-14]; rs=sum(v for y,v in ent)
        if rs<=0: continue
        row=[(y,v/rs) for y,v in ent]
        def rec(i,pref,prob):
            groups={}
            for y,v in row:
                if i==0 or tuple(int(t) for t in digs[y][:i])==pref: groups[int(digs[y][i])]=groups.get(int(digs[y][i]),0.0)+v
            tot=sum(groups.values())
            if tot<=0: return
            C=sum((val/tot)**2 for val in groups.values()); EC[i]+=px*prob*C
            if i<n-1:
                for a,val in groups.items():
                    if val>0: rec(i+1,pref+(a,),val)
        rec(0,(),1.0)
    return {"R_J":float(-np.sum(np.log(EC))-target),"EC":[float(x) for x in EC],"Lambda":Lam,"target":target,"m":m,"support":int(len(supp)),"min_p":float(p.min())}
def delta(p,n):
    st=evalRJ(p,n)
    if n==1:
        st.update({"weighted_slice_R_J":0.0,"delta":st["R_J"],"slice_count":0,"slice_RJ_min":None,"slice_RJ_max":None}); return st
    arr=np.asarray(p,float).reshape([7]*n); sm=0.0; wsum=0.0; slvals=[]; nz=0
    for a in range(7):
        sl=arr[a].ravel(); w=float(sl.sum())
        if w<=1e-15: continue
        nz+=1; pa=sl/w; ss=evalRJ(pa,n-1); sm+=w*ss["R_J"]; wsum+=w; slvals.append(ss["R_J"])
    st["weighted_slice_R_J"]=sm; st["delta"]=st["R_J"]-sm; st["slice_count"]=nz; st["slice_RJ_min"]=min(slvals); st["slice_RJ_max"]=max(slvals); return st
rng=np.random.default_rng(2626); out={"u1":u,"points":[],"n1":{},"optimization":[]}
stats={"n2":{"count":0,"min_delta":1e9,"neg":0,"eq":0,"argmin":None},"n3":{"count":0,"min_delta":1e9,"neg":0,"eq":0,"argmin":None},"n1":{"count":0,"min_RJ":1e9,"neg":0,"argmin":None}}
def record(p,n,tag,store=False):
    st=delta(p,n); st["kind"]=tag; stc={"R_J":st["R_J"],"delta":st["delta"],"weighted_slice_R_J":st["weighted_slice_R_J"],"EC":st["EC"],"support":st["support"],"Lambda":st["Lambda"]}
    s=stats[f"n{n}"]; s["count"]+=1
    key="R_J" if n==1 else "delta"
    if st[key]<s.get("min_delta",s.get("min_RJ",1e9)):
        if n==1: s["min_RJ"]=st["R_J"]
        else: s["min_delta"]=st["delta"]; s["argmin"]=stc
    if n>1:
        if st["delta"]<0: s["neg"]+=1
        if abs(st["delta"])<1e-9: s["eq"]+=1
    elif st["R_J"]<0: s["neg"]+=1
    if store: out["points"].append(stc)
    return st
# n1 search
for t in range(2000):
    if t<500: p=rng.dirichlet(np.ones(7)*float(rng.choice([.1,.3,1,3,10])))
    elif t<1000:
        k=int(rng.integers(1,8)); p=np.zeros(7); p[rng.choice(7,size=k,replace=False)]=rng.dirichlet(np.ones(k))
    elif t<1500:
        eps=10**(-rng.uniform(0,6)); p=(1-eps)*np.eye(7)[rng.integers(7)]+eps*rng.dirichlet(np.ones(7))
    else:
        p=np.ones(7)/7+rng.normal(scale=10**(-rng.uniform(0,3)),size=7); p=np.maximum(p,0); p/=p.sum()
    record(p,1,"n1_random")
print("n1 stats",stats["n1"],flush=True)
for n in [2,3]:
    N=7**n; t0=time.time()
    # Dirichlet alpha families
    for t in range(250):
        alpha=float(rng.choice([.1,.3,.7,1,2,5]))
        p=rng.dirichlet(np.ones(N)*alpha); record(p,n,f"dirichlet_alpha{alpha}")
    # sparse supports uniform/Dirichlet
    ks=[1,2,3,5,10,20,49] if n==2 else [1,2,3,5,10,20,50,100,200,343]
    for k in ks:
        for t in range(25):
            supp=rng.choice(N,size=min(k,N),replace=False); p=np.zeros(N)
            if t%2==0: p[supp]=1.0/len(supp)
            else: p[supp]=rng.dirichlet(np.ones(len(supp)))
            record(p,n,f"sparse_k{k}")
    # near delta
    for t in range(120):
        x0=int(rng.integers(N)); eps=10**(-rng.uniform(0,7)); q=rng.dirichlet(np.ones(N)*float(rng.choice([.1,.5,1,3])))
        p=(1-eps)*np.eye(N)[x0]+eps*q; record(p,n,f"near_delta_eps{eps:.2g}")
    # random convex of atoms / sparse mixtures
    for t in range(120):
        k=int(rng.integers(2,8)); idx=rng.choice(N,size=k,replace=False); w=rng.dirichlet(np.ones(k)); p=np.zeros(N); p[idx]=w; record(p,n,f"atomic_k{k}")
    print("n",n,"random stats before opt",stats[f"n{n}"],"time",time.time()-t0,flush=True)
# face points check (known)
# opt n2 softmax dim49 SLSQP/Powell multistart
def softmax(z):
    z=z-np.max(z); e=np.exp(z); return e/e.sum()
def obj2(z):
    p=softmax(z); return delta(p,2)["delta"]
def obj3(z):
    p=softmax(z); return delta(p,3)["delta"]
for n,obj,dim,runs in [(2,obj2,49,3),(3,obj3,40,2)]:
    N=7**n; starts=[]
    starts.append(np.log(np.ones(N)/N))
    x=np.zeros(N); x[0]=2.0; starts.append(x)
    starts.append(rng.normal(scale=1.0,size=N))
    for si in range(runs):
        z0=starts[si%len(starts)]
        try:
            if si%2==0: r=minimize(obj,z0,method="SLSQP",options={"maxiter":25,"ftol":1e-9})
            else: r=minimize(obj,z0,method="Powell",options={"maxiter":2,"xtol":1e-3,"ftol":1e-6})
            p=softmax(r.x); st=delta(p,n); out["optimization"].append({"n":n,"start":si,"method":("SLSQP" if si%2==0 else "Powell"),"delta":st["delta"],"R_J":st["R_J"],"weighted":st["weighted_slice_R_J"],"success":bool(r.success),"support":st["support"]})
            print("opt",n,si,"delta",st["delta"],"succ",r.success,flush=True)
        except Exception as e: print("opt fail",n,si,e,flush=True)
# summary
out["stats"]=stats
out["min_delta"]={"n2":stats["n2"]["argmin"],"n3":stats["n3"]["argmin"],"n1_min_RJ":stats["n1"]["argmin"]}
out["equality_count"]={"n2":stats["n2"]["eq"],"n3":stats["n3"]["eq"]}
(OUT/"01_delta_search.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY",out["stats"],"opt",out["optimization"],flush=True)
