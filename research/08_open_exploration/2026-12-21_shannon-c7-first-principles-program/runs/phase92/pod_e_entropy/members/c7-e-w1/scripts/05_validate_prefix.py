#!/usr/bin/env python3
"""Validate prefix-set cost decomposition against direct trie evaluation for D7721."""
import json, math, os, subprocess, sys
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.normpath(os.path.join(HERE,"..","outputs"))
D=np.load(os.path.join(OUT,"D7721.npy")); wt=np.load(os.path.join(OUT,"wt7721.npy"))
m,n=D.shape
dig=D.astype(np.int64).copy(); dig[dig==6]=-1; dig=dig+1
u1=1.0/(2.0*math.cos(math.pi/7.0))
w=np.exp(wt.astype(np.float64)*math.log(u1)); Z=float(w.sum()); p=w/Z
with open(os.path.join(OUT,"data_meta.json")) as _mf: meta=json.load(_mf)
target=meta["target"]

def phi_full(C):
    # reference two-valued extremizer over m=2..7
    if C>=1.0: return 0.0
    if C<=1.0/7.0: return math.log(7.0)
    best=float("inf")
    for mm in range(2,8):
        val=mm*C-1.0
        if val < -1e-13: continue
        val=max(val,0.0)
        for k in range(1,mm):
            l=mm-k
            dd=math.sqrt(val/(k*l))
            a=(1.0-k*dd)/mm; b=a+dd
            if a < -1e-12 or b<=0.0: continue
            H=-k*b*math.log(b)
            if a>1e-300: H-=l*a*math.log(a)
            best=min(best,H)
    if best==float("inf"): raise ValueError(C)
    return best

def phi_fast(C):
    if C>=1.0-1e-15: return 0.0
    if C<=1.0/3.0+1e-14: return math.log(3.0)
    if C>=0.5:
        s=math.sqrt(2.0*C-1.0); a=0.5*(1.0-s); b=0.5*(1.0+s)
        h=0.0
        if a>0.0: h-=a*math.log(a)
        if b>0.0: h-=b*math.log(b)
        return h
    s=math.sqrt((3.0*C-1.0)*0.5); a=(1.0-2.0*s)/3.0; b=(1.0+s)/3.0
    h=0.0
    if a>0.0: h-=a*math.log(a)
    if b>0.0: h-=2.0*b*math.log(b)
    return h

# 1. phi_fast matches full extremizer on dense grid and on sampled real C
grid=np.linspace(1.0/3.0,1.0,20001)
maxdiff=0.0
for C in list(grid)+[1.0/3.0,0.5,1.0]:
    maxdiff=max(maxdiff,abs(phi_fast(C)-phi_full(C)))
print("phi_fast_vs_full_grid_maxdiff",maxdiff)
assert maxdiff < 1e-13

cache={}
def phi_vec(C):
    out=np.empty_like(C)
    for idx,x in enumerate(C.tolist()):
        v=cache.get(x)
        if v is None: v=phi_fast(x); cache[x]=v
        out[idx]=v
    return out

def direct_trie(order):
    order=list(order)
    parent=np.zeros(m,dtype=np.int64); mass=np.array([1.0])
    Ephi=0.0; Eneg=0.0; RJsum=0.0; EC=0.0
    for lev in range(n):
        j=order[lev]
        key=parent*3+dig[:,j]
        uk,inv=np.unique(key,return_inverse=True)
        mc=np.bincount(inv,weights=p,minlength=len(uk)).astype(np.float64)
        par=(uk//3).astype(np.int64)
        mp=mass[par]; ratio=mc/mp
        C=np.bincount(par,weights=ratio*ratio,minlength=len(mass)).astype(np.float64)
        Cc=np.clip(C,1.0/3.0,1.0)
        Ephi+=float(mass@phi_vec(Cc))
        Eneg+=float(mass@(-np.log(Cc)))
        EC=float(mass@Cc)
        RJsum+=-math.log(EC)
        parent=inv.astype(np.int64); mass=mc
    return {"Ephi":Ephi,"Rphi":Ephi-target,"R2":Eneg-target,"RJ":RJsum-target,
            "Rfull":-math.log(float(p@p))-target}

def cost_formula(mask, j):
    S=[i for i in range(n) if (mask>>i)&1]
    if S:
        key=np.zeros(m,dtype=np.int64)
        for i in S: key=key*3+dig[:,i]
        uk,inv=np.unique(key,return_inverse=True)
    else:
        inv=np.zeros(m,dtype=np.int64); uk=np.zeros(1,dtype=np.int64)
    ng=len(uk)
    gm=np.bincount(inv,weights=p,minlength=ng).astype(np.float64)
    ck=inv*3+dig[:,j]
    cm=np.bincount(ck,weights=p,minlength=3*ng).reshape(ng,3).astype(np.float64)
    ratio=cm/gm[:,None]
    C=np.sum(ratio*ratio,axis=1)
    Cc=np.clip(C,1.0/3.0,1.0)
    return float(gm@phi_vec(Cc)), float(gm@(-np.log(Cc))), float(-math.log(float(gm@Cc)))

def formula_order(order):
    mask=0; Ephi=0.0; Eneg=0.0; ECtot=1.0
    costs=[]
    for j in order:
        a,b,c=cost_formula(mask,j)
        costs.append((mask,j,a,b,c))
        Ephi+=a; Eneg+=b
        # RJ is -log(sum over blocks gm*C) per level, not -log of product
        mask|=1<<j
    return {"Ephi":Ephi,"Rphi":Ephi-target,"R2":Eneg-target,"costs":costs}

tests={
 "identity": list(range(n)),
 "reversed": list(range(n-1,-1,-1)),
 "random1": [9,0,14,3,20,6,11,1,17,4,12,8,19,2,15,7,13,5,18,10,16],
 "random2": [11,4,17,0,8,13,2,19,6,15,1,20,9,5,16,3,12,7,18,10,14],
}
res={"phi_fast_grid_maxdiff":maxdiff,"target":target}
for name,order in tests.items():
    dt=direct_trie(order); fm=formula_order(order)
    dphi=abs(dt["Ephi"]-fm["Ephi"]); dr2=abs(dt["R2"]-fm["R2"])
    print(name,"Rphi",dt["Rphi"],"dEphi",dphi,"dR2",dr2,"costs",len(fm["costs"]))
    res[name]={"order":order,"trie":dt,"formula":{"Ephi":fm["Ephi"],"Rphi":fm["Rphi"],"R2":fm["R2"]},
               "absdiff_Ephi":dphi,"absdiff_R2":dr2}
# probe C++ cost values for all (prefix mask, j) of identity/random1 and compare
probe_masks=[]
keys=[]
for name in ["identity","random1"]:
    order=tests[name]; mask=0
    for j in order:
        probe_masks.append(mask); keys.append((mask,j))
        mask|=1<<j
# unique masks
um=sorted(set(probe_masks))
cmd=[os.path.join(HERE,"04_cost_dp"),"probe",os.path.join(OUT,"Dsig7721.u8"),os.path.join(OUT,"p7721.f64"),
     os.path.join(OUT,"data_meta.json"),OUT]+[str(x) for x in um]
proc=subprocess.run(cmd,capture_output=True,text=True,check=True)
cpp={}
for line in proc.stdout.splitlines():
    if line.startswith("PROBE"):
        _,m_s,j_s,v=line.split(); cpp[(int(m_s),int(j_s))]=float(v)
maxrel=0.0; maxabs=0.0
for mask,j in keys:
    a,b,c=cost_formula(mask,j)
    v=cpp[(mask,j)]
    maxabs=max(maxabs,abs(v-a)); maxrel=max(maxrel,abs(v-a)/max(1e-300,abs(a)))
print("cpp_probe_pairs",len(keys),"maxabs",maxabs,"maxrel",maxrel)
res["cpp_probe"]={"pairs":len(keys),"maxabs":maxabs,"maxrel":maxrel}
# baseline identity Rphi matches brief Decimal80 to ~1e-13
brief_dec="0.94689781016811920848407990385664738689239968677828002732162022375246240552089736375890386750241387223362468166858027971389032610141557753502405732584"
res["identity_float_vs_brief_decimal"]=abs(tests["identity"] and res["identity"]["trie"]["Rphi"]-float(brief_dec))
print("identity Rphi float vs brief decimal:",tests["identity"] and res["identity"]["trie"]["Rphi"],float(brief_dec),res["identity_float_vs_brief_decimal"])
with open(os.path.join(OUT,"05_validate_prefix.json"),"w") as f: json.dump(res,f,indent=1)
print("ALL OK" if maxabs<1e-14 else "CHECK cpp probe")
