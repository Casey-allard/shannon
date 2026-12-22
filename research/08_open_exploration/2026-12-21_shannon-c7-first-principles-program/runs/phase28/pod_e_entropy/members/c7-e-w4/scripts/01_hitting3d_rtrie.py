#!/usr/bin/env python3
"""Phase-28: D-trie evaluator for uniform K^perp (u1), verify n6 K/K* and n9
direct sums, randomized search for 3D hitting K<=F7^9, compute R2/R_phi."""
import json, math, itertools, random, time, functools
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
@functools.lru_cache(maxsize=None)
def phi(C):
    if C>=1: return 0.0
    if C<=1/7: return math.log(7)
    best=1e9
    for m in range(1,8):
        mu=1.0/m; V=C-1.0/m
        if V<-1e-14: continue
        V=max(0.0,V)
        for k in range(1,m):
            db=math.sqrt(V*(m-k)/(k*m)); da=math.sqrt(V*k/((m-k)*m)); b=mu+db; a=mu-da
            if a<-1e-12: continue
            a=max(0.0,a); ent=-k*(b*math.log(b) if b>0 else 0.0)-(m-k)*(a*math.log(a) if a>0 else 0.0)
            if ent<best: best=ent
    return best
def nullspace_mod7(basis,n):
    A=np.array(basis,dtype=int)%7; rows=len(A); M=A.copy(); piv=[]; r=0
    for c in range(n):
        pr=next((i for i in range(r,rows) if M[i,c]%7!=0),None)
        if pr is None: continue
        M[[r,pr]]=M[[pr,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=(M[r]*inv)%7
        for i in range(rows):
            if i!=r and M[i,c]%7: M[i]=(M[i]-M[i,c]*M[r])%7
        piv.append(c); r+=1
        if r==rows: break
    free=[c for c in range(n) if c not in piv]; ns=[]
    for f in free:
        v=np.zeros(n,dtype=int); v[f]=1
        for ri,c in enumerate(piv): v[c]=(-M[ri,f])%7
        ns.append(v)
    return ns
def compatible_D(basis,n):
    ns=nullspace_mod7(basis,n); d=len(ns); K=7**d; D=[]; Z=0.0; Z2=0.0; Ewt=0.0; S2=0.0
    # enumerate tuples; filter coords in 0,1,6
    for idx in range(K):
        t=idx; z=np.zeros(n,dtype=int)
        for j in range(d): z=(z+(t%7)*ns[j])%7; t//=7
        if np.all((z==0)|(z==1)|(z==6)):
            w=int(np.sum((z==1)|(z==6))); D.append(z.copy()); ww=u1**w; Z+=ww; Z2+=(u1*u1)**w; Ewt+=w*ww
    Kp=K; m=Z/Kp; Cfull=Z2/(Kp*Kp*m*m); E=Ewt/(Kp*m); target=E*math.log(1/u1); Rfull=-math.log(Cfull)-target
    return {"n":n,"K_perp_size":Kp,"D_size":len(D),"D":D,"Z":Z,"E":E,"m":m,"target":target,"C_full":Cfull,"R_full":Rfull}
def trie_stats(D,n,target):
    # prefix distribution over d in D weights W_d
    weights=[u1**int(np.sum((d==1)|(d==6))) for d in D]
    Z=sum(weights)
    # build prefix maps: for each i, prefix -> mass vector over symbols d_i
    ER2=0.0; ERphi=0.0; EC=[]
    for i in range(n):
        groups={}
        for d,w in zip(D,weights):
            pref=tuple(int(x) for x in d[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(d[i])]+=w
        er=0.0; erp=0.0; ec=0.0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); prob=mm/Z
            er-=prob*math.log(C); erp+=prob*phi(round(C,15)); ec+=prob*C
        ER2+=er; ERphi+=erp; EC.append(ec)
    return {"R2":ER2-target,"R_phi":ERphi-target,"E_neg_lnC":ER2,"E_phi":ERphi,"EC":EC}
def eval_basis(basis,n,label=""):
    q=compatible_D(basis,n); ts=trie_stats(q["D"],n,q["target"])
    return {"label":label,"n":n,"basis":[list(map(int,b)) for b in basis],"K_perp_size":q["K_perp_size"],"D_size":q["D_size"],
            "E":q["E"],"m":q["m"],"R_full":q["R_full"],"R2":ts["R2"],"R_phi":ts["R_phi"],"EC":ts["EC"],"target":q["target"]}
def is_hitting_forms(forms):
    # forms list length9 each 3-vector; check every nonzero x covered; also rank forms=3
    M=np.array(forms,dtype=int)%7
    if np.linalg.matrix_rank(M.astype(float))<3: return False
    pts=list(itertools.product(range(7),repeat=3)); pts=[x for x in pts if any(x)]
    for x in pts:
        if not any(int(np.dot(f,x)%7) in (3,4) for f in forms): return False
    return True
def basis_from_forms(forms):
    # columns of L: K image; basis vectors K for x=e0,e1,e2
    M=np.array(forms,dtype=int)%7
    return [list(M[:,j]%7) for j in range(3)]
# verify n6 K,K*
rows=[]
K=[[1,1,2,4,6,4],[5,3,2,1,5,6]]; Kstar=[[4,2,1,4,3,0],[4,3,1,1,0,2]]
for nm,b in [("K6",K),("K6*",Kstar)]:
    r=eval_basis(b,6,nm); rows.append(r); print(nm,"D",r["D_size"],"E",r["E"],"Rfull",r["R_full"],"R2",r["R2"],"Rphi",r["R_phi"])
# n9 allowed lines direct sums
lines=[[1,2,3],[1,2,4],[1,3,2],[1,3,5],[1,4,2],[1,4,5],[1,5,3],[1,5,4]]
for idx,v in enumerate(lines[:2]):
    b=[[v[0],v[1],v[2]]+[0]*6, [0]*3+K[0], [0]*3+K[1]]
    r=eval_basis(b,9,"K6+line%d"%idx); rows.append(r); print(r["label"],"D",r["D_size"],"R2",r["R2"],"Rphi",r["R_phi"],"Rfull",r["R_full"])
    b=[[v[0],v[1],v[2]]+[0]*6, [0]*3+Kstar[0], [0]*3+Kstar[1]]
    r=eval_basis(b,9,"Kstar+line%d"%idx); rows.append(r); print(r["label"],"D",r["D_size"],"R2",r["R2"],"Rphi",r["R_phi"],"Rfull",r["R_full"])
    b=[[v[0],v[1],v[2]]+[0]*6, [0]*3+lines[1]+[0]*3, [0]*6+lines[2]]
    r=eval_basis(b,9,"3lines%d"%idx); rows.append(r); print(r["label"],"D",r["D_size"],"R2",r["R2"],"Rphi",r["R_phi"],"Rfull",r["R_full"])
# random search for hitting 9 forms via randomized greedy set cover
pts=[x for x in itertools.product(range(7),repeat=3) if any(x)]; npts=len(pts)
forms=[f for f in itertools.product(range(7),repeat=3) if any(f)]
cover=[]
for f in forms:
    mask=0
    for j,x in enumerate(pts):
        if (f[0]*x[0]+f[1]*x[1]+f[2]*x[2])%7 in (3,4): mask|=1<<j
    cover.append(mask)
full=(1<<npts)-1
rng=random.Random(20261231); found=[]; t0=time.time()
for trial in range(800):
    # randomized greedy: pick form maximizing marginal coverage with noise tie
    unc=full; chosen=[]
    for step in range(9):
        best=None; bestscore=-1
        # sample 80 forms plus all? 342*9 fine
        for fi,m in enumerate(cover):
            if fi in chosen: continue
            sc=(m&unc).bit_count()
            if sc>bestscore or (sc==bestscore and rng.random()<.5):
                bestscore=sc; best=fi
        chosen.append(best); unc &= ~cover[best]
        if unc==0: break
    if unc!=0: continue
    fs=[forms[i] for i in chosen]
    if not is_hitting_forms(fs): continue
    b=basis_from_forms(fs)
    # canonicalize subspace: basis from forms columns; dedupe by row-reduced basis of K? use tuple of RREF of basis matrix
    B=np.array(b,dtype=int)%7
    # RREF
    M=B.copy(); piv=[]; r=0
    for c in range(9):
        pr=next((i for i in range(r,3) if M[i,c]%7!=0),None)
        if pr is None: continue
        M[[r,pr]]=M[[pr,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=(M[r]*inv)%7
        for i in range(3):
            if i!=r and M[i,c]%7: M[i]=(M[i]-M[i,c]*M[r])%7
        piv.append(c); r+=1
        if r==3: break
    key=tuple(M.reshape(-1).tolist())
    if any(k==key for k,_ in found): continue
    r=eval_basis(b,9,"rand%d"%len(found)); r["forms"]=fs; found.append((key,r)); rows.append(r)
    print("hit plane",len(found),"trial",trial,"R2",r["R2"],"Rphi",r["R_phi"],"D",r["D_size"],"Rfull",r["R_full"])
    if len(found)>=12: break
print("hitting planes found",len(found),"trials",trial,"elapsed",time.time()-t0)
out={"rows":rows,"n_hitting_found":len(found),"hitting_trials":trial+1,"elapsed":time.time()-t0,
     "min_R2":min(rows,key=lambda r:r["R2"]),"min_Rphi":min(rows,key=lambda r:r["R_phi"]),
     "negative_R2":[r["label"] for r in rows if r["R2"]<=0],"negative_Rphi":[r["label"] for r in rows if r["R_phi"]<=0],
     "note":"D-trie evaluator; random hitting-plane search via randomized set cover on forms; not exhaustive."}
with open(OUT/"hitting3d_rtrie.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("MIN R2",out["min_R2"]["label"],out["min_R2"]["R2"],"MIN Rphi",out["min_Rphi"]["label"],out["min_Rphi"]["R_phi"],"neg",out["negative_R2"],out["negative_Rphi"])
