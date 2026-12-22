#!/usr/bin/env python3
"""Phase-27: verify n6 hitting-plane crystal K6 and evaluate n9 direct-sum
hitting planes K6+line and 3x line (uniform K^perp); subgroup-sum exact R_full;
hitting/K∩D properties; R_J/R2/R_phi via tensor additivity where known."""
import json, math, itertools, time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
N=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
def nullspace_mod7(basis,n):
    # basis list of length-n vectors mod7; return list of dim nullspace basis vectors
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
def enumerate_subspace(ns,n):
    d=len(ns); K=7**d; Z=np.zeros((K,n),dtype=np.int16)
    # enumerate all tuples base7
    arr=np.indices((7,)*d).reshape(d,-1).T if d>0 else np.zeros((1,0),dtype=int)
    # np.indices order fine
    for j in range(d): Z[:,j if False else 0]=Z[:,0] # dummy
    Z=np.zeros((K,n),dtype=np.int16)
    for idx in range(K):
        t=idx; z=np.zeros(n,dtype=int)
        for j in range(d): z=(z+t%7*ns[j])%7; t//=7
        Z[idx]=z
    return Z
def hitting_check(basis,n):
    # enumerate K=combos 7^dim (dim3=343)
    d=len(basis); bad=0; total=0
    for tup in itertools.product(range(7),repeat=d):
        if all(t==0 for t in tup): continue
        v=np.zeros(n,dtype=int)
        for t,b in zip(tup,basis): v=(v+t*np.array(b))%7
        total+=1
        if not any(int(x) in (3,4) for x in v): bad+=1
    return {"dim":d,"nonzero_codewords":total,"fail_count":bad,"hits_34":bad==0}
def stats_subgroup(basis,n):
    # p uniform on K^perp, K=span(basis)
    ns=nullspace_mod7(basis,n); Z=enumerate_subspace(ns,n); K=Z.shape[0]
    compat=np.ones(K,bool); acount=np.zeros(K,dtype=np.int16)
    for j in range(n):
        d=Z[:,j]; adj=(d==1)|(d==6); eq=(d==0); compat &= (adj|eq); acount+=adj.astype(np.int16)
    W=np.where(compat,u1**acount,0.0); W2=np.where(compat,(u1*u1)**acount,0.0)
    m=float(W.sum())/K; S2=float(W2.sum()); Cfull=S2/(K*K*m*m)
    E=float((acount*W).sum())/(K*m); target=E*math.log(1/u1); Rfull=-math.log(Cfull)-target
    return {"n":n,"K_perp_size":K,"nullspace_dim":len(ns),"m":m,"theta_minus_n":theta**(-n),"m_ratio":m/theta**(-n),
            "E":E,"target":target,"C_full":Cfull,"R_full":Rfull,"S2":S2,"hitting":hitting_check(basis,n)}
rows=[]
# n6 lead K
v1=[1,1,2,4,6,4]; v2=[5,3,2,1,5,6]
r6=stats_subgroup([v1,v2],6); r6["label"]="K6 lead"; rows.append(r6)
print("K6",{k:r6[k] for k in ("K_perp_size","m","m_ratio","E","target","C_full","R_full")},r6["hitting"])
# allowed n3 lines
allowed=[]
for a in range(7):
    for b in range(7):
        if a==0 and b==0: continue
        # projective normalize first nonzero to1
        if a!=0:
            if a!=1: continue
        else:
            if b!=1: continue
        v=[a,b]
# enumerate projective triples by brute all 342 nonzero vectors, check hit, canonical first nonzero1
lines=[]
for v in itertools.product(range(7),repeat=3):
    if all(x==0 for x in v): continue
    first=next(x for x in v if x!=0)
    if first!=1: continue
    # check all scalar multiples hit
    ok=True
    for t in range(1,7):
        if not any((t*x)%7 in (3,4) for x in v): ok=False; break
    if ok: lines.append(list(v))
print("allowed n3 lines",len(lines),lines)
for v in lines:
    rr=stats_subgroup([v],3); rr["label"]="n3 line %s"%v; rows.append(rr)
# n9 constructions: K6 in last6 + line in first3; and three lines blocks
for i,v in enumerate(lines):
    basis=[[v[0],v[1],v[2],0,0,0,0,0,0], [0,0,0]+v1[:3]+v1[3:], [0,0,0]+v2[:3]+v2[3:]] if False else None
# proper embedding: first block line v; last6 K6 basis shifted 3
b_line=[v[0],v[1],v[2],0,0,0,0,0,0] if False else None
for idx,v in enumerate(lines):
    b1=[v[0],v[1],v[2]]+[0]*6; b2=[0,0,0]+v1; b3=[0,0,0]+v2
    rr=stats_subgroup([b1,b2,b3],9); rr["label"]="n9 line%d + K6"%idx; rr["kind"]="K6xline"; rows.append(rr)
# direct sum of 3 lines: use first few combos (all 8^3=512 too many; sample/structured all same if line equivalent; test some)
import itertools as it
for combo in [(0,0,0),(0,1,2),(1,2,3),(0,3,6),(2,4,7)]:
    if max(combo)>=len(lines): continue
    b=[]
    for j,idx in enumerate(combo):
        v=lines[idx]; b.append([0]*(3*j)+v+[0]*(6-3*j))
    rr=stats_subgroup(b,9); rr["label"]="n9 line%s"%list(combo); rr["kind"]="3xline"; rows.append(rr)
print("--- n9 results")
for rr in rows:
    if rr["n"]==9:
        print(rr["label"],"Kperp",rr["K_perp_size"],"m/theta",round(rr["m_ratio"],10),"E",round(rr["E"],8),"Rfull",round(rr["R_full"],8),"Cfull",round(rr["C_full"],8),"hitting",rr["hitting"]["hits_34"])
# known n6 lead R_J etc (read from phase27 lead text; also R_J/R2/Rphi additivity values)
lead={"n6_lead":{"R_J":0.105648767,"R2":0.190253473,"R_phi":0.32882,"H_minus_L":math.log(2401)-6*math.log(theta)}}
# n9 R_J/R2/Rphi via additivity using lead K6 values + n3 line H values from phase14/17 (H u1)
H_RJ=0.08125121108865263; H_R2=0.08125121108865319; H_Rphi=0.152490662953651
for rr in rows:
    if rr["n"]==9 and rr.get("kind")=="K6xline":
        rr["R_J_if_additive"]=lead["n6_lead"]["R_J"]+H_RJ; rr["R2_if_additive"]=lead["n6_lead"]["R2"]+H_R2; rr["R_phi_if_additive"]=lead["n6_lead"]["R_phi"]+H_Rphi
    elif rr["n"]==9 and rr.get("kind")=="3xline":
        rr["R_J_if_additive"]=3*H_RJ; rr["R2_if_additive"]=3*H_R2; rr["R_phi_if_additive"]=3*H_Rphi
out={"rows":rows,"allowed_n3_lines":lines,"lead_n6_values":lead,
     "note":"R_full exact via subgroup sums; R_J/R2/R_phi for n9 products via tensor additivity from n6 lead (given) and H; not independently chain-evaluated n9."}
with open(OUT/"hitting_n6_n9.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("summaries")
for rr in rows:
    print(rr["label"],"n",rr["n"],"Rfull",rr["R_full"],"hits",rr["hitting"]["hits_34"],"mins",rr.get("R_J_if_additive"))
