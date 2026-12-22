#!/usr/bin/env python3
"""Phase 28 (c7-e-w3): 3D hitting K<=F7^9 as projective covering; random indecomposable samples; R2/Rphi via box torsion trie."""
import itertools, json, math, time
from pathlib import Path
from collections import defaultdict
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
P=7; n=9; u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log; ln1u=math.log(1/u)
# nonzero coefficient vectors of F7^3
V=np.array([(a,b,c) for a in range(7) for b in range(7) for c in range(7) if (a,b,c)!=(0,0,0)],dtype=np.int64)
# projective points of PG(2,7): normalize first nonzero to1
PG=[]; seen=set()
for a,b,c in V:
    v=np.array([int(a),int(b),int(c)])
    nz=np.nonzero(v)[0][0]; inv=pow(int(v[nz]),-1,7); v=(v*inv)%7
    t=tuple(int(x) for x in v)
    if t not in seen: seen.add(t); PG.append(v)
print("PG points",len(PG),"nonzero vectors",len(V))

def hitting(G):
    C=(V@G)%7
    return bool(np.all(np.any((C==3)|(C==4),axis=1)))

def rank7(rows):
    A=np.array(list(rows),dtype=object)%7; m,n=A.shape; r=0
    for c in range(n):
        piv=None
        for i in range(r,m):
            if A[i,c]%7: piv=i;break
        if piv is None: continue
        A[[r,piv]]=A[[piv,r]]
        inv=pow(int(A[r,c]),-1,7); A[r]=(A[r]*inv)%7
        for i in range(m):
            if i!=r and A[i,c]%7: A[i]=(A[i]-A[i,c]*A[r])%7
        r+=1
    return r

def decomposable(G):
    # columns g_i in F7^3; find nonempty proper subset I with span(I) intersect span(Ic)=0 and dims sum3
    cols=[tuple(int(G[j,i]) for j in range(3)) for i in range(n)]
    for mask in range(1,(1<<n)-1):
        I=[i for i in range(n) if mask>>i&1]; J=[i for i in range(n) if not (mask>>i&1)]
        if not I or not J: continue
        rI=rank7(cols[i] for i in I); rJ=rank7(cols[j] for j in J)
        if rI+rJ!=3: continue
        # test spans disjoint: stack matrix rank =rI+rJ=3
        r=rank7([list(cols[i]) for i in I]+[list(cols[j]) for j in J])
        if r==3:
            return True,(len(I),len(J))
    return False,None

def weight(d): return u**sum(1 for x in d if x!=0)

def evaluate(G):
    # enumerate box D=Kperp cap {0,+-1}^9
    D=[]
    # vectorize over 3^9 box
    box=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int64)
    # map 6 -> -1 numeric not needed; dot G mod7
    cond=np.all((box@G.T)%7==0,axis=1)
    Sbox=box[cond]
    # represent residues as 0,1,-1 for weight count / prefixes; weight count nonzero same
    D=[]
    for d in Sbox:
        wt=sum(1 for x in d if x!=0)
        D.append((tuple(int(1 if x==1 else (-1 if x==6 else 0)) for x in d),u**wt,wt))
    Z=sum(w for d,w,wt in D)
    Ea=sum(w*a for d,w,a in D)/Z; target=Ea*ln1u
    # prefix trie
    P_i=[]; Eneg=[]; Ephi=[]
    def phi(C):
        C=float(C)
        if C>=1-1e-15: return 0.0
        if C<=1/7+1e-15: return math.log(7)
        best=1e9
        for mm in range(1,8):
            if C<1.0/mm-1e-12: continue
            for k in range(1,mm):
                d2=(C-1.0/mm)*mm/(k*(mm-k))
                if d2<-1e-14: continue
                dlt=math.sqrt(max(d2,0.0)); aa=1.0/mm-k*dlt/mm; b=aa+dlt
                if aa<-1e-12: continue
                aa=max(aa,0.0)
                H=-k*(b*math.log(b) if b>0 else 0.0)-(mm-k)*(aa*math.log(aa) if aa>0 else 0.0)
                if H<best: best=H
        return best
    for i in range(n):
        groups=defaultdict(lambda: defaultdict(float))
        for d,w,a in D: groups[d[:i]][d[i]]+=w/Z
        Ei=neg=ph=0.0
        for pref,mp in groups.items():
            wp=sum(mp.values()); C=sum((v/wp)**2 for v in mp.values())
            Ei+=wp*C; neg+=wp*(-ln(C)); ph+=wp*phi(C)
        P_i.append(Ei); Eneg.append(neg); Ephi.append(ph)
    RJ=sum(-ln(v) for v in P_i)-target; R2=sum(Eneg)-target; Rphi=sum(Ephi)-target
    Cfull=sum((w/Z)**2 for d,w,a in D); Rfull=-ln(Cfull)-target
    return dict(R_J=RJ,R2=R2,R_phi=Rphi,R_full=Rfull,Ea=Ea,target=target,EC=P_i,Eneg=Eneg,Ephi=Ephi,D_size=len(D),Z=Z,Cfull=Cfull)

# verify covering equivalence on a known hitting K6? show for random sample; and examples of direct sums tested elsewhere.
# validate on known direct sums: K6(lead or K*)+line and product of three lines
v1K=[1,1,2,4,6,4]; v2K=[5,3,2,1,5,6]
v1S=[4,2,1,4,3,0]; v2S=[4,3,1,1,0,2]
def direct_G(a,b,line=(1,2,3)):
    G=np.zeros((3,n),dtype=np.int64)
    G[0,:6]=a; G[1,:6]=b; G[2,6:]=line
    return G
validations={}
for nm,G in [("K6+line",direct_G(v1K,v2K)),("Kstar+line",direct_G(v1S,v2S)),
             ("line3product",np.array([[1,2,3,0,0,0,0,0,0],[0,0,0,1,2,3,0,0,0],[0,0,0,0,0,0,1,2,3]],dtype=np.int64))]:
    okh=hitting(G); r=evaluate(G); r["hitting"]=bool(okh); validations[nm]=r
    print("VALID",nm,"hitting",okh,"R2 %.9f Rphi %.9f RJ %.9f Ea %.6f D %d"%(r["R2"],r["R_phi"],r["R_J"],r["Ea"],r["D_size"]))

rng=np.random.default_rng(20261224)
trials=120000; hits=0; indecomp=[]; allhits=[]; viol=[]; decomphits=0
t0=time.time()
for t in range(trials):
    G=rng.integers(0,7,size=(3,n),dtype=np.int64)
    if rank7(G)!=3: continue
    if not hitting(G): continue
    hits+=1
    dec,info=decomposable(G)
    if dec: decomphits+=1; continue
    r=evaluate(G)
    rec=dict(trial=t,G=G.tolist(),decomposable=False)
    rec.update(r)
    indecomp.append(rec)
    if len(allhits)<150: allhits.append(rec)
    if r["R2"]<=0 or r["R_phi"]<=0: viol.append(rec)
    if hits>=100 and len(allhits)>=60: break
print("trials",t,"hits",hits,"decomposable hits",decomphits,"indecomp evaluated",len(indecomp),"time",time.time()-t0)
print("violations",len(viol))
print("min R2",min(r["R2"] for r in indecomp) if indecomp else None,"min Rphi",min(r["R_phi"] for r in indecomp) if indecomp else None)
if indecomp:
    for r in sorted(indecomp,key=lambda z:z["R2"])[:10]:
        print("G",r["G"],"R2 %.6f Rphi %.6f RJ %.6f Ea %.4f D %d"%(r["R2"],r["R_phi"],r["R_J"],r["Ea"],r["D_size"]))
out=dict(n=9,u1=u,theta=theta,PG_points=len(PG),box_size=3**9,trials=t,total_hitting=hits,decomposable_hits=decomphits,n_indecomp_found=len(indecomp),n_evaluated=len(allhits),violations=viol,
         validations=validations,samples=allhits[:150],min_R2=min((r["R2"] for r in indecomp),default=None),min_Rphi=min((r["R_phi"] for r in indecomp),default=None),
         covering_statement="K dim3 hitting{3,4} iff every projective point [v] in PG(2,7) has coordinate values (vG)_i covering all three classes F7*/{+-1} (since all scalar multiples lambda v must hit); equivalently all nonzero vectors avoid {0,+-1,+-2}^9, or 18 affine hyperplanes {l_i=3,4} cover K\\{0}. D9 box enumeration checks this via Kperp.Direct sums K6+line have R2/Rphi additive positive; random hits here decomposed flag via column span partition.")
with open(OUT/"01_covering_theory.json","w") as f: json.dump(out,f,indent=1)
