#!/usr/bin/env python3
"""Phase 29 (c7-e-w3): 4D hitting K<=F7^12 theory; direct sums and shears; n12 D-trie R2/Rphi."""
import itertools,json,math,time
from pathlib import Path
from collections import defaultdict
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
P=7; n=12; u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log; ln1u=math.log(1/u)
# box {0,+-1}^12 residues 0,1,6
BOX=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int64)
# all nonzero vectors F7^4 for hitting tests
V4=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64); V4=V4[np.any(V4!=0,axis=1)]
def rank7(G):
    A=np.array(G,dtype=object)%7; m,nn=A.shape; r=0
    for c in range(nn):
        piv=None
        for i in range(r,m):
            if A[i,c]%7: piv=i;break
        if piv is None: continue
        A[[r,piv]]=A[[piv,r]]; inv=pow(int(A[r,c]),-1,7); A[r]=(A[r]*inv)%7
        for i in range(m):
            if i!=r and A[i,c]%7: A[i]=(A[i]-A[i,c]*A[r])%7
        r+=1
    return r
def hitting(G):
    C=(V4@G)%7
    return bool(np.all(np.any((C==3)|(C==4),axis=1)))
def phi(C):
    C=float(C)
    if C>=1-1e-15:return 0.0
    if C<=1/7+1e-15:return math.log(7)
    best=1e9
    for mm in range(1,8):
        if C<1.0/mm-1e-12:continue
        for k in range(1,mm):
            d2=(C-1.0/mm)*mm/(k*(mm-k))
            if d2<-1e-14:continue
            dl=math.sqrt(max(d2,0.0)); aa=1.0/mm-k*dl/mm; b=aa+dl
            if aa<-1e-12:continue
            aa=max(aa,0.0)
            H=-k*(b*math.log(b) if b>0 else 0.0)-(mm-k)*(aa*math.log(aa) if aa>0 else 0.0)
            if H<best:best=H
    return best
def evaluate(G):
    # filter box by Gd=0
    cond=np.all((BOX@G.T)%7==0,axis=1); Sbox=BOX[cond]
    D=[]
    for d in Sbox:
        wt=sum(1 for x in d if x!=0)
        # numeric residues 0,1,-1
        dd=tuple(int(1 if x==1 else (-1 if x==6 else 0)) for x in d)
        D.append((dd,u**wt,wt))
    Z=sum(w for d,w,a in D); Ea=sum(w*a for d,w,a in D)/Z; target=Ea*ln1u
    Pi=[]; Eneg=[]; Ephi=[]
    for i in range(n):
        groups=defaultdict(lambda: defaultdict(float))
        for d,w,a in D: groups[d[:i]][d[i]]+=w/Z
        Ei=neg=ph=0.0
        for pref,mp in groups.items():
            wp=sum(mp.values()); C=sum((v/wp)**2 for v in mp.values())
            Ei+=wp*C; neg+=wp*(-ln(C)); ph+=wp*phi(C)
        Pi.append(Ei); Eneg.append(neg); Ephi.append(ph)
    RJ=sum(-ln(v) for v in Pi)-target; R2=sum(Eneg)-target; Rphi=sum(Ephi)-target
    Cfull=sum((w/Z)**2 for d,w,a in D); Rfull=-ln(Cfull)-target
    return dict(R_J=RJ,R2=R2,R_phi=Rphi,R_full=Rfull,Ea=Ea,target=target,EC=Pi,Eneg=Eneg,Ephi=Ephi,D_size=len(D),Z=Z,Cfull=Cfull)
# blocks
A=[1,1,2,4,6,4]; B=[5,3,2,1,5,6]; S1=[4,2,1,4,3,0]; S2=[4,3,1,1,0,2]; L=[1,2,3]
def blockG(rows):
    G=np.zeros((len(rows),n),dtype=np.int64)
    for i,(r,off) in enumerate(rows): G[i,off:off+len(r)]=r
    return G
gKK=blockG([(A,0),(B,0),(A,6),(B,6)])
gSS=blockG([(S1,0),(S2,0),(S1,6),(S2,6)])
gKS=blockG([(A,0),(B,0),(S1,6),(S2,6)])
# n9 shear rows + line
R=[ [4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3] ]
gsh=np.zeros((4,n),dtype=np.int64); gsh[:3,:9]=R; gsh[3,9:]=L
# n9 shear Rphi best rows? from brief only values; skip
base={"K6+K6":gKK,"K*+K*":gSS,"K6+K*":gKS,"n9shear+line":gsh}
res={}
for nm,G in base.items():
    t=time.time(); h=hitting(G); r=evaluate(G); r["hitting"]=h; r["time"]=time.time()-t; res[nm]=r
    print(nm,"hitting",h,"R2 %.9f Rphi %.9f RJ %.9f Rfull %.9f Ea %.6f D %d time %.2f"%(r["R2"],r["R_phi"],r["R_J"],r["R_full"],r["Ea"],r["D_size"],r["time"]))
# random shears/twists of K6+K6: modify last6 of rows0,1; test hitting; evaluate up to 12 hits
rng=np.random.default_rng(20261225); trials=1500; hits=0; evals=[]; neg=[]
t0=time.time()
for t in range(trials):
    G=gKK.copy()
    # shear rows0,1 into second block, and rows2,3 into first? try random last6 of rows0,1
    G[0,6:]=(rng.integers(0,7,size=6)-0)
    G[1,6:]=rng.integers(0,7,size=6)
    if rank7(G)!=4: continue
    if not hitting(G): continue
    hits+=1
    if len(evals)>=12: continue
    r=evaluate(G); rec=dict(trial=t,G=G.tolist()); rec.update(r); evals.append(rec)
    if r["R2"]<=0 or r["R_phi"]<=0: neg.append(rec)
print("random twists trials",trials,"hits",hits,"evals",len(evals),"neg",len(neg),"time",time.time()-t0)
for r in sorted(evals,key=lambda z:z["R2"])[:5]:
    print("twist t",r["trial"],"R2 %.6f Rphi %.6f RJ %.6f Rfull %.6f Ea %.4f D %d"%(r["R2"],r["R_phi"],r["R_J"],r["R_full"],r["Ea"],r["D_size"]))
# triangular shear family K6 + line + line: rows0,1 K6 first6; row2 line block2; row3 line block3; arbitrary upper shears
gKLL=np.zeros((4,n),dtype=np.int64); gKLL[0,:6]=A; gKLL[1,:6]=B; gKLL[2,6:9]=L; gKLL[3,9:]=L
rng2=np.random.default_rng(20261226); sh_evals=[]; sh_hits=0
for t in range(160):
    G=gKLL.copy(); G[0,6:]=rng2.integers(0,7,size=6); G[1,6:]=rng2.integers(0,7,size=6); G[2,9:]=rng2.integers(0,7,size=3)
    if not hitting(G): continue
    sh_hits+=1; r=evaluate(G); rec=dict(trial=t,G=G.tolist()); rec.update(r); sh_evals.append(rec)
print("KLL shear hits",sh_hits,"evals",len(sh_evals),"min R2",min((r["R2"] for r in sh_evals),default=None),"min Rphi",min((r["R_phi"] for r in sh_evals),default=None),"neg",sum(1 for r in sh_evals if r["R2"]<=0 or r["R_phi"]<=0))
for r in sorted(sh_evals,key=lambda z:z["R2"])[:5]:
    print("KLL t",r["trial"],"R2 %.6f Rphi %.6f RJ %.6f Rfull %.6f Ea %.4f D %d"%(r["R2"],r["R_phi"],r["R_J"],r["R_full"],r["Ea"],r["D_size"]))
res["KLL_shear_survey"]={"n_evals":len(sh_evals),"min_R2":min((r["R2"] for r in sh_evals),default=None),"min_Rphi":min((r["R_phi"] for r in sh_evals),default=None),"samples":sh_evals[:20]}
out=dict(n=n,u1=u,theta=theta,box_size=3**n,base=res,random_twists=dict(trials=trials,hits=hits,evaluated=len(evals),negative=neg,minR2=min((r["R2"] for r in evals),default=None),minRphi=min((r["R_phi"] for r in evals),default=None),samples=evals),
         theory=dict(PG="PG(3,7) points=(7^4-1)/6=400; hitting iff every projective point coordinate values cover all three classes F7*/{+-1}; iff K cap {0,+-1,+-2}^12={0}; iff 18 affine hyperplanes l_i=+-3 cover K\\{0}.",
                     direct_sums="Block direct sums of hitting spaces are hitting; R2/Rphi additive. K6+K6 etc values validated. Since n6 factors positive and n9shear+line positive, direct sums positive.",
                     shears="Shears mix columns across blocks (n9 shear rows show last3 depending on all3 params; first6 depend only first2). Hitting must be checked over all2400 nonzero v; some shears preserve it; coupling changes D=Kperp cap box and trie, lowering R2/Rphi. n9 shear min R2 .006290758767 < direct sums .111998+; Pod S search established. No R2/Rphi<=0 known.",
                     mechanism="Shears change conditional collision distribution C_i: introduce prefixes with high C_i/deterministic tails and alter E[a]/target; R_J Jensen-before-log can go negative while R2=E[-lnC]-target and Rphi>=R2 stay positive. n9 shear best R2 has R_J=-.020823<0,R2=.006291>0,Rphi=.51643; Rphi-best .429683 has Rfull=-.047144 but R2=.26145."))
with open(OUT/"01_n12_hitting.json","w") as f:json.dump(out,f,indent=1)
