#!/usr/bin/env python3
"""Phase-63: tensor products n12 D153 with line n3, n6 Rphi-min, n9 C1;
validate factor rank/D/stats; additive n15/n18/n21/n24 records."""
import json,math,itertools
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); LN=math.log(1/u1)
def rref(B):
    M=np.array(B,dtype=int)%7; rows=M.shape[0]; r=0
    for c in range(M.shape[1]):
        pr=next((i for i in range(r,rows) if M[i,c]%7!=0),None)
        if pr is None: continue
        M[[r,pr]]=M[[pr,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=(M[r]*inv)%7
        for i in range(rows):
            if i!=r and M[i,c]%7: M[i]=(M[i]-M[i,c]*M[r])%7
        r+=1
        if r==rows: break
    return r
def hitting(K):
    n=K.shape[1]; d=len(K); pts=np.array(list(itertools.product(range(7),repeat=d)),dtype=np.int16); pts=pts[np.any(pts!=0,axis=1)]
    V=(pts@np.array(K,dtype=int))%7; return int(np.sum(~np.any((V==3)|(V==4),axis=1)))
def phi(C):
    if C>=1-1e-15: return 0.0
    if C<=1/7+1e-15: return math.log(7)
    best=1e9
    for m in range(2,8):
        if m*C<1-1e-12: continue
        for k in range(1,m):
            d2=(m*C-1)/(k*(m-k))
            if d2<-1e-12: continue
            d=math.sqrt(max(0,d2)); a=(1-k*d)/m; b=a+d
            if a<-1e-9 or b>1+1e-9: continue
            a=max(0,min(1,a)); b=max(0,min(1,b)); H=0
            if b>0: H-=k*b*math.log(b)
            if a>0: H-=(m-k)*a*math.log(a)
            if H<best: best=H
    return best
def factor(K):
    K=np.array(K,dtype=int)%7; n=K.shape[1]; Dbox=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int16)
    mask=np.all((Dbox@K.T)%7==0,axis=1); D=Dbox[mask]; wt=np.sum(D!=0,axis=1).astype(int); w=np.array([u1**x for x in wt]); Z=float(w.sum()); Z2=float(np.sum((u1*u1)**wt)); E=float(np.sum(wt*w))/Z; Cfull=Z2/(Z*Z); target=E*LN; R2=0; Rp=0; EC=[]
    for i in range(n):
        groups={}
        for dd,ww in zip(D,w):
            pref=tuple(int(x) for x in dd[:i]); arr=groups.get(pref)
            if arr is None: arr=np.zeros(7); groups[pref]=arr
            arr[int(dd[i])]+=ww
        er=0; erp=0; ec=0
        for pref,mass in groups.items():
            mm=float(mass.sum()); q=mass/mm; C=float(np.sum(q*q)); p=mm/Z; er-=p*math.log(C); erp+=p*phi(round(C,15)); ec+=p*C
        R2+=er; Rp+=erp; EC.append(ec)
    return {"K":K.tolist(),"n":n,"rank":int(rref(K)),"D":len(D),"hitting_bad":hitting(K),"R2":R2-target,"R_phi":Rp-target,"R_J":sum(-math.log(x) for x in EC)-target,"R_full":-math.log(Cfull)-target,"E":E,"C_full":Cfull,"target":target,"Z":Z}
D153=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
L=[[1,2,3]]; K6=[[0,0,0,1,2,3],[3,1,2,0,0,1]]
C1=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
F={"D153":factor(D153),"L":factor(L),"K6min":factor(K6),"C1":factor(C1)}
for k,v in F.items(): print(k,"rank",v["rank"],"D",v["D"],"hitbad",v["hitting_bad"],"Rphi",v["R_phi"],"R2",v["R2"],"RJ",v["R_J"],"Rfull",v["R_full"],flush=True)
def prod(keys):
    bs=[np.array(F[k]["K"],dtype=int) for k in keys]; n=sum(b.shape[1] for b in bs); rows=[]; off=0
    for b in bs:
        d,l=b.shape
        for i in range(d):
            row=[0]*n; row[off:off+l]=list(b[i]); rows.append(row)
        off+=l
    K=np.array(rows,dtype=int)%7
    def add(field): return float(sum(F[k][field] for k in keys))
    return {"keys":keys,"K":K.tolist(),"n":n,"rank":int(sum(F[k]["rank"] for k in keys)),"D":int(np.prod([F[k]["D"] for k in keys])),"R2":add("R2"),"R_phi":add("R_phi"),"R_J":add("R_J"),"R_full":add("R_full"),"hitting_product_theory":True}
out={"factors":F,"products":{},"note":"factor stats exact D-trie; products additive theorem and rank/D multiplicative; product hitting follows from factors hitting (block form). No full D-trie for n18/n21/n24 (D up to23409); rank/hitting theorem + D product."}
specs={"n15_D153xL":["D153","L"],"n18_D153xK6min":["D153","K6min"],"n21_D153xC1":["D153","C1"],
       "n24_D153xD153":["D153","D153"],"n24_n15xC1":["D153","L","C1"],"n24_D153xK6minxK6min":["D153","K6min","K6min"],"n24_K6min^4":["K6min","K6min","K6min","K6min"]}
for name,keys in specs.items():
    r=prod(keys); r["label"]=name; out["products"][name]=r; print(name,"n",r["n"],"rank",r["rank"],"D",r["D"],"Rphi",r["R_phi"],"R2",r["R2"],"RJ",r["R_J"],"Rfull",r["R_full"],flush=True)
out["n24_best"]=min([v for k,v in out["products"].items() if v["n"]==24],key=lambda r:r["R_phi"])
out["n24_best_label"]=[k for k,v in out["products"].items() if v["n"]==24 and v["R_phi"]==out["n24_best"]["R_phi"]][0]
out["old_records"]={"n15":0.721743971163,"n18":0.859365582298,"n21":0.998936099358,"n21_shear":1.011856245252,"n9":0.429682791149}
with open(OUT/"products.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
