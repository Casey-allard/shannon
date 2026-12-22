"""Phase53 probe: build Base2 K18 from Phase52 s(0,0,0,0,2), verify; construct n21 shear s=0 and one generic; time eval."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
phi_cache={}
def phi(C):
    if C<=1/7+1e-14: return ln(7)
    if C>=1-1e-14: return 0.0
    key=round(C,12)
    if key in phi_cache: return phi_cache[key]
    best=float('inf')
    for m in range(2,8):
        if m*C<1-1e-12: continue
        for k in range(1,m):
            d2=(m*C-1)/(k*(m-k))
            if d2<-1e-12: continue
            d=math.sqrt(max(0,d2)); a=(1-k*d)/m; b=a+d
            if a<-1e-12 or b>1+1e-12: continue
            a=max(a,0); b=min(b,1); H=0
            if b>0: H-=k*b*ln(b)
            if a>0: H-=(m-k)*a*ln(a)
            if H<best: best=H
    phi_cache[key]=best; return best
def stats_D(ds,wt,n):
    w=np.array([u**int(x) for x in wt]); z=w.sum(); q=w/z
    E=float((q*wt).sum()); target=E*ln(1/u); Cfull=float((q*q).sum()); Rfull=-ln(Cfull)-target
    leaves=[(tuple(int(x) for x in ds[i]),float(w[i]),int(wt[i])) for i in range(len(ds))]
    EC=[0.0]*n; Elog=[0.0]*n; Ephi=[0.0]*n
    def rec(i,idxs,prob):
        if i==n: return
        groups={}
        for j in idxs: groups.setdefault(leaves[j][0][i],[]).append(j)
        ws={a:sum(leaves[j][1] for j in ids) for a,ids in groups.items()}; tot=sum(ws.values())
        if tot<=0: return
        Cc=sum((x/tot)**2 for x in ws.values()); EC[i]+=prob*Cc; Elog[i]+=prob*(-ln(Cc)); Ephi[i]+=prob*phi(Cc)
        if i<n-1:
            for a,ids in groups.items():
                x=ws[a]
                if x>0: rec(i+1,ids,prob*x/tot)
    rec(0,list(range(len(leaves))),1.0)
    return {"D":len(ds),"E_a":E,"C_full":Cfull,"target":target,"R2":float(sum(Elog)-target),"R_phi":float(sum(Ephi)-target),"R_J":float(-sum(ln(x) for x in EC)-target),"R_full":Rfull}
t0=time.time()
K15=[[6,4,4,0,0,3,1,4,0,2,0,6,0,0,0],[6,6,1,0,0,0,2,4,4,2,0,3,0,0,0],[0,0,0,0,0,1,0,0,3,0,0,2,0,0,0],[2,2,4,6,2,2,1,2,4,0,3,6,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
V=(1,1,6); nV=(6,6,1); w=(5,5,2)
# Base2 K18 rows from t=(0,0,0,0,2)
t=[0,0,0,0,2]
K18=[]
for i in range(5):
    K18.append(K15[i]+[(t[i]*w[0])%7,(t[i]*w[1])%7,(t[i]*w[2])%7])
K18.append([0]*15+[1,2,3])
print("K18 rows",K18,flush=True)
# cube15 syndrome groups K15
N=3**15; digits=np.empty((N,15),dtype=np.int8); tmp=np.arange(N,dtype=np.int64)
for k in range(15): digits[:,k]=(tmp%3)-1; tmp//=3
K15a=np.array(K15,dtype=np.int16); code=np.zeros(N,dtype=np.int32)
for tI in range(5): code=code*7+((digits.astype(np.int32)@K15a[tI].astype(np.int32))%7)
order=np.argsort(code,kind='stable'); SD=digits[order]; CS=code[order]; del digits,order,code
counts=np.bincount(CS,minlength=16807); starts=np.zeros(16808,dtype=np.int64); starts[1:]=np.cumsum(counts); WT=np.sum(SD!=0,axis=1).astype(np.int8)
print("cube15 built",time.time()-t0,"zero",counts[0],flush=True)
def enc5(s): return ((((s[0]*7+s[1])*7+s[2])*7+s[3])*7+s[4])
def getX15(tcode): return SD[starts[tcode]:starts[tcode+1]], WT[starts[tcode]:starts[tcode+1]]
# Build X18(t) for t=(t0..t4,t5): iterate d3=(a,b,c) cube3 with L.d3=t5; K18 rows K15|Phi; Phi rows base t_i*w; condition K15 d15 = t_first5 - Phi d3
def getX18(t6):
    t5=t6[5]; parts_d=[]; parts_w=[]
    for d3 in itertools.product((-1,0,1),repeat=3):
        if sum([1,2,3][k]*d3[k] for k in range(3))%7!=t5: continue
        need=[]
        for i in range(5):
            phi_dot=(t[i]*(w[0]*d3[0]+w[1]*d3[1]+w[2]*d3[2]))%7
            need.append((t6[i]-phi_dot)%7)
        tc=enc5(need); idxs=slice(starts[tc],starts[tc+1])
        arr=SD[idxs]; ww=WT[idxs]
        if len(arr)==0: continue
        d=np.hstack([arr,np.tile(np.array(d3,dtype=np.int8),(len(arr),1))]); parts_d.append(d); parts_w.append(ww+sum(1 for x in d3 if x!=0))
    if not parts_d: return np.zeros((0,18),dtype=np.int8),np.zeros(0,dtype=np.int8)
    return np.vstack(parts_d),np.concatenate(parts_w)
def enc6(s): return (((((s[0]*7+s[1])*7+s[2])*7+s[3])*7+s[4])*7+s[5])
def enc6_tuple(tup): return (((((tup[0]*7+tup[1])*7+tup[2])*7+tup[3])*7+tup[4])*7+tup[5])
# D18 kernel = X18(0)
X0d,X0w=getX18((0,0,0,0,0,0)); print("X18(0) size",len(X0d),"time",time.time()-t0,flush=True)
st18=stats_D(X0d,X0w,18); print("K18 verify D",len(X0d),"R2",st18["R2"],"Rphi",st18["R_phi"],"time",time.time()-t0,flush=True)
# s=0 n21 product: D=X0d×0 + X0d×V + X0d×nV
def build_D21(s):
    parts_d=[]; parts_w=[]
    # d3=0 with X0 kernel
    d0=np.hstack([X0d,np.zeros((len(X0d),3),dtype=np.int8)]); parts_d.append(d0); parts_w.append(X0w)
    # d3=V requires X18(-s); d3=nV requires X18(s)
    neg=tuple((-x)%7 for x in s); nVt=tuple((-x)%7 for x in V)
    # for d3=V=(1,1,6): condition K18d=-s
    d1,w1=getX18(neg)
    if len(d1): parts_d.append(np.hstack([d1,np.tile(np.array(V,dtype=np.int8),(len(d1),1))])); parts_w.append(w1+3)
    d2,w2=getX18(s)
    if len(d2): parts_d.append(np.hstack([d2,np.tile(np.array(nV,dtype=np.int8),(len(d2),1))])); parts_w.append(w2+3)
    return np.vstack(parts_d),np.concatenate(parts_w)
for s in [(0,0,0,0,0,0),(0,0,0,0,0,1),(0,0,0,0,1,0)]:
    t1=time.time(); ds,wt=build_D21(s); st=stats_D(ds,wt,21); print("n21 s",s,"D",len(ds),"R2",st["R2"],"Rphi",st["R_phi"],"evaltime",time.time()-t1,"total",time.time()-t0,flush=True)
