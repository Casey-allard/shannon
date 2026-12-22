"""Phase52: full 16807 F7^5 effective shear scan extending n15 D141⊕line to n18; exact D-trie Rphi/R2 (symmetry s~-s + multiprocessing)."""
import itertools,json,math,time,os,multiprocessing as mp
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
    # ds list tuples length n; wt ints; weights recomputed u^wt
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
    return {"D_len15":len(ds),"E_a":E,"C_full":Cfull,"target":target,"R2":float(sum(Elog)-target),"R_phi":float(sum(Ephi)-target),"R_J":float(-sum(ln(x) for x in EC)-target),"R_full":Rfull}
K15=[[6,4,4,0,0,3,1,4,0,2,0,6,0,0,0],[6,6,1,0,0,0,2,4,4,2,0,3,0,0,0],[0,0,0,0,0,1,0,0,3,0,0,2,0,0,0],[2,2,4,6,2,2,1,2,4,0,3,6,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
K15a=np.array(K15,dtype=np.int16)
N=3**15
print("building cube15",N,flush=True); tbuild=time.time()
digits=np.empty((N,15),dtype=np.int8); tmp=np.arange(N,dtype=np.int64)
for k in range(15):
    digits[:,k]=(tmp%3)-1; tmp//=3
code=np.zeros(N,dtype=np.int32)
for t in range(5):
    sy=(digits.astype(np.int32)@K15a[t].astype(np.int32))%7
    code=code*7+sy.astype(np.int32)
order=np.argsort(code,kind='stable'); sorted_digits=digits[order]; code_sorted=code[order]
del digits,order,code; # keep sorted_digits
counts=np.bincount(code_sorted,minlength=16807).astype(np.int64); starts=np.zeros(16808,dtype=np.int64); starts[1:]=np.cumsum(counts)
print("cube15 grouped",len(code_sorted),"groups",len(counts),"zero count",int(counts[0]),"build_s",time.time()-tbuild,flush=True)
wt15=np.sum(sorted_digits!=0,axis=1).astype(np.int8)
# precompute group slices arrays (views) for s code
# eval worker uses globals inherited by fork
WT=wt15; SD=sorted_digits; START=starts; CNT=counts; V=(1,1,6); nV=(6,6,1)
def decode(sidx):
    s0=sidx//2401; s1=(sidx//343)%7; s2=(sidx//49)%7; s3=(sidx//7)%7; s4=sidx%7; return (s0,s1,s2,s3,s4)
def encode(s): return ((((s[0]*7+s[1])*7+s[2])*7+s[3])*7+s[4])
def eval_s(sidx):
    s=decode(sidx); neg=tuple((-x)%7 for x in s); idx=encode(s); nidx=encode(neg)
    # parts: X0 with d3=0 (wt15), X_s with d3=-V? condition Kd=-s for d3=V; use group code neg for d3=V, code s for d3=-V (symmetry)
    parts_d=[]; parts_w=[]
    for gidx,d3 in [(0,(0,0,0)),(nidx,V),(idx,nV)]:
        a=START[gidx]; b=START[gidx+1]
        if b>a:
            d=np.empty((b-a,18),dtype=np.int8); d[:,:15]=SD[a:b]; d[:,15:]=d3
            parts_d.append(d); parts_w.append(WT[a:b]+sum(1 for x in d3 if x!=0))
    ds=np.vstack(parts_d); wt=np.concatenate(parts_w)
    st=stats_D(ds.tolist(),wt.tolist(),15)
    st["s"]=list(s); st["D"]=len(ds); return st
# quick benchmark 3 evals
t0=time.time(); test=[eval_s(x) for x in [0,1,2]]; print("bench",time.time()-t0,[(z["D"],z["R2"],z["R_phi"]) for z in test],flush=True)
# canonical representatives under s~-s
idxs=[0]
for i in range(1,16807):
    s=decode(i); neg=tuple((-x)%7 for x in s)
    if i<encode(neg): idxs.append(i) if False else None
# simpler: canonical if i <= negcode
idxs=[0]+[i for i in range(1,16807) if i <= encode(tuple((-x)%7 for x in decode(i)))]
print("canonical reps",len(idxs),flush=True)
def worker(i): return eval_s(i)
tstart=time.time(); results=[]
ctx=mp.get_context('fork')
with ctx.Pool(processes=6) as pool:
    for k,res in enumerate(pool.imap_unordered(worker,idxs,chunksize=20)):
        results.append(res)
        if k and k%1000==0: print("done",k,"time",time.time()-tstart,flush=True)
print("scan done",len(results),"time",time.time()-tstart,"total",time.time()-tbuild,flush=True)
# summarize canonical and mirror full16807
bestR2=min(results,key=lambda z:z["R2"]); bestP=min(results,key=lambda z:z["R_phi"]); bestRJ=min(results,key=lambda z:z["R_J"]); bestRf=min(results,key=lambda z:z["R_full"])
s0=next(z for z in results if z["s"]==[0,0,0,0,0])
out={"construction":"K15 rows from Phase51 n15 record⊕line; K18 rows=(K15_i|φ_i)i1..5 +(0|L), L=(1,2,3), V=(1,1,6), w=3^-1 V=(5,5,2), φ_i=s_i w, s∈F7^5 (16807 effective); D18=X0×0 ∪ X_s×(-V) ∪ X_-s×V; D=|X0|+|X_s|+|X_-s|; last3 coordinates deterministic => levels16-18 C=1 phi0; stats n=15 with wt_full including +3 for nonzero syndrome groups","canonical_reps":len(idxs),"full_shears_by_symmetry":16807,"symmetry":"s~-s gives identical Rphi/R2/D (last3 V<->-V relabel)","s0":{"D":s0["D"],"R2":s0["R2"],"R_phi":s0["R_phi"],"R_J":s0["R_J"],"R_full":s0["R_full"],"E_a":s0["E_a"],"C_full":s0["C_full"]},"summary":{"min_R2":{"value":bestR2["R2"],"s":bestR2["s"],"D":bestR2["D"],"R_phi":bestR2["R_phi"]},"min_Rphi":{"value":bestP["R_phi"],"s":bestP["s"],"D":bestP["D"],"R2":bestP["R2"],"R_J":bestP["R_J"],"R_full":bestP["R_full"]},"min_RJ":{"value":bestRJ["R_J"],"s":bestRJ["s"]},"min_Rfull":{"value":bestRf["R_full"],"s":bestRf["s"]},"any_R2_le_0":any(z["R2"]<=0 for z in results),"any_Rphi_le_0":any(z["R_phi"]<=0 for z in results),"below_n18_Rphi":bestP["R_phi"]<0.859365582298-1e-12,"below_n9_Rphi":bestP["R_phi"]<0.429682791149131-1e-12,"D_range":[min(z["D"] for z in results),max(z["D"] for z in results)],"scan_seconds":time.time()-tstart,"build_seconds":time.time()-tbuild,"elapsed":time.time()-tbuild},"results":[{k:z[k] for k in ("s","D","R2","R_phi","R_J","R_full")} for z in results]}
(OUT/"01_full_shear_scan.json").write_text(json.dumps(out,indent=2))
print("SUMMARY",{k:v for k,v in out["summary"].items() if k!="D_range"},"D_range",out["summary"]["D_range"],flush=True)
