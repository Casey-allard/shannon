"""Corrected Phase51: valid n15 shears (343 with s4=0 plus product) and valid n18 triangular twists."""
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
def kernel(rows):
    n=len(rows[0]); out=[]
    for d in itertools.product((-1,0,1),repeat=n):
        if all(sum(rows[t][i]*d[i] for i in range(n))%7==0 for t in range(len(rows))):
            wt=sum(1 for x in d if x!=0); out.append((d,wt,u**wt))
    return out
t0=time.time()
K12base=[[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]]
order12=[0,1,8,4,5,2,3,6,7,9,10,11]; K12=[[row[j] for j in order12] for row in K12base]
K9C1=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
D12=kernel(K12); D9=kernel(K9C1); Dline=kernel([[1,2,3]])
print("D12",len(D12),"D9",len(D9),"Dline",len(Dline),"build",time.time()-t0,flush=True)
out={"n15":{},"n18":{}}
# product n15
def prodD(A,B): return [(a[0]+b[0],a[1]+b[1],u**a[1]*u**b[1]) for a in A for b in B]
D15prod=prodD(D12,Dline); ds=np.array([x[0] for x in D15prod],dtype=np.int16); wt=np.array([x[1] for x in D15prod]); st=stats_D(ds,wt,15)
print("n15 product",st["D"],st["R2"],st["R_phi"],flush=True); out["n15"]["product_new_record"]=st
# all cube12 syndromes for K12
c12=[]; wt12=[]
for d in itertools.product((-1,0,1),repeat=12):
    c12.append(d); wt12.append(sum(1 for x in d if x!=0))
c12=np.array(c12,dtype=np.int16); wt12=np.array(wt12); W12=np.array([u**int(x) for x in wt12])
K12a=np.array(K12,dtype=np.int16); syn=(c12.astype(np.int32)@K12a.T.astype(np.int32))%7; by={}
for idx,row in enumerate(syn): by.setdefault(tuple(int(x) for x in row),[]).append(idx)
print("cube12 syndromes",len(by),"time",time.time()-t0,flush=True)
V=(1,1,6); nV=(6,6,1)
rows15=[]; best15={k:(1e9,None,None) for k in ["R2","R_phi","R_J","R_full"]}; Dset=set()
# scan 343 shears s=(s0,s1,s2,0) -> effective parameters in F7^4 with last0; also all s4=0 only
for s0,s1,s2 in itertools.product(range(7),repeat=3):
    s=(s0,s1,s2,0); neg=tuple((-x)%7 for x in s)
    parts=[]
    for key,d3 in [((0,0,0,0),(0,0,0)),(neg,V),(s,nV)]:
        idxs=by.get(key,[])
        if not idxs: continue
        ds9=c12[idxs]; ww=W12[idxs]; wtt=wt12[idxs]
        ds=np.hstack([ds9,np.tile(np.array(d3,dtype=np.int16),(len(idxs),1))]); parts.append((ds,wtt+sum(1 for x in d3 if x!=0),ww))
    ds=np.vstack([p[0] for p in parts]); wt=np.concatenate([p[1] for p in parts]); Dset.add(len(ds))
    st=stats_D(ds,wt,15); rec={"s":list(s),"D":len(ds),**{k:st[k] for k in ("R2","R_phi","R_J","R_full")}}; rows15.append(rec)
    for k in best15:
        if st[k]<best15[k][0]: best15[k]=(st[k],list(s),st)
print("n15 343 shears done D",min(Dset),max(Dset),"bestRphi",best15["R_phi"][:2],"bestR2",best15["R2"][:2],"time",time.time()-t0,flush=True)
out["n15"]["shears_343_s4zero"]={"count":len(rows15),"D_range":[min(Dset),max(Dset)],"best":{k:{"value":best15[k][0],"s":best15[k][1],"D":best15[k][2]["D"],"R2":best15[k][2]["R2"],"R_phi":best15[k][2]["R_phi"],"R_J":best15[k][2]["R_J"],"R_full":best15[k][2]["R_full"]} for k in best15},"rows":rows15}
# n18 valid triangular twists: rows (K9C1_i | M_i) i=1..3 plus (0|K9C1 rows); D: dB in D9, dA in cube9 all with K9 dA = -M dB
c9=[]; wt9=[]
for d in itertools.product((-1,0,1),repeat=9):
    c9.append(d); wt9.append(sum(1 for x in d if x!=0))
c9=np.array(c9,dtype=np.int16); wt9=np.array(wt9); W9=np.array([u**int(x) for x in wt9]); K9a=np.array(K9C1,dtype=np.int16)
syn9=(c9.astype(np.int32)@K9a.T.astype(np.int32))%7; by9={}
for idx,row in enumerate(syn9): by9.setdefault(tuple(int(x) for x in row),[]).append(idx)
D9idx=[next(i for i,d in enumerate(c9) if tuple(d)==dd) for dd,_,_ in D9]  # indices in c9 corresponding to D9 kernel
print("cube9 syndromes",len(by9),"D9idx",len(D9idx),"time",time.time()-t0,flush=True)
rng=np.random.default_rng(5151)
def eval_twist(M):
    Md=(c9[D9idx].astype(np.int32)@M.T.astype(np.int32))%7  # lenD9 x3
    parts=[]
    for jj,di in enumerate(D9idx):
        key=tuple((-int(x))%7 for x in Md[jj])
        idxs=by9.get(key,[])
        if idxs:
            ds=np.hstack([c9[idxs],np.tile(c9[di],(len(idxs),1))]); parts.append((ds,wt9[idxs]+wt9[di],W9[idxs]*W9[di]))
    if not parts: return None
    ds=np.vstack([p[0] for p in parts]); wt=np.concatenate([p[1] for p in parts]); return stats_D(ds,wt,18)
best18={k:(1e9,None,None) for k in ["R2","R_phi","R_J","R_full"]}; tw=[]; t1=time.time()
for it in range(60):
    M=rng.integers(0,7,size=(3,9)); st=eval_twist(M)
    if st is None: continue
    rec={"it":it,"M":M.tolist(),"D":st["D"],**{k:st[k] for k in ("R2","R_phi","R_J","R_full")}}; tw.append(rec)
    for k in best18:
        if st[k]<best18[k][0]: best18[k]=(st[k],it,M.tolist())
print("n18 twists",len(tw),"D range",min(r["D"] for r in tw),max(r["D"] for r in tw),"bestRphi",best18["R_phi"][:2],"bestR2",best18["R2"][:2],"time",time.time()-t1,flush=True)
out["n18"]["valid_twists_C1_C1"]={"count":len(tw),"D_range":[min(r["D"] for r in tw),max(r["D"] for r in tw)],"best":{k:{"value":best18[k][0],"it":best18[k][1],"M":best18[k][2]} for k in best18},"rows":tw}
out["summary"]={"n15_product_Rphi":st["R_phi"],"n15_product_R2":st["R2"],"n15_product_D":st["D"],"n15_best_shear_Rphi":best15["R_phi"][:2],"n15_best_shear_R2":best15["R2"][:2],"n18_best_twist_Rphi":best18["R_phi"][:2],"n18_best_twist_R2":best18["R2"][:2],"improved_n15_record":st["R_phi"]<0.72638980658-1e-12,"improved_n18_record":best18["R_phi"][0]<0.859365582298-1e-12,"below_n9_Rphi":any(r["R_phi"]<0.429682791149131-1e-12 for r in rows15+tw),"any_Rphi_le_0":any(r["R_phi"]<=0 for r in rows15+tw),"elapsed":time.time()-t0}
(OUT/"02_fixed_scan.json").write_text(json.dumps(out,indent=2))
print("SUMMARY",out["summary"],flush=True)
