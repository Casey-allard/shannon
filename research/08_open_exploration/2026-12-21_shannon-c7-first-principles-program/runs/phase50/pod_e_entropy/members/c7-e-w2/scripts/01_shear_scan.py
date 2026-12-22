"""Phase50: all343 rank-1 n12 shears K12=(K9 rows | phi_i)+row(0|L), phi_i=(s_i,0,0), from five n9 bases; Rphi/R2 search."""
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
t0=time.time()
# D9 signed offsets, weights and syndromes
D9=[]; W9=[]; WT9=[]
for d in itertools.product((-1,0,1),repeat=9):
    wt=sum(1 for x in d if x!=0); D9.append(d); W9.append(u**wt); WT9.append(wt)
D9=np.array(D9,dtype=np.int16); W9=np.array(W9); WT9=np.array(WT9)
V=(1,1,6); nV=tuple((-x)%7 for x in V)
def stats_D(ds,wt):
    w=np.array([u**int(x) for x in wt]); z=w.sum(); q=w/z
    E=float((q*wt).sum()); target=E*ln(1/u); Cfull=float((q*q).sum()); Rfull=-ln(Cfull)-target
    leaves=[(tuple(int(x) for x in ds[i]),float(w[i]),int(wt[i])) for i in range(len(ds))]
    EC=[0.0]*12; Elog=[0.0]*12; Ephi=[0.0]*12
    def rec(i,idxs,prob):
        if i==12: return
        groups={}
        for j in idxs: groups.setdefault(leaves[j][0][i],[]).append(j)
        ws={a:sum(leaves[j][1] for j in ids) for a,ids in groups.items()}; tot=sum(ws.values())
        if tot<=0: return
        Cc=sum((x/tot)**2 for x in ws.values()); EC[i]+=prob*Cc; Elog[i]+=prob*(-ln(Cc)); Ephi[i]+=prob*phi(Cc)
        if i<11:
            for a,ids in groups.items():
                x=ws[a]
                if x>0: rec(i+1,ids,prob*x/tot)
    rec(0,list(range(len(leaves))),1.0)
    return {"D":len(ds),"E_a":E,"C_full":Cfull,"target":target,"R2":float(sum(Elog)-target),"R_phi":float(sum(Ephi)-target),"R_J":float(-sum(ln(x) for x in EC)-target),"R_full":Rfull}
bases={
 "n9bestR2":[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],
 "n9bestRphi":[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],
 "n9orbit6split":[[1,1,2,4,6,4,0,0,0],[5,3,2,1,5,6,0,0,0],[0,0,0,0,0,0,1,2,3]],
 "n9orbit5split":[[0,2,3,1,1,0,0,0,0],[1,5,3,2,0,2,0,0,0],[0,0,0,0,0,0,1,2,3]],
 "n9bestgap":[[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]],
}
out={"u1":u,"theta":theta,"bases":{},"summary":{}}
global_best={k:(1e9,None,None,None) for k in ["R2","R_phi","R_J","R_full"]}
allrows=[]
for bname,K9 in bases.items():
    K9=np.array(K9,dtype=np.int16)
    syn=(D9.astype(np.int32)@K9.T.astype(np.int32))%7; by={}
    for idx,row in enumerate(syn): by.setdefault(tuple(int(x) for x in row),[]).append(idx)
    idx0=np.array(by.get((0,0,0),[]),dtype=int)
    rows=[]; best={k:(1e9,None,None) for k in ["R2","R_phi","R_J","R_full"]}
    Dsizes=[]
    for s in itertools.product(range(7),repeat=3):
        neg=tuple((-x)%7 for x in s); dneg=np.array(by.get(neg,[]),dtype=int); dpos=np.array(by.get(s,[]),dtype=int)
        ds=np.vstack([np.hstack([D9[idx0],np.zeros((len(idx0),3),dtype=np.int16)]),np.hstack([D9[dneg],np.tile(np.array(V,dtype=np.int16),(len(dneg),1))]),np.hstack([D9[dpos],np.tile(np.array(nV,dtype=np.int16),(len(dpos),1))])])
        wt=np.sum(ds!=0,axis=1); st=stats_D(ds,wt); Dsizes.append(len(ds))
        rec={"s":list(s),"D":len(ds),**{k:st[k] for k in ("R2","R_phi","R_J","R_full","E_a","C_full","target")}}
        rows.append(rec)
        for k in best:
            if st[k]<best[k][0]: best[k]=(st[k],list(s),st)
        for k in global_best:
            if st[k]<global_best[k][0]: global_best[k]=(st[k],bname,list(s),st)
    out["bases"][bname]={"best":{k:{"value":best[k][0],"s":best[k][1],"D":best[k][2]["D"],"R2":best[k][2]["R2"],"R_phi":best[k][2]["R_phi"],"R_J":best[k][2]["R_J"],"R_full":best[k][2]["R_full"]} for k in best},"D_range":[min(Dsizes),max(Dsizes)],"n_shears":len(rows),"rows":rows}
    allrows += [dict(base=bname,**r) for r in rows]
    bb=best["R_phi"]; print("BASE",bname,"D",min(Dsizes),max(Dsizes),"minR2",best["R2"][0],"s",best["R2"][1],"minRphi",bb[0],"s",bb[1],"time",time.time()-t0,flush=True)
# Order variants (all66 swaps) for best Rphi shear of each base; also best R2 shear if different
def eval_order(ds,wt,order):
    # coordinate permutation: new coord j = old order[j]; D_new dnew[j]=dold[order[j]]
    ds2=ds[:,order]; return stats_D(ds2,wt)
order_results={}
for bname in bases:
    K9=np.array(bases[bname],dtype=np.int16); syn=(D9.astype(np.int32)@K9.T.astype(np.int32))%7; by={}
    for idx,row in enumerate(syn): by.setdefault(tuple(int(x) for x in row),[]).append(idx)
    idx0=np.array(by.get((0,0,0),[]),dtype=int)
    # reconstruct D for best Rphi s
    s=tuple(out["bases"][bname]["best"]["R_phi"]["s"]); neg=tuple((-x)%7 for x in s); dneg=np.array(by.get(neg,[]),dtype=int); dpos=np.array(by.get(s,[]),dtype=int)
    ds=np.vstack([np.hstack([D9[idx0],np.zeros((len(idx0),3),dtype=np.int16)]),np.hstack([D9[dneg],np.tile(np.array(V,dtype=np.int16),(len(dneg),1))]),np.hstack([D9[dpos],np.tile(np.array(nV,dtype=np.int16),(len(dpos),1))])]); wt=np.sum(ds!=0,axis=1)
    ident=list(range(12)); st=eval_order(ds,wt,ident); bR2=(st["R2"],ident,st); bRp=(st["R_phi"],ident,st)
    for i in range(12):
        for j in range(i+1,12):
            o=ident[:]; o[i],o[j]=o[j],o[i]; s2=eval_order(ds,wt,o)
            if s2["R2"]<bR2[0]: bR2=(s2["R2"],o,s2)
            if s2["R_phi"]<bRp[0]: bRp=(s2["R_phi"],o,s2)
    order_results[bname]={"best_shear_s":s,"best_swap_R2":{"R2":bR2[0],"order":bR2[1],"R_phi":bR2[2]["R_phi"],"D":bR2[2]["D"],"R_J":bR2[2]["R_J"],"R_full":bR2[2]["R_full"]},"best_swap_Rphi":{"R_phi":bRp[0],"order":bRp[1],"R2":bRp[2]["R2"],"D":bRp[2]["D"],"R_J":bRp[2]["R_J"],"R_full":bRp[2]["R_full"]}}
    print("ORDER",bname,"swap R2",bR2[0],bR2[1],"swap Rphi",bRp[0],bRp[1],"time",time.time()-t0,flush=True)
out["order_swaps"]=order_results
out["summary"]={"n_bases":len(bases),"n_shears_total":len(allrows),"min_R2":{"value":global_best["R2"][0],"base":global_best["R2"][1],"s":global_best["R2"][2]},"min_Rphi":{"value":global_best["R_phi"][0],"base":global_best["R_phi"][1],"s":global_best["R_phi"][2]},"min_RJ":{"value":global_best["R_J"][0],"base":global_best["R_J"][1],"s":global_best["R_J"][2]},"min_Rfull":{"value":global_best["R_full"][0],"base":global_best["R_full"][1],"s":global_best["R_full"][2]},"below_n9_Rphi":any(r["R_phi"]<0.429682791149131-1e-12 for r in allrows),"improve_n12_Rphi_best":any(r["R_phi"]<0.5692533082091198-1e-12 for r in allrows),"any_Rphi_le_0":any(r["R_phi"]<=0 for r in allrows),"elapsed":time.time()-t0}
# order best generalization
out["order_summary"]={"best_Rphi_over_orders":min([v["best_swap_Rphi"] for v in order_results.values()],key=lambda z:z["R_phi"]),"best_R2_over_orders":min([v["best_swap_R2"] for v in order_results.values()],key=lambda z:z["R2"])}
(OUT/"01_shear_scan.json").write_text(json.dumps(out,indent=2))
print("SUMMARY",out["summary"],"ORDER",out["order_summary"],flush=True)
