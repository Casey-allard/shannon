"""Phase63: independent construction/verification of n15/n18/n21/n24 tensor products from newest n12 D153 record."""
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
def rref_rank(rows):
    R=[[int(x)%7 for x in r] for r in rows]; m=len(R); n=len(R[0]); r=0
    for c in range(n):
        pr=next((i for i in range(r,m) if R[i][c]%7),None)
        if pr is None: continue
        R[r],R[pr]=R[pr],R[r]; iv=pow(int(R[r][c]),-1,7); R[r]=[(x*iv)%7 for x in R[r]]
        for i in range(m):
            if i!=r and R[i][c]%7:
                f=R[i][c]%7; R[i]=[(R[i][j]-f*R[r][j])%7 for j in range(n)]
        r+=1
    return r
def kernel(rows):
    n=len(rows[0]); out=[]
    for d in itertools.product((-1,0,1),repeat=n):
        if all(sum(rows[t][i]*d[i] for i in range(n))%7==0 for t in range(len(rows))):
            wt=sum(1 for x in d if x!=0); out.append((d,wt,u**wt))
    return out
def stats(D,n):
    leaves=[(d,w,wt) for d,wt,w in D]
    w=np.array([x[1] for x in leaves]); z=w.sum(); q=w/z
    E=float((q*np.array([x[2] for x in leaves])).sum()); target=E*ln(1/u); Cfull=float((q*q).sum()); Rfull=-ln(Cfull)-target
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
    return {"D":len(leaves),"E_a":E,"C_full":Cfull,"target":target,"R2":float(sum(Elog)-target),"R_phi":float(sum(Ephi)-target),"R_J":float(-sum(ln(x) for x in EC)-target),"R_full":Rfull}
t0=time.time()
# components
K12=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
Kline=[[1,2,3]]; K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]]; K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
comps={"K12new":{"rows":K12,"n":12,"D":kernel(K12)},"line":{"rows":Kline,"n":3,"D":kernel(Kline)},"K6_Rphimin":{"rows":K6,"n":6,"D":kernel(K6)},"K9_C1":{"rows":K9,"n":9,"D":kernel(K9)}}
compstats={}
for nm,c in comps.items():
    st=stats(c["D"],c["n"]); compstats[nm]=st; print("component",nm,"D",st["D"],"R2",st["R2"],"Rphi",st["R_phi"],"RJ",st["R_J"],"Rfull",st["R_full"],"time",time.time()-t0,flush=True)
def direct_sum(blocks):
    n=sum(len(r[0]) for r in blocks); rows=[]; off=0
    for B in blocks:
        for row in B: rows.append([0]*off+list(row)+[0]*(n-off-len(row)))
        off+=len(B[0])
    return rows
def prodD(names):
    Ds=[comps[nm]["D"] for nm in names]
    out=[((),0,1.0)]
    for D in Ds:
        new=[]
        for d0,w0,t0_ in out:
            for d1,w1,t1 in D: new.append((d0+d1,w0+w1,t0_*t1))
        out=new
    return out,sum(comps[nm]["n"] for nm in names)
products={"n15":["K12new","line"],"n18":["K12new","K6_Rphimin"],"n21":["K12new","K9_C1"],"n24":["K12new","K12new"]}
out={"components":{nm:{"n":comps[nm]["n"],"rank":rref_rank(comps[nm]["rows"]),"D":compstats[nm]["D"],"R2":compstats[nm]["R2"],"R_phi":compstats[nm]["R_phi"],"R_J":compstats[nm]["R_J"],"R_full":compstats[nm]["R_full"]} for nm in comps},"products":{},"additivity":{}}
for nm,names in products.items():
    t1=time.time(); D,n=prodD(names); K=direct_sum([comps[x]["rows"] for x in names]); rk=rref_rank(K)
    # hitting brute for small n<=18; structural for n>=21
    brute=None
    if n<=18:
        combos=np.array(list(itertools.product(range(7),repeat=rk)),dtype=np.int16); combos=combos[np.any(combos!=0,axis=1)]
        vals=(combos@np.array(K,dtype=np.int16))%7; brute=int((~np.any((vals==3)|(vals==4),axis=1)).sum())
    t2=time.time(); st=stats(D,n); dt=time.time()-t2
    addR2=sum(compstats[x]["R2"] for x in names); addRp=sum(compstats[x]["R_phi"] for x in names); addRJ=sum(compstats[x]["R_J"] for x in names); addRf=sum(compstats[x]["R_full"] for x in names); addtarget=sum(compstats[x]["target"] for x in names)
    rec={"blocks":names,"n":n,"rank":rk,"D":len(D),"D_expected":int(np.prod([compstats[x]["D"] for x in names])),"brute_hitting_bad":brute,"hitting_structural":"direct sum of hitting components: any nonzero codeword has nonzero block hitting {3,4}","R2":st["R2"],"R_phi":st["R_phi"],"R_J":st["R_J"],"R_full":st["R_full"],"target":st["target"],"E_a":st["E_a"],"C_full":st["C_full"],"additive_expected":{"R2":addR2,"R_phi":addRp,"R_J":addRJ,"R_full":addRf,"target":addtarget},"diff_Rphi":st["R_phi"]-addRp,"diff_R2":st["R2"]-addR2,"evaltime_s":dt}
    out["products"][nm]=rec; print("PRODUCT",nm,rec["blocks"],"n",n,"rank",rk,"D",len(D),"Rphi",st["R_phi"],"R2",st["R2"],"brute",brute,"diffRphi",rec["diff_Rphi"],"evaltime",round(dt,3),"total",round(time.time()-t0,2),flush=True)
# old records comparison
out["comparisons"]={"n15":{"new_Rphi":out["products"]["n15"]["R_phi"],"old_Rphi":0.7217439711627702,"improvement":0.7217439711627702-out["products"]["n15"]["R_phi"],"new_R2":out["products"]["n15"]["R2"]},"n18":{"new_Rphi":out["products"]["n18"]["R_phi"],"old_Rphi":0.8593655822982642,"improvement":0.8593655822982642-out["products"]["n18"]["R_phi"],"new_R2":out["products"]["n18"]["R2"]},"n21":{"new_Rphi":out["products"]["n21"]["R_phi"],"old_Rphi":0.998936099358,"improvement":0.998936099358-out["products"]["n21"]["R_phi"],"new_R2":out["products"]["n21"]["R2"]},"n24":{"new_Rphi":out["products"]["n24"]["R_phi"],"new_R2":out["products"]["n24"]["R2"],"note":"new n24 product record"}}
out["timing_s"]=time.time()-t0
out["summary"]={nm:{"R_phi":out["products"][nm]["R_phi"],"R2":out["products"][nm]["R2"],"D":out["products"][nm]["D"],"rank":out["products"][nm]["rank"]} for nm in products}
(OUT/"01_tensor_products.json").write_text(json.dumps(out,indent=2))
print("SUMMARY",out["summary"],"comparisons",out["comparisons"],"time",time.time()-t0,flush=True)
