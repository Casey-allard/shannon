"""Phase 31: H-periodic quotient coset mixtures at n9 best-R2 plane (Pod S shear rows)."""
import itertools,json,math,time
from pathlib import Path
from scipy.optimize import minimize_scalar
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
# K rows (Pod S n9 shear best R2)
rows=[(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)]
# build D9 grouped by syndrome
t0=time.time(); byS={}
for h in itertools.product((-1,0,1),repeat=9):
    hv=[x%7 for x in h]; wt=sum(1 for x in h if x!=0)
    s=tuple(sum(rows[t][i]*hv[i] for i in range(9))%7 for t in range(3))
    byS.setdefault(s,[]).append((tuple(h),u**wt,wt))
print("D9 total",sum(len(v) for v in byS.values()),"syndromes",len(byS),"D0",len(byS[(0,0,0)]),"time",time.time()-t0,flush=True)
# trie evaluator for leaf list (d,weight,wt) with all weights positive (or zero skip)
def row_stats(leaves):
    # returns EC_i,Elog_i,Ephi_i,Ea,Cfull; leaves list (d,weight,wt) with d tuple len9, wt
    # recursion over prefixes using list indices
    EC=[0.0]*9; Elog=[0.0]*9; Ephi=[0.0]*9; Ea=0.0; Cfull=0.0
    z=sum(w for d,w,wt in leaves); q=[w/z for d,w,wt in leaves]
    Ea=sum(qi*wt for qi,(d,w,wt) in zip(q,leaves)); Cfull=sum(qi*qi for qi in q)
    def rec(i,idxs,prob):
        if i==9: return
        groups={}
        for j in idxs: groups.setdefault(leaves[j][0][i],[]).append(j)
        ws={a:sum(q[j] for j in idxs) for a,idxs in groups.items()}; tot=sum(ws.values())
        if tot<=0: return
        Cc=sum((w/tot)**2 for w in ws.values())
        EC[i]+=prob*Cc; Elog[i]+=prob*(-ln(Cc)); Ephi[i]+=prob*phi(Cc)
        if i<8:
            for a,idxs in groups.items():
                w=ws[a]
                if w>0: rec(i+1,idxs,prob*w/tot)
    rec(0,list(range(len(leaves))),1.0)
    return EC,Elog,Ephi,Ea,Cfull
# vertex baseline D0
D0=byS.get((0,0,0),[]); vstats=row_stats(D0); ECv,Elogv,Ephiv,Eav,Cfullv=vstats
targetv=Eav*ln(1/u); R2v=sum(Elogv)-targetv; Rphiv=sum(Ephiv)-targetv; RJv=-sum(ln(x) for x in ECv)-targetv; Rfullv=-ln(Cfullv)-targetv
out={"u1":u,"theta":theta,"K_rows":rows,"D9_total":sum(len(v) for v in byS.values()),"D0_size":len(D0),"syndrome_counts":{str(s):len(v) for s,v in list(byS.items())[:5]},
     "vertex":{"EC":ECv,"Elog":Elogv,"Ephi":Ephiv,"Ea":Eav,"Cfull":Cfullv,"target":targetv,"R2":R2v,"R_phi":Rphiv,"R_J":RJv,"R_full":Rfullv},"g_minima":{},"g_maxima":{},"any_R2_le_0":False,"any_Rphi_le_0":False,"scan":{}}
print("vertex R2",R2v,"Rphi",Rphiv,"RJ",RJv,"Rfull",Rfullv,"Ea",Eav,"EC",ECv,flush=True)
# evaluate mixture g,t: row0 uses D0*(1-t)+Dg*t; rowg uses D0*t+D-g*(1-t); average weights (1-t),t
def mix_eval(g,t):
    Dg=byS.get(g,[]); Dmg=byS.get(tuple((-x)%7 for x in g),[])
    # build leaf lists; include weights >0 (avoid zero)
    leaves0=[]
    if 1-t>1e-15:
        for d,w,wt in D0: leaves0.append((d,(1-t)*w,wt))
    if t>1e-15:
        for d,w,wt in Dg: leaves0.append((d,t*w,wt))
    leavesg=[]
    if t>1e-15:
        for d,w,wt in D0: leavesg.append((d,t*w,wt))
    if 1-t>1e-15:
        for d,w,wt in Dmg: leavesg.append((d,(1-t)*w,wt))
    if not leaves0 or not leavesg:
        # at boundary only evaluate existing rows and average correctly
        if not leaves0:
            EC,Elog,Ephi,Ea,Cfull=row_stats(leavesg); avg0=0.0; avg1=1.0
        elif not leavesg:
            EC,Elog,Ephi,Ea,Cfull=row_stats(leaves0); avg0=1.0; avg1=0.0
        else: return None
        target=Ea*ln(1/u); R2=sum(Elog)-target; Rph=sum(Ephi)-target; RJ=-sum(ln(x) for x in EC)-target; Rfull=-ln(Cfull)-target
        return R2,Rph,RJ,Rfull,Ea
    EC0,L0,P0,A0,C0=row_stats(leaves0); ECg,Lg,Pg,Ag,Cg=row_stats(leavesg)
    w0=1-t; wg=t
    EC=[w0*a+wg*b for a,b in zip(EC0,ECg)]; Elog=[w0*a+wg*b for a,b in zip(L0,Lg)]; Ephi=[w0*a+wg*b for a,b in zip(P0,Pg)]
    Ea=w0*A0+wg*Ag; Cfull=w0*C0+wg*Cg; target=Ea*ln(1/u)
    R2=sum(Elog)-target; Rph=sum(Ephi)-target; RJ=-sum(ln(x) for x in EC)-target; Rfull=-ln(Cfull)-target
    return R2,Rph,RJ,Rfull,Ea
glist=[g for g in itertools.product(range(7),repeat=3) if g!=(0,0,0)]
ts=[j/20 for j in range(21)]  # 0..1 step .05
mins={"R2":(1e9,None,None),"R_phi":(1e9,None,None),"R_J":(1e9,None,None),"R_full":(1e9,None,None)}
maxs={"R2":(-1e9,None,None),"R_phi":(-1e9,None,None)}
t1=time.time(); progress=0
for gi,g in enumerate(glist):
    vals=[]
    for t in ts:
        res=mix_eval(g,t); vals.append((t,)+res)
    # per-g min/max on grid and 1D optimization (bounded) for R2,Rphi
    r2min=min(vals,key=lambda z:z[1]); rpmin=min(vals,key=lambda z:z[2]); r2max=max(vals,key=lambda z:z[1]); rpmax=max(vals,key=lambda z:z[2])
    def opt(objidx):
        # minimize using bounded Brent, guard; endpoints included in grid
        def f(t):
            res=mix_eval(g,min(max(t,0.0),1.0)); return res[objidx]
        try:
            r=minimize_scalar(f,bounds=(1e-6,1-1e-6),method="bounded",options={"xatol":2e-5,"maxiter":18})
            return (float(r.x),float(r.fun),bool(r.success))
        except Exception as e: return (None,None,False)
    opt2=opt(0); optp=opt(1)
    # best of grid and opt
    best2=min([(r2min[0],r2min[1])]+([(opt2[0],opt2[1])] if opt2[0] is not None else []),key=lambda x:x[1])
    bestp=min([(rpmin[0],rpmin[2])]+([(optp[0],optp[1])] if optp[0] is not None else []),key=lambda x:x[1])
    out["g_minima"][str(g)]={"R2_min":best2[1],"t_R2":best2[0],"Rphi_min":bestp[1],"t_Rphi":bestp[0],"R2_max":r2max[1],"t_R2max":r2max[0],"Rphi_max":rpmax[2],"t_Rphimax":rpmax[0],
                            "RJ_at_R2min":None}
    # recompute RJ/Rfull at best R2 t
    rr=mix_eval(g,best2[0]); out["g_minima"][str(g)]["RJ_at_R2min"]=rr[2]; out["g_minima"][str(g)]["Rfull_at_R2min"]=rr[3]
    for key,idx in [("R2",1),("R_phi",2),("R_J",3),("R_full",4)]:
        # grid min for all; max for R2/Rphi
        if key in mins:
            v=min(vals,key=lambda z:z[idx]); 
            if v[idx]<mins[key][0]: mins[key]=(v[idx],g,v[0])
        if key in maxs:
            v=max(vals,key=lambda z:z[idx]); 
            if v[idx]>maxs[key][0]: maxs[key]=(v[idx],g,v[0])
    if best2[1]<=0: out["any_R2_le_0"]=True
    if bestp[1]<=0: out["any_Rphi_le_0"]=True
    if gi%50==0: print("g",gi,"time",time.time()-t1,"R2min so far",mins["R2"],"Rphimin",mins["R_phi"],flush=True)
out["minima_grid_plus_opt"]=mins; out["maxima"]=maxs
out["coverage"]={"g_count":len(glist),"t_grid":ts,"t_opt":"bounded Brent xatol2e-5 maxiter18 per g for R2 and Rphi","eval_count":len(glist)*(len(ts)+36)}
out["g_table"]=out["g_minima"]
(OUT/"01_coset_mixture_scan.json").write_text(json.dumps(out,indent=2,default=str))
print("FINAL R2min",mins["R2"],"Rphimin",mins["R_phi"],"R2max",maxs["R2"],"Rphimax",maxs["R_phi"],"anyle0",out["any_R2_le_0"],out["any_Rphi_le_0"],"time",time.time()-t1,flush=True)
