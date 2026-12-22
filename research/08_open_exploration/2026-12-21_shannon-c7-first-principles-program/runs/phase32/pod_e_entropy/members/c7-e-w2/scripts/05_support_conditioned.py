"""Phase 32 valid support-conditioned envelope: per support-size class s, L_s=ln s,
E[e^{-Y}|s]>=exp(G(mu_s,v_s;L_s)-mu_s), so g>=mu+ln sum_s p_s exp(G_s-mu_s)."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
for par in [HERE]+list(HERE.parents):
    if (par/"PLAN.md").exists() and (par/"research").exists(): ROOT=par; break
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
def Gform(mu,v,L):
    d=L-mu
    if d<=1e-14: return 0.0 if v<=1e-14 else None
    a=mu-v/d
    if a<-1e-10: return None  # outside 2pt construction; not used at baseline
    return ln((d*d*math.exp(v/d)+v*math.exp(-d))/(d*d+v))
def D_from_columns(cols):
    n=len(cols); C=np.array(cols,dtype=np.int16)%7; h=n//2
    def gen(k):
        arr=[]; wts=[]
        for x in itertools.product((-1,0,1),repeat=k):
            arr.append([v%7 for v in x]); wts.append(sum(1 for v in x if v!=0))
        return np.array(arr,dtype=np.int16),np.array(wts)
    Lc,Lw=gen(h); Rc,Rw=gen(n-h)
    ls=(Lc.astype(np.int32)@C[:h].astype(np.int32))%7
    rs=(Rc.astype(np.int32)@C[h:].astype(np.int32))%7
    d={}
    for j in range(len(Rc)):
        key=tuple(rs[j]); d.setdefault(key,[]).append(j)
    D=[]
    for i in range(len(Lc)):
        key=tuple((-ls[i])%7); js=d.get(key)
        if js:
            for j in js:
                hv=tuple(int(v) if v!=6 else -1 for v in Lc[i])+tuple(int(v) if v!=6 else -1 for v in Rc[j])
                D.append((hv,int(Lw[i]+Rw[j])))
    return D
def support_envelope(D,n):
    ws=[u**wt for d,wt in D]; z=sum(ws); q=[w/z for w in ws]
    joint=[{} for _ in range(n)]
    def rec(i,indices,prob):
        if i==n: return
        groups={}
        for j in indices: groups.setdefault(D[j][0][i],[]).append(j)
        wg={a:sum(q[j] for j in idxs) for a,idxs in groups.items()}; tot=sum(wg.values())
        if tot<=0: return
        C=sum((w/tot)**2 for w in wg.values()); s=len([w for w in wg.values() if w>0])
        key=(round(C,12),s); joint[i][key]=joint[i].get(key,0.0)+prob
        if i<n-1:
            for a,idxs in groups.items():
                w=wg[a]
                if w>0: rec(i+1,idxs,prob*w/tot)
    rec(0,list(range(len(D))),1.0)
    levels=[]; sumg=0.0; sumG3=0.0; sumGcond=0.0; sumGL=0.0
    for i in range(n):
        items=[(c,p) for (c,s),p in joint[i].items()]
        ps=[p for c,p in items]; Y=[-ln(c) for c,p in items]; mu=sum(p*y for p,y in zip(ps,Y)); m2=sum(p*y*y for p,y in zip(ps,Y)); v=m2-mu*mu; EC=sum(p*c for c,p in items); g=mu+ln(EC); sumg+=g
        GL=Gform(mu,v,ln(3)); sumGL+=GL if GL is not None else 0.0
        # conditional classes
        bys={}
        for (c,s),p in joint[i].items(): bys.setdefault(s,[]).append((c,p))
        exp_sum=0.0; cl=[]
        for s,lst in sorted(bys.items()):
            mass=sum(p for c,p in lst); mus=sum(p*(-ln(c)) for c,p in lst)/mass
            m2s=sum(p*((-ln(c))**2) for c,p in lst)/mass; vs=m2s-mus*mus
            if s==1 or vs<=1e-15: Gs=0.0  # Y constant=mus, G=mu+ln e^{-mu}=0
            elif s==2: Gs=Gform(mus,vs,ln(2))
            elif s==3: Gs=Gform(mus,vs,ln(3))
            else: Gs=None
            if Gs is None:
                # fallback upper? mark invalid
                Gs=mus  # lower zero exp; conservative
            exp_sum+=mass*math.exp(Gs-mus); cl.append({"s":s,"mass":mass,"mu":mus,"v":vs,"G":Gs,"g_cond":mus+ln(sum(p*c for c,p in lst)/mass)})
        Gcond=mu+ln(exp_sum); sumGcond+=Gcond
        levels.append({"i":i+1,"mu":mu,"variance":v,"g":g,"EC":EC,"G_Lln3":GL,"G_support_conditioned":Gcond,"classes":cl,"joint_distribution":{f"C={c},s={s}":p for (c,s),p in joint[i].items()}})
    return {"n":n,"D_size":len(D),"levels":levels,"sum_g":sumg,"sum_G_Lln3":sumGL,"sum_G_support_conditioned":sumGcond}
def env_from_file(n,path,tagfilter):
    with open(path) as fh: arr=json.load(fh)
    planes=arr.get("planes",[])
    for p in planes:
        if p.get("tag")==tagfilter or p.get("kind")==tagfilter:
            return p.get("columns")
    return None
# crystal list
crys=[]
# H n3: K span(1,2,3) -> columns c_i in F7^1? 1D K columns scalar values k_i; use basis row (1,2,3)
crys.append(("H_n3",3,[(1,),(2,),(3,)]))
# n6 K lead and K*
crys.append(("n6_leadK",6,[(1,1,2,4,6,4),(5,3,2,1,5,6)]))
# convert rows basis to columns: columns = [(row0[i],row1[i])...]
crys[-1]=("n6_leadK",6,[(1,5),(1,3),(2,2),(4,1),(6,5),(4,6)])
crys.append(("n6_Kstar",6,[(4,4),(2,3),(1,1),(4,1),(3,0),(0,2)]))
# n9 baseline shear rows -> columns len3
r1=(4,5,0,2,5,1,1,0,0); r2=(5,3,4,5,5,6,6,1,1); r3=(0,0,0,0,0,0,1,2,3)
crys.append(("n9_bestR2_shear",9,[(r1[i],r2[i],r3[i]) for i in range(9)]))
# n12 K*⊕K* from phase29 output
p12=ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase29/pod_e_entropy/members/c7-e-w2/outputs/01_n12_hitting_scan.json"
for tag in ["direct_star_star"]:
    cols=env_from_file(12,p12,tag)
    if cols: crys.append(("n12_Kstar_Kstar",12,[tuple(c) for c in cols]))
# n15 direct lead/K* x n9shear from phase30 output
p15=ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase30/pod_e_entropy/members/c7-e-w2/outputs/01_n15_hitting_search.json"
for tag in ["direct_kstar_n9n6","direct_lead_n9n6"]:
    cols=env_from_file(15,p15,tag)
    if cols: crys.append((f"n15_{tag}",15,[tuple(c) for c in cols]))
out={"crystals":{},"summary":[]}
for name,n,cols in crys:
    D=D_from_columns(cols); st=support_envelope(D,n); st["name"]=name
    # get R_J from prior known values if available; compute from EC: RJ=-sum ln(EC_i)-target; target=E[a]ln1/u; need E[a] from D weights
    ws=[u**wt for d,wt in D]; z=sum(ws); Ea=sum(w*sum(1 for x in d if x!=0) for (d,wt),w in zip(D,ws))/z; target=Ea*ln(1/u); RJ=-sum(ln(r["EC"]) for r in st["levels"])-target; R2=RJ+st["sum_g"]
    st.update({"R_J":RJ,"target":target,"Ea":Ea,"R2":R2,"R_J_plus_sumGcond":RJ+st["sum_G_support_conditioned"],"shortfall_vs_gap":st["sum_G_support_conditioned"]-st["sum_g"]})
    out["crystals"][name]=st
    out["summary"].append({"name":name,"n":n,"D":len(D),"sum_g":st["sum_g"],"sum_G_Lln3":st["sum_G_Lln3"],"sum_G_support":st["sum_G_support_conditioned"],"R_J":RJ,"R2":R2,"RJ_plus_sumG_support":RJ+st["sum_G_support_conditioned"],"passes_nonneg":bool(RJ+st["sum_G_support_conditioned"]>=-1e-10)})
    print(name,"D",len(D),"sumg",st["sum_g"],"GL",st["sum_G_Lln3"],"Gs",st["sum_G_support_conditioned"],"RJ",RJ,"R2",R2,"RJ+Gs",RJ+st["sum_G_support_conditioned"],flush=True)
(OUT/"05_support_conditioned.json").write_text(json.dumps(out,indent=2,default=str))
print("DONE",len(crys),flush=True)
