"""Phase 25: slices p_a of known points; P_{n-1} membership and chain decompositions."""
import itertools,json,math,re,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
for par in [HERE]+list(HERE.parents):
    if (par/"PLAN.md").exists() and (par/"research").exists(): ROOT=par; break
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
phi_cache={}
def phi(C):
    if C<=1/7+1e-14: return ln(7)
    if C>=1-1e-14: return 0.0
    key=round(C,13)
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
def W1(s=u):
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W
def ops(n,s=u):
    W=W1(s); D=np.zeros((7,7))
    for i in range(7): D[i,(i+1)%7]=s; D[i,(i-1)%7]=s
    for _ in range(n-1): W=np.kron(W,W1(s))
    M1=np.zeros_like(W)
    for site in range(n):
        mats=[D if j==site else W1(s) for j in range(n)]
        M=mats[0]
        for j in range(1,n): M=np.kron(M,mats[j])
        M1+=M
    digs=np.array([[(x//(7**(n-1-t)))%7 for t in range(n)] for x in range(7**n)],dtype=np.int8)
    return W,M1,digs
OPS={n:ops(n,u) for n in [1,2,3]}
def ev(p,n,s=u):
    W,M1,digs=OPS[n]; p=np.maximum(np.asarray(p,float),0); p/=p.sum(); m=float(p@(W@p)); E=float(p@(M1@p))/m; Lam=E/n; target=n*Lam*ln(1/s)
    supp=np.where(p>1e-14)[0]; EC=np.zeros(n); Elog=np.zeros(n); Ephi=np.zeros(n)
    for x in supp:
        px=float(p[x]); ent=[(y,float(p[y])*float(W[x,y])) for y in range(7**n) if W[x,y]!=0 and p[y]>1e-14]; rs=sum(v for y,v in ent)
        if rs<=0: continue
        row=[(y,v/rs) for y,v in ent]
        def rec(i,pref,prob):
            groups={}
            for y,v in row:
                if i==0 or tuple(int(t) for t in digs[y][:i])==pref: groups[int(digs[y][i])]=groups.get(int(digs[y][i]),0.0)+v
            tot=sum(groups.values())
            if tot<=0: return
            C=sum((val/tot)**2 for val in groups.values()); EC[i]+=px*prob*C; Elog[i]+=px*prob*(-ln(C)); Ephi[i]+=px*prob*phi(C)
            if i<n-1:
                for a,val in groups.items():
                    if val>0: rec(i+1,pref+(a,),val)
        rec(0,(),1.0)
    H=float(-np.sum(p[p>0]*np.log(p[p>0])))
    return {"n":n,"s":s,"m":m,"Lambda":Lam,"target":target,"H":H,"H_minus_L":H+ln(m),"EC":[float(x) for x in EC],
            "R_J":float(-np.sum(np.log(EC))-target),"R2":float(np.sum(Elog)-target),"R_phi":float(np.sum(Ephi)-target),"support":int(len(supp))}
def slices(p,n):
    arr=np.asarray(p,float).reshape([7]*n); out=[]
    for a in range(7):
        sl=arr[a].ravel(); w=float(sl.sum())
        if w<=1e-15: continue
        out.append((a,w,sl/w))
    return out
# reconstruct p1,p2,H
A=W1()-(1/theta)*np.ones((7,7)); U,sv,Vt=np.linalg.svd(A); null=Vt[np.sum(sv>1e-10):].T
p0=np.ones(7)/7; fdim=null.shape[1]; Csum=np.ones(7)@null; uu,ss,vv=np.linalg.svd(Csum.reshape(1,fdim)); Bf=null@vv[np.sum(ss>1e-12):].T; fdim2=Bf.shape[1]
p1=None; hbest=None
for Z in itertools.combinations(range(7),fdim2):
    Zl=list(Z)
    if fdim2>0:
        if np.linalg.matrix_rank(Bf[Zl,:])<fdim2: continue
        t=np.linalg.solve(Bf[Zl,:],-p0[Zl]); pp=p0+Bf@t
    else: pp=p0.copy()
    if pp.min()>-1e-10:
        pp=np.maximum(pp,0); pp/=pp.sum(); H=float(-np.sum(pp[pp>0]*np.log(pp[pp>0])))
        if hbest is None or H<hbest: hbest=H; p1=pp
n2dat=json.loads((ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json").read_text())
p2=np.array(min(n2dat,key=lambda e:abs(e["s"]-u))["p"],float); p2/=p2.sum()
kron=lambda *a: __import__('functools').reduce(np.kron,a)
Hp=np.array([1/49 if sum([1,2,3][t]*((x//(7**(2-t)))%7) for t in range(3))%7==0 else 0.0 for x in range(343)])
cands={"p1^2":(kron(p1,p1),2),"p1^3":(kron(p1,p1,p1),3),"p1_x_p2":(kron(p1,p2),3),"H_n3":(Hp,3),"uniform_n2":(np.ones(49)/49,2),"uniform_n3":(np.ones(343)/343,3),"p2":(p2,2)}
# s=.6 candidates
s6=.6
n3m=json.loads((ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/n3_minimizers.json").read_text())
gp=next((g for g in n3m["grid"] if abs(g["s"]-s6)<1e-12),None)
if gp is not None: cands["pstar_s0.6"]=(np.array(gp["p"],float),3)
w6=(ROOT/"research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md").read_text()
S62=json.loads(re.search(r'\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`',w6,re.S).group(1)); S65=json.loads(re.search(r'\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`',w6,re.S).group(1))
W6=ops(3,s6)[0]
for name,sup in [("S62_s0.6",S62),("S65_s0.6",S65)]:
    sup=list(sup); k=len(sup); Wss=W6[np.ix_(sup,sup)]; A2=np.zeros((k+1,k+1)); b=np.zeros(k+1); A2[:k,:k]=Wss; A2[:k,k]=-1; A2[k,:k]=1; b[k]=1
    sol=np.linalg.solve(A2,b); ps=sol[:k]; pp=np.zeros(343); pp[sup]=np.maximum(ps,0); pp/=pp.sum(); cands[name]=(pp,3)
out={"u1":u,"theta":theta,"points":{},"line_uniform_n2":None}
def slice_stats(p,n):
    Wn=OPS[n][0]; Wm=OPS[n-1][0]
    fs=[]; rows=[]
    for a,w,pa in slices(p,n):
        # membership in P_{n-1}: max residual of W_{n-1}pa vs theta^{-(n-1)}1
        res=float(np.max(np.abs(Wm@pa-theta**(-(n-1))*np.ones(7**(n-1)))))
        st=ev(pa,n-1,u); st["a"]=a; st["w"]=float(w); st["face_residual"]=res; st["is_face"]=bool(res<1e-7)
        st["face_energy"]=float(pa@(Wm@pa)); rows.append(st); fs.append(w)
    outw=sum(w for a,w,pa in slices(p,n)); wr=lambda key: sum(st["w"]*st[key] for st in rows)/outw
    return {"n":n,"n_slices":len(rows),"slices":rows,"weights_sum":outw,
            "weighted_R_J":wr("R_J"),"weighted_R2":wr("R2"),"weighted_Rphi":wr("R_phi"),
            "min_face_residual":min(st["face_residual"] for st in rows),"max_face_residual":max(st["face_residual"] for st in rows),
            "all_face":all(st["is_face"] for st in rows),"n_face":sum(st["is_face"] for st in rows)}
for name,(p,n) in cands.items():
    st=ev(p,n,u); ss=slice_stats(p,n) if n>=2 else None
    # entropy chain identity: H(p)-n ln theta = H(w)-ln theta + sum w_a(H(p_a)-(n-1)ln theta)
    ent_res=None
    if ss is not None:
        Hw=float(-sum(w*ln(w) for a,w,pa in slices(p,n) if w>0))
        lhs=st["H"]-n*ln(theta); rhs=Hw-ln(theta)+sum(r["w"]*(r["H"]-(n-1)*ln(theta)) for r in ss["slices"])
        ent_res=lhs-rhs
    out["points"][name]={"base":st,"slice":ss,"entropy_chain_residual":ent_res,
      "surplus_R_J":(st["R_J"]-ss["weighted_R_J"] if ss else None),
      "surplus_R2":(st["R2"]-ss["weighted_R2"] if ss else None),
      "surplus_Rphi":(st["R_phi"]-ss["weighted_Rphi"] if ss else None),
      "induction_RJ_holds":(bool(st["R_J"]>=ss["weighted_R_J"]-1e-9) if ss else None),
      "induction_R2_holds":(bool(st["R2"]>=ss["weighted_R2"]-1e-9) if ss else None),
      "induction_Rphi_holds":(bool(st["R_phi"]>=ss["weighted_Rphi"]-1e-9) if ss else None)}
    print(name,"base RJ %.6f R2 %.6f Rphi %.6f"%(st["R_J"],st["R2"],st["R_phi"]),flush=True)
    if ss:
        print("  slices face %d/%d resmax %.3g wRJ %.6f wR2 %.6f wRphi %.6f surplusJ %.6f holds %s"%(ss["n_face"],ss["n_slices"],ss["max_face_residual"],ss["weighted_R_J"],ss["weighted_R2"],ss["weighted_Rphi"],out["points"][name]["surplus_R_J"],out["points"][name]["induction_RJ_holds"]),flush=True)
# H line slice details and HxH analytical
if "H_n3" in out["points"]:
    line_rows=out["points"]["H_n3"]["slice"]["slices"]
    out["H_line_slice"]={"slice_values":[{k:r[k] for k in ["a","w","R_J","R2","R_phi","face_residual","is_face","support","Lambda","target"]} for r in line_rows],
      "all_same":bool(max(abs(r["R_J"]-line_rows[0]["R_J"]) for r in line_rows)<1e-8)}
    # HxH n6: R values add; slices = line_uniform n2 x H n3 => R_J = line.R_J + H.R_J etc; membership n5 unknown/nonface
    H=out["points"]["H_n3"]["base"]; line=line_rows[0]
    out["HxH_analytic"]={"n":6,"R_J":2*H["R_J"],"R2":2*H["R2"],"R_phi":2*H["R_phi"],
      "weighted_slice_R_J":line["R_J"]+H["R_J"],"weighted_slice_R2":line["R2"]+H["R2"],"weighted_slice_Rphi":line["R_phi"]+H["R_phi"],
      "surplus_R_J":H["R_J"]-line["R_J"],"surplus_R2":H["R2"]-line["R2"],"surplus_Rphi":H["R_phi"]-line["R_phi"],
      "induction_RJ_holds":bool(H["R_J"]>=line["R_J"]),"note":"slice of HxH is (uniform on affine line in V2) x H on V5; R additive; membership P5 not tested"}
# summaries
pts=out["points"]
out["summary"]={"count":len(pts),"all_slice_points":{name:{"all_face":d["slice"]["all_face"] if d["slice"] else None,"n_face":d["slice"]["n_face"] if d["slice"] else None,"n_slices":d["slice"]["n_slices"] if d["slice"] else None} for name,d in pts.items()},
 "induction_RJ_fail":{k:v["induction_RJ_holds"] for k,v in pts.items() if v["induction_RJ_holds"] is False},
 "induction_R2_fail":{k:v["induction_R2_holds"] for k,v in pts.items() if v["induction_R2_holds"] is False},
 "induction_Rphi_fail":{k:v["induction_Rphi_holds"] for k,v in pts.items() if v["induction_Rphi_holds"] is False},
 "min_surplus_RJ":min((v["surplus_R_J"],k) for k,v in pts.items() if v["surplus_R_J"] is not None)}
(OUT/"01_slicing_decomp.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY",out["summary"],flush=True)
