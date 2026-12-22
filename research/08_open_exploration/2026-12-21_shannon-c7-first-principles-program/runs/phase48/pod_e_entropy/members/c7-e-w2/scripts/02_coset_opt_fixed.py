"""Phase48 corrected exact coset evaluator (conditional collision) + Rphi optimization."""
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
def si(a,b,c): return a*49+b*7+c
ADD=np.empty((343,343),dtype=np.int16)
for s in range(343):
    s0=s//49;s1=(s//7)%7;s2=s%7
    for t in range(343):
        t0=t//49;t1=(t//7)%7;t2=t%7;ADD[s,t]=si((s0+t0)%7,(s1+t1)%7,(s2+t2)%7)
def build_plane(rows):
    pre=[]; suf=[]; shifts=[]
    for i in range(9):  # level coordinate i, prefix length i, suffix coords i+1..8
        pv=np.zeros(343)
        for d in itertools.product((-1,0,1),repeat=i):
            sy=[sum(rows[t][j]*d[j] for j in range(i))%7 for t in range(3)]
            w=u**sum(1 for x in d if x!=0); pv[si(*sy)]+=w
        pre.append(pv)
        m=8-i; sv=np.zeros(343)
        for d in itertools.product((-1,0,1),repeat=m):
            sy=[sum(rows[t][i+1+j]*d[j] for j in range(m))%7 for t in range(3)]
            w=u**sum(1 for x in d if x!=0); sv[si(*sy)]+=w
        suf.append(sv)
        sh=[]
        for x in (-1,0,1):
            sy=tuple((x*rows[t][i])%7 for t in range(3)); svec=np.empty(343,dtype=np.int16)
            for s in range(343):
                s0=s//49;s1=(s//7)%7;s2=s%7; svec[s]=si((s0+sy[0])%7,(s1+sy[1])%7,(s2+sy[2])%7)
            sh.append(svec)
        shifts.append(sh)
    ew=np.zeros(343); ztot=0.0
    for d in itertools.product((-1,0,1),repeat=9):
        sy=[sum(rows[t][j]*d[j] for j in range(9))%7 for t in range(3)]
        wt=sum(1 for x in d if x!=0); w=u**wt; ztot+=w; ew[si(*sy)]+=w*wt
    return pre,suf,shifts,ew,ztot/343.0
def eval_q(q,mod):
    pre,suf,shifts,ew,z0=mod; q=np.asarray(q,dtype=float); qadd=q[ADD]
    ea=(qadd@ew)/z0; Ea=float(q@ea); target=Ea*ln(1/u)
    EC=[0.0]*9; Elog=[0.0]*9; Ephi=[0.0]*9
    for i in range(9):
        h=(qadd@suf[i])/z0
        hs=[h[shifts[i][k]] for k in range(3)]
        W=[u,1.0,u]
        D=W[0]*hs[0]+W[1]*hs[1]+W[2]*hs[2]
        num=W[0]**2*hs[0]**2+W[1]**2*hs[1]**2+W[2]**2*hs[2]**2
        mask=D>1e-300; B=np.zeros(343); B[mask]=num[mask]/D[mask]/D[mask]
        C=((D*B)[ADD])@pre[i]  # EC_i(s)=sum_a pre_i(a)D(s+a)B(s+a)
        F1=np.zeros(343); F2=np.zeros(343); F1[mask]=D[mask]*(-np.log(B[mask])); F2[mask]=D[mask]*np.array([phi(float(b)) for b in B[mask]])
        Elog[i]=float(q@(F1[ADD]@pre[i])); Ephi[i]=float(q@(F2[ADD]@pre[i])); EC[i]=float(q@C)
    target=Ea*ln(1/u); R2=sum(Elog)-target; Rp=sum(Ephi)-target; RJ=-sum(ln(x) for x in EC)-target
    return {"R2":R2,"R_phi":Rp,"R_J":RJ,"Ea":Ea,"EC":EC}
planes={"C1_Rphimin":[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]],"n9best_R2min":[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]}
t0=time.time(); mods={nm:build_plane(rows) for nm,rows in planes.items()}; print("built",time.time()-t0,flush=True)
for nm,mod in mods.items():
    q0=np.eye(343)[0]; v=eval_q(q0,mod); t=time.time(); vu=eval_q(np.ones(343)/343,mod); dt=time.time()-t
    print("VERTEX",nm,"R2",v["R2"],"Rphi",v["R_phi"],"RJ",v["R_J"],"EC",v["EC"][:4],"uniform",vu["R2"],vu["R_phi"],"evaltime",dt,flush=True)

# ---------- optimization overlay (appended) ----------
import json as _json
rng=np.random.default_rng(4849)
def pairwise(q,mod,steps=20,opt="R_phi"):
    q=q.copy(); cur=eval_q(q,mod); best=cur
    for it in range(steps):
        i,j=rng.integers(343,size=2)
        if i==j: continue
        m=q[i]+q[j]
        if m<=1e-15: continue
        def val(t):
            q2=q.copy(); q2[i]=(1-t)*m; q2[j]=t*m; return eval_q(q2,mod)[opt]
        ts=np.linspace(0,1,9); vs=[val(float(t)) for t in ts]; k=int(np.argmin(vs)); lo=float(ts[max(0,k-1)]); hi=float(ts[min(8,k+1)])
        for _ in range(7):
            m1=lo+(hi-lo)*0.382; m2=lo+(hi-lo)*0.618
            if val(m1)<val(m2): hi=m2
            else: lo=m1
        t=(lo+hi)/2; v=val(t)
        if v<cur[opt]-1e-12:
            q[i]=(1-t)*m; q[j]=t*m; cur=eval_q(q,mod); best=cur
    return q,best
def eg(q,mod,steps=1,eta=0.01,opt="R_phi"):
    q=q.copy(); cur=eval_q(q,mod)
    for it in range(steps):
        eps=1e-4; base=cur[opt]; g=np.zeros(343)
        for k in range(343):
            q2=q.copy(); q2[k]+=eps; g[k]=(eval_q(q2,mod)[opt]-base)/eps
        for mult in (1.0,0.5,0.25):
            q2=q*np.exp(-eta*mult*(g-g.min())); q2/=q2.sum(); s2=eval_q(q2,mod)
            if s2[opt]<cur[opt]: q=q2; cur=s2; break
        else: break
    return q,cur
out={"planes":{},"optimization":[]}
for nm,mod in mods.items():
    q0=np.eye(343)[0]; v=eval_q(q0,mod)
    starts=[("vertex",q0),("uniform",np.ones(343)/343)]
    for k in range(3):
        alpha=0.15 if k==0 else 1.0; starts.append((f"dirichlet_alpha{alpha}_{k}",rng.dirichlet(np.full(343,alpha))))
    bestR2=v.copy(); bestP=v.copy(); bestqR=q0.copy(); bestqP=q0.copy(); startR="vertex"; startP="vertex"
    for sname,qs in starts:
        q,b=pairwise(qs,mod,steps=22,opt="R_phi")
        out["optimization"].append({"plane":nm,"start":sname,"method":"pairwise_FW22_Rphi","R2":b["R2"],"R_phi":b["R_phi"],"R_J":b["R_J"],"support":int(np.sum(q>1e-10)),"q_top":[[int(i),float(x)] for i,x in enumerate(q) if x>1e-8][:20]})
        if b["R_phi"]<bestP["R_phi"]: bestP=b; bestqP=q; startP=sname
        if b["R2"]<bestR2["R2"]: bestR2=b; bestqR=q; startR=sname
        print(nm,sname,"FW22",b["R2"],b["R_phi"],"time",time.time()-t0,flush=True)
    # EG from uniform (1 step finite diff)
    q,b=eg(np.ones(343)/343,mod,steps=1,eta=0.01,opt="R_phi")
    out["optimization"].append({"plane":nm,"start":"uniform","method":"EG1_Rphi","R2":b["R2"],"R_phi":b["R_phi"],"R_J":b["R_J"],"support":int(np.sum(q>1e-10)),"q_top":[[int(i),float(x)] for i,x in enumerate(q) if x>1e-8][:20]})
    if b["R_phi"]<bestP["R_phi"]: bestP=b; bestqP=q; startP="EG"
    if b["R2"]<bestR2["R2"]: bestR2=b; bestqR=q; startR="EG"
    print(nm,"EG1",b["R2"],b["R_phi"],"time",time.time()-t0,flush=True)
    # SLSQP attempt from bestP with 2 maxiter (may be slow); skip if time? do 1 iteration
    try:
        from scipy.optimize import minimize
        f=lambda x: eval_q(x,mod)["R_phi"]
        t1=time.time()
        res=minimize(f,bestqP,method="SLSQP",bounds=[(0,1)]*343,constraints=[{"type":"eq","fun":lambda x: x.sum()-1}],options={"maxiter":2,"ftol":1e-9})
        qS=np.clip(res.x,0,1); qS/=qS.sum(); bS=eval_q(qS,mod)
        out["optimization"].append({"plane":nm,"start":startP,"method":"SLSQP_maxiter2","success":bool(res.success),"nit":int(res.nit),"R2":bS["R2"],"R_phi":bS["R_phi"],"R_J":bS["R_J"],"support":int(np.sum(qS>1e-10)),"slsqp_time":time.time()-t1})
        if bS["R_phi"]<bestP["R_phi"]: bestP=bS; bestqP=qS; startP="SLSQP2"
        if bS["R2"]<bestR2["R2"]: bestR2=bS; bestqR=qS; startR="SLSQP2"
        print(nm,"SLSQP2",bS["R2"],bS["R_phi"],"time",time.time()-t0,flush=True)
    except Exception as e: print("SLSQP skip",e,flush=True)
    out["planes"][nm]={"vertex":v,"uniform":eval_q(np.ones(343)/343,mod),"best_R2":{"R2":bestR2["R2"],"R_phi":bestR2["R_phi"],"R_J":bestR2["R_J"],"support":int(np.sum(bestqR>1e-10)),"start":startR,"q":[float(x) for x in bestqR]},"best_Rphi":{"R2":bestP["R2"],"R_phi":bestP["R_phi"],"R_J":bestP["R_J"],"support":int(np.sum(bestqP>1e-10)),"start":startP,"q":[float(x) for x in bestqP]}}
out["summary"]={"planes":list(planes),"min_Rphi":min(out["planes"][nm]["best_Rphi"]["R_phi"] for nm in planes),"min_R2":min(out["planes"][nm]["best_R2"]["R2"] for nm in planes),"any_Rphi_le_0":any(out["planes"][nm]["best_Rphi"]["R_phi"]<=0 for nm in planes),"below_n9_Rphi":any(out["planes"][nm]["best_Rphi"]["R_phi"]<0.429682791149131-1e-12 for nm in planes),"elapsed":time.time()-t0}
(OUT/"01_coset_opt_fixed.json").write_text(_json.dumps(out,indent=2))
print("OPT SUMMARY",out["summary"],flush=True)
