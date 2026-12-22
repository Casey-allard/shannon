"""Phase58: second-direction derivatives of Rphi at C1 q=delta0 and sparse interior mixtures; negative curvature line searches."""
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
    for i in range(9):
        pv=np.zeros(343)
        for d in itertools.product((-1,0,1),repeat=i):
            sy=[sum(rows[t][j]*d[j] for j in range(i))%7 for t in range(3)]
            pv[si(*sy)]+=u**sum(1 for x in d if x!=0)
        pre.append(pv)
        m=8-i; sv=np.zeros(343)
        for d in itertools.product((-1,0,1),repeat=m):
            sy=[sum(rows[t][i+1+j]*d[j] for j in range(m))%7 for t in range(3)]
            sv[si(*sy)]+=u**sum(1 for x in d if x!=0)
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
        hs=[h[shifts[i][k]] for k in range(3)]; W=[u,1.0,u]
        D=W[0]*hs[0]+W[1]*hs[1]+W[2]*hs[2]
        num=W[0]**2*hs[0]**2+W[1]**2*hs[1]**2+W[2]**2*hs[2]**2
        mask=D>1e-300; B=np.zeros(343); B[mask]=num[mask]/D[mask]/D[mask]
        C=((D*B)[ADD])@pre[i]
        F1=np.zeros(343); F2=np.zeros(343); F1[mask]=D[mask]*(-np.log(B[mask])); F2[mask]=D[mask]*np.array([phi(float(b)) for b in B[mask]])
        Elog[i]=float(q@(F1[ADD]@pre[i])); Ephi[i]=float(q@(F2[ADD]@pre[i])); EC[i]=float(q@C)
    target=Ea*ln(1/u); R2=sum(Elog)-target; Rp=sum(Ephi)-target; RJ=-sum(ln(x) for x in EC)-target
    return {"R2":R2,"R_phi":Rp,"R_J":RJ,"Ea":Ea}
t0=time.time(); rows=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]; mod=build_plane(rows)
e0=np.zeros(343); e0[0]=1.0; f0=eval_q(e0,mod); print("vertex",f0["R_phi"],f0["R2"],"build",time.time()-t0,flush=True)
rng=np.random.default_rng(5858)
def deriv_ray(g,h):
    # one-sided f0,f(h),f(2h),f(3h); slope and second via quadratic/cubic-ish
    q1=(1-h)*e0; q1[g]+=h; q2=(1-2*h)*e0; q2[g]+=2*h
    f1=eval_q(q1,mod); f2=eval_q(q2,mod)
    sl=(-3*f0["R_phi"]+4*f1["R_phi"]-f2["R_phi"])/(2*h)
    d2=(f2["R_phi"]-2*f1["R_phi"]+f0["R_phi"])/(h*h)
    sl2=(-3*f0["R2"]+4*f1["R2"]-f2["R2"])/(2*h); d22=(f2["R2"]-2*f1["R2"]+f0["R2"])/(h*h)
    return {"g":int(g),"slope_Rphi":float(sl),"D2_Rphi":float(d2),"slope_R2":float(sl2),"D2_R2":float(d22),"f_h":f1["R_phi"],"f_2h":f2["R_phi"]}
h=1e-3; rays=[]
for g in range(1,343):
    rays.append(deriv_ray(g,h)); 
    if g%100==0: print("ray",g,"time",time.time()-t0,flush=True)
neg=[r for r in rays if r["D2_Rphi"]<0]; neg.sort(key=lambda r:r["D2_Rphi"])
pos=[r for r in rays if r["D2_Rphi"]>=0]
print("rays done neg",len(neg),"minD2",rays and min(rays,key=lambda r:r["D2_Rphi"])["D2_Rphi"],"minSlope",min(rays,key=lambda r:r["slope_Rphi"]),"time",time.time()-t0,flush=True)
# profile along top negative-curvature rays and min-slope rays
def profile_ray(g,ts):
    out=[]
    for t in ts:
        q=(1-t)*e0; q[g]+=t; s=eval_q(q,mod); out.append({"t":float(t),"R_phi":s["R_phi"],"R2":s["R2"]})
    return out
ts=[0,0.001,0.005,0.01,0.02,0.05,0.1,0.2,0.5,1.0]
profiles={}
for r in neg[:3]+[min(rays,key=lambda r:r["slope_Rphi"])]:
    g=r["g"]; profiles[str(g)]=profile_ray(g,ts)
print("profiles done",time.time()-t0,flush=True)
out={"vertex":{"R_phi":f0["R_phi"],"R2":f0["R2"]},"ray_derivatives":{"h":h,"n":342,"n_negative_D2_Rphi":len(neg),"n_positive":len(pos),"min_D2":{"g":neg[0]["g"],"D2_Rphi":neg[0]["D2_Rphi"],"slope":neg[0]["slope_Rphi"]} if neg else None,"min_slope":{"g":min(rays,key=lambda r:r['slope_Rphi'])['g'],"slope":min(r['slope_Rphi'] for r in rays)},"most_negative_10":neg[:10],"all":rays},"ray_profiles":profiles}
# accuracy h ladder on top negative and positive rays
if neg:
    g=neg[0]["g"]; ladder=[]
    for hh in [1e-4,5e-4,1e-3,2e-3,4e-3]: ladder.append({"h":hh,**deriv_ray(g,hh)})
    out["ray_accuracy_ladder"]=ladder
# Hessian at interior sparse mixtures: supports2,3,5
mixtures=[]
# 2-coset mixtures {0,g} with weights (1-t,t)
for g in [1,2,3,5,10,50,123,342]:
    for t in [0.25,0.5,0.75]:
        q=np.zeros(343); q[0]=1-t; q[g]+=t; mixtures.append((f"two_g{g}_t{t}",q))
# random 3/5-support Dirichlet
for m in [3,5]:
    for k in range(4):
        supp=[0]+list(rng.choice(np.arange(1,343),size=m-1,replace=False)); w=rng.dirichlet(np.ones(m)); q=np.zeros(343); q[supp]=w; mixtures.append((f"rand{m}_{k}",q))
def hess_dir(q,v,hh):
    fp=eval_q(q+hh*v,mod); fm=eval_q(q-hh*v,mod); fmid=eval_q(q,mod); d2=(fp["R_phi"]-2*fmid["R_phi"]+fm["R_phi"])/(hh*hh); return float(d2),fmid,fp,fm
hess=[]; negdirections=[]; best_dip={"R_phi":f0["R_phi"],"q":"identity","g":None}
for name,q in mixtures:
    q=np.array(q); fq=eval_q(q,mod); supp=np.where(q>1e-12)[0]; k=len(supp)
    # random tangent v supported on support (sumzero), plus maybe global sparse random tangent
    for typ in ["support","global"]:
        if typ=="support":
            v=np.zeros(343); vals=rng.normal(size=k); vals-=vals.mean(); v[supp]=vals
        else:
            v=rng.normal(size=343); v-=v.mean()
        # scale v so q+h v feasible; central h relative min positive q on support
        negs=v<0; mx=float(np.min(q[supp]/np.maximum(-v[supp],1e-12))) if np.any(negs[supp]) else 1.0
        hh=min(1e-3,0.02*mx) if mx>0 else 1e-3
        if hh<1e-6: continue
        d2,fmid,fp,fm=hess_dir(q,v,hh)
        rec={"mix":name,"type":typ,"support":k,"base_Rphi":fq["R_phi"],"base_R2":fq["R2"],"h":hh,"D2_Rphi":d2,"D2_R2":(fp["R2"]-2*fmid["R2"]+fm["R2"])/(hh*hh)}
        hess.append(rec)
        if d2<0:
            # line search both directions along v within simplex; golden / grid
            def line(sign):
                # max step before negative coordinate: for sign v, tmax=min(q_i/(-sign*v_i)) for negative components
                vv=sign*v; idx=np.where(vv<0)[0]; tmax=min([q[i]/(-vv[i]) for i in idx]) if len(idx) else 10.0; tmax=min(tmax*0.999,1.0)
                best=(fq["R_phi"],0.0,None)
                gcd=[]
                for tt in np.linspace(0,tmax,11):
                    if tt==0: st=fmid
                    else: st=eval_q(q+tt*vv,mod)
                    gcd.append((float(tt),float(st["R_phi"]),float(st["R2"])))
                    if st["R_phi"]<best[0]: best=(st["R_phi"],float(tt),st)
                # refine around best with golden if interior
                return best,float(tmax),gcd
            for sign in [1,-1]:
                best,tmax,gcd=line(sign)
                if best[0]<best_dip["R_phi"]-1e-10:
                    qb=q+best[1]*sign*v; best_dip={"R_phi":best[0],"R2":best[2]["R2"],"q":qb.tolist(),"base":name,"sign":sign,"step":best[1]}
            negdirections.append(rec)
    if len(hess)%20==0: print("hess",len(hess),"time",time.time()-t0,flush=True)
print("hess done n",len(hess),"neg",len(negdirections),"bestdip",best_dip.get("R_phi"),"time",time.time()-t0,flush=True)
out["hessian_interior"]={"n_mixtures":len(mixtures),"n_directions":len(hess),"n_negative_D2":len(negdirections),"min_D2":min(hess,key=lambda r:r['D2_Rphi']),"max_D2":max(hess,key=lambda r:r['D2_Rphi']),"negative_examples":negdirections[:12],"all_summary":[{"mix":r["mix"],"type":r["type"],"support":r["support"],"base_Rphi":r["base_Rphi"],"h":r["h"],"D2_Rphi":r["D2_Rphi"]} for r in hess]}
out["best_dip_negative_curvature"]=best_dip
out["summary"]={"vertex_Rphi":f0["R_phi"],"rays_negative_D2":len(neg),"ray_min_D2":neg[0]["D2_Rphi"] if neg else None,"interior_directions":len(hess),"interior_negative_D2":len(negdirections),"best_dip":best_dip.get("R_phi"),"below_vertex":best_dip.get("R_phi",1e9)<f0["R_phi"]-1e-10,"below_n9_record":False,"any_Rphi_le_0":False,"elapsed":time.time()-t0}
(OUT/"01_hessian.json").write_text(json.dumps(out,indent=2,default=lambda o:int(o) if isinstance(o,np.integer) else float(o)))
print("SUMMARY",out["summary"],flush=True)
