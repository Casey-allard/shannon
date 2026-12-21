"""Phase 14: compute sequential conditional rows q_i, C_i, phi(C_i), R_phi
for u1 face vertices/LP points/mixtures/products and s=.6 candidates."""
import itertools, json, math, re, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
for par in [HERE]+list(HERE.parents):
    if (par/"PLAN.md").exists() and (par/"research").exists(): ROOT=par; break
u=1.0/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log; ln7=ln(7)

def W1(s):
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W
def build_W(n,s):
    W=W1(s)
    for _ in range(n-1): W=np.kron(W,W1(s))
    return W

phi_cache={}
def phi(C):
    if C<=1.0/7+1e-14: return ln7
    if C>=1-1e-14: return 0.0
    key=round(C,14)
    if key in phi_cache: return phi_cache[key]
    best=float('inf')
    for m in range(1,8):
        if m*C < 1-1e-12: continue
        if m==1: continue
        for k in range(1,m): # k atoms at b>a, m-k at a
            d2=(m*C-1.0)/(k*(m-k))
            if d2 < -1e-12: continue
            d=math.sqrt(max(0.0,d2)); a=(1.0-k*d)/m; b=a+d
            if a< -1e-12 or b>1+1e-12: continue
            a=max(a,0.0); b=min(b,1.0)
            H=0.0
            if k>0 and b>0: H-=k*b*ln(b)
            if m-k>0 and a>0: H-=(m-k)*a*ln(a)
            if H<best: best=H
    if best==float('inf'): best=-ln(C) # fallback (should not happen)
    phi_cache[key]=best
    return best

def rphi(p,n,s,kind=""):
    p=np.maximum(np.asarray(p,float),0); p/=p.sum(); N=7**n
    W=build_W(n,s); m=float(p@(W@p))
    # Lambda via derivative operator
    D1=np.zeros((7,7))
    for i in range(7): D1[i,(i+1)%7]=s; D1[i,(i-1)%7]=s
    Msum=np.zeros_like(W)
    for site in range(n):
        mats=[D1 if j==site else W1(s) for j in range(n)]
        M=mats[0]
        for j in range(1,n): M=np.kron(M,mats[j])
        Msum+=M
    E=float(p@(Msum@p))/m; Lam=E/n
    target=n*Lam*ln(1/s)
    # rows K_x on support y
    supp=np.where(p>1e-13)[0]
    ps={int(x):float(p[x]) for x in supp}
    # convert states to coord tuples
    def digits(x): return tuple((x//(7**(n-1-t)))%7 for t in range(n))
    ws_cache={}
    def Wrow(x):
        if x in ws_cache: return ws_cache[x]
        dx=digits(x); out={}
        for y in supp:
            dy=digits(y); a=0; ok=True
            for t in range(n):
                d=(dy[t]-dx[t])%7
                if d==0: pass
                elif d in (1,6): a+=1
                else: ok=False; break
            if ok:
                out[int(y)]=float(p[y])*W[x,y]  # p_y W_xy (K numerator)
        ws_cache[x]=out; return out
    # per-level sums
    EH_i=[0.0]*n; Ephi_i=[0.0]*n; EC_i=[0.0]*n; H_i_list=[]; C_ranges=[[float('inf'),-float('inf')] for _ in range(n)]
    HY=0.0
    for x in supp:
        px=float(p[x]); wx=Wrow(x); rowsum=sum(wx.values())
        if rowsum<=0: continue
        # row distribution over y
        row={y: w/rowsum for y,w in wx.items()}
        Hx=-sum(v*ln(v) for v in row.values() if v>0); HY+=px*Hx
        # prefix recursion: prefix -> ABSOLUTE conditional probability (sum row_y over prefix)
        prefixes={():1.0}
        for i in range(n):
            nxt={}
            for pref,wpref in prefixes.items():
                if wpref<=0: continue
                groups={}
                for y,v in row.items():
                    di=digits(y)
                    if i==0 or di[:i]==pref:
                        groups[di[i]]=groups.get(di[i],0.0)+v
                tot=sum(groups.values())
                if tot<=0: continue
                qv={a:val/tot for a,val in groups.items() if val>0}
                Hq=-sum(val*ln(val) for val in qv.values() if val>0)
                C=sum(val*val for val in qv.values())
                # wpref is absolute probability of prefix; groups sum should equal wpref
                ww=wpref
                EH_i[i]+=px*ww*Hq
                Ephi_i[i]+=px*ww*phi(C)
                EC_i[i]+=px*ww*C
                H_i_list.append(Hq); C_ranges[i][0]=min(C_ranges[i][0],C); C_ranges[i][1]=max(C_ranges[i][1],C)
                if i<n-1:
                    for a,val in groups.items():
                        key=pref+(a,); nxt[key]=nxt.get(key,0.0)+val
            prefixes=nxt
    Ephi=sum(Ephi_i); EH=sum(EH_i); EC=sum(EC_i)
    R=Ephi-target
    return {"kind":kind,"n":n,"s":s,"m":m,"Lambda":Lam,"target_nLambda_ln1_s":target,
            "EH":EH,"Ephi":Ephi,"loss_EH_minus_Ephi":EH-Ephi,
            "gap_EH_minus_target":EH-target,"R_phi":R,"R_phi_over_n":R/n,
            "E_C_levels":EC_i,"Ephi_levels":Ephi_i,"EH_levels":EH_i,
            "C_ranges":C_ranges,"min_Hq_level":min(H_i_list) if H_i_list else None,
            "max_Hq_level":max(H_i_list) if H_i_list else None,
            "Hq_values_count":len(H_i_list),"support":len(supp),
            "R_le_0":bool(R<=0)}

out={"u1":u,"theta":theta,"points":[]}
def add(p,n,s,kind): 
    st=rphi(p,n,s,kind); out["points"].append(st); return st
# p1 exact n1 min-H vertex
W=W1(u); A=W-(1/theta)*np.ones((7,7)); U,sv,Vt=np.linalg.svd(A); null=Vt[np.sum(sv>1e-10):].T
p0=np.ones(7)/7; d=null.shape[1]; Csum=np.ones(7)@null; uu,ss,vv=np.linalg.svd(Csum.reshape(1,d)); Bf=null@vv[np.sum(ss>1e-12):].T; fdim=Bf.shape[1]
p1=None; best=None
for Z in itertools.combinations(range(7),fdim):
    Zl=list(Z)
    if fdim>0:
        if np.linalg.matrix_rank(Bf[Zl,:])<fdim: continue
        t=np.linalg.solve(Bf[Zl,:],-p0[Zl]); pp=p0+Bf@t
    else: pp=p0.copy()
    if pp.min()>-1e-10:
        pp=np.maximum(pp,0); pp/=pp.sum(); H=float(-np.sum(pp[pp>0]*np.log(pp[pp>0])))
        if best is None or H<best: best=H; p1=pp
# p2
n2dat=json.loads((ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json").read_text())
cand2u=min(n2dat,key=lambda e:abs(e["s"]-u)); p2=np.array(cand2u["p"],float); p2/=p2.sum()
def kron(*arrs):
    r=arrs[0]
    for a in arrs[1:]: r=np.kron(r,a)
    return r
for kind,p,n in [("p1",p1,1),("p2",p2,2),("p1^2",kron(p1,p1),2),("p1^3",kron(p1,p1,p1),3),("p1_x_p2",kron(p1,p2),3),("uniform_n1",np.ones(7)/7,1),("uniform_n2",np.ones(49)/49,2),("uniform_n3",np.ones(343)/343,3)]:
    st=add(p,n,u,kind); print(kind,"R=%.8f Ephi=%.8f target=%.8f EH=%.8f gap=%.8f"%(st["R_phi"],st["Ephi"],st["target_nLambda_ln1_s"],st["EH"],st["gap_EH_minus_target"]),flush=True)
# hyperplane n3 u1
for k in [(1,2,3)]:
    p=np.array([1/49 if sum(k[t]*((x//(7**(2-t)))%7) for t in range(3))%7==0 else 0.0 for x in range(343)])
    st=add(p,3,u,"hyperplane_n3"); print("H n3 u1 R=%.8f"%st["R_phi"],flush=True)
# n2 LP vertices and mixtures
W2=build_W(2,u); N=49; Aeq=np.vstack([W2,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-2)),[1.0]])
rng=np.random.default_rng(1414); pts2=[]
for t in range(30):
    rr=linprog(rng.normal(size=N),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if rr.success:
        pp=np.maximum(rr.x,0); pp/=pp.sum()
        if np.max(np.abs(W2@pp-theta**(-2)))<1e-7: pts2.append(pp)
for j,pp in enumerate(pts2): add(pp,2,u,f"n2_LP_{j}")
# n3 LP vertices + mixtures
W3=build_W(3,u); N=343; Aeq=np.vstack([W3,np.ones((1,N))]); beq=np.concatenate([np.full(N,theta**(-3)),[1.0]])
rng=np.random.default_rng(1515); pts3=[]
for t in range(15):
    rr=linprog(rng.normal(size=N),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method="highs")
    if rr.success:
        pp=np.maximum(rr.x,0); pp/=pp.sum()
        if np.max(np.abs(W3@pp-theta**(-3)))<1e-7: pts3.append(pp)
for j,pp in enumerate(pts3): add(pp,3,u,f"n3_LP_{j}")
# random convex mixtures of p2/p1^2 (n2) and n3 face points (p1^3,p1xp2,H,LP pts)
n2base=[p2,kron(p1,p1)]+pts2[:8]
for t in range(10):
    k=int(rng.integers(2,5)); idx=rng.choice(len(n2base),size=k,replace=False); w=rng.dirichlet(np.ones(k)); pp=sum(w[j]*n2base[idx[j]] for j in range(k)); add(pp,2,u,f"n2_mix_{t}")
n3base=[kron(p1,p1,p1),kron(p1,p2),np.array([1/49 if sum([1,2,3][tt]*((x//(7**(2-tt)))%7) for tt in range(3))%7==0 else 0.0 for x in range(343)])]+pts3[:6]
for t in range(8):
    k=int(rng.integers(2,5)); idx=rng.choice(len(n3base),size=k,replace=False); w=np.random.default_rng(2000+t).dirichlet(np.ones(k)); pp=sum(w[j]*n3base[idx[j]] for j in range(k)); add(pp,3,u,f"n3_mix_{t}")
# s=.6 candidates
s6=0.6
# p* at .6 from n3_minimizers grid
n3m=json.loads((ROOT/"research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/n3_minimizers.json").read_text())
gp=next((g for g in n3m["grid"] if abs(g["s"]-s6)<1e-12),None)
if gp is not None:
    add(np.array(gp["p"],float),3,s6,"pstar_n3_s0.6")
# n2 S20 at .6
cand20=min(n2dat,key=lambda e:abs(e["s"]-s6)); add(np.array(cand20["p"],float),2,s6,"n2_S20_s0.6")
# S62/S65 KKT supports from W6_C1.md, solve W_SS p=m1 at s=.6
w6=(ROOT/"research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6/W6_C1.md").read_text()
S62=json.loads(re.search(r'\*\*C1<0 support `S_62`.*?\n\n`(\[.*?\])`',w6,re.S).group(1))
S65=json.loads(re.search(r'\*\*`C1>0, Theta<0` support `S_65`.*?\n\n`(\[.*?\])`',w6,re.S).group(1))
W6=build_W(3,s6)
for name,sup in [("S62",S62),("S65",S65)]:
    sup=list(sup); k=len(sup); Wss=W6[np.ix_(sup,sup)]
    A=np.zeros((k+1,k+1)); b=np.zeros(k+1); A[:k,:k]=Wss; A[:k,k]=-1; A[k,:k]=1; b[k]=1
    try:
        sol=np.linalg.solve(A,b); ps=sol[:k]; mm=sol[k]
        pp=np.zeros(343); pp[sup]=np.maximum(ps,0); pp/=pp.sum()
        st=add(pp,3,s6,f"{name}_s0.6"); print(name,"KKT minp %.3g R=%.8f"%(ps.min(),st["R_phi"]),flush=True)
    except Exception as e: print(name,"solve fail",e,flush=True)
# summarize
def minrow(n=None,s=None):
    rows=[r for r in out["points"] if (n is None or r["n"]==n) and (s is None or abs(r["s"]-s)<1e-12)]
    return min(rows,key=lambda r:r["R_phi"]) if rows else None
out["summary"]={"total_points":len(out["points"]),"any_R_le_0":any(r["R_le_0"] for r in out["points"]),
 "min_R_overall":minrow(),"min_R_by_n":{str(n):minrow(n=n) for n in [1,2,3]},
 "min_R_u1":minrow(s=u),"min_R_s0.6":minrow(s=s6),
 "min_R_by_n_and_s":{f"n{n}_s{s}":minrow(n=n,s=s) for n in [1,2,3] for s in [u,s6] if minrow(n=n,s=s) is not None}}
(OUT/"01_rphi_search.json").write_text(json.dumps(out,indent=2,default=str))
print("SUMMARY anyR<=0",out["summary"]["any_R_le_0"],"min entries",{k:(v["kind"],v["R_phi"]) if v else None for k,v in out["summary"]["min_R_by_n_and_s"].items()},flush=True)
