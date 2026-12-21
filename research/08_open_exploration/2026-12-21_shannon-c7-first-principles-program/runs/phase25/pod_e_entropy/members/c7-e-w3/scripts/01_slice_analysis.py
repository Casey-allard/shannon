#!/usr/bin/env python3
"""Phase 25 (c7-e-w3): first/last slices of known u1 candidates; face membership and R_J/R2."""
import ast,json,math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; CAMPAIGN=HERE.parents[5]
LOW=CAMPAIGN.parents[0]/"2026-12-18_m3-low-branch-search/checks/c1_exact_check.py"
U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); LN=math.log(1/U1)
def mat(s):
    M=np.zeros((7,7))
    for i in range(7):M[i,i]=1;M[i,(i+1)%7]=s;M[i,(i-1)%7]=s
    return M
def tensorW(n,s=U1):
    W=np.array([[1.0]])
    for _ in range(n):W=np.kron(W,mat(s))
    return W
def adj(n):
    A1=mat(1)-np.eye(7); A=np.zeros((7**n,7**n))
    for ax in range(n):
        term=np.array([[1.0]])
        for j in range(n):term=np.kron(term,A1 if j==ax else np.ones((7,7)))
        A+=term
    return A

def evaluate(p,s,n):
    p=np.asarray(p,float); p/=p.sum(); W=tensorW(n,s); A=adj(n); m=float(p@(W@p)); Ea=float(p@((A*W)@p))/m; target=Ea*math.log(1/s)
    EC=[]
    for i in range(n):EC.append(0.0)
    # full sequential exact by row K
    for x in range(7**n):
        px=p[x]
        if px<=1e-16: continue
        K=(p*W[x,:]/m).reshape((7,)*n)
        masses=[]
        for i in range(n+1):
            axes=tuple(range(i,n)); mm=K.sum(axis=axes) if axes else K; masses.append(np.asarray(mm).reshape(7**i))
        for i in range(n):
            mi=masses[i]; mi1=masses[i+1].reshape(7**i,7); c=0.0
            for pre in range(7**i):
                if mi[pre]>1e-300:
                    qv=mi1[pre]/mi[pre]; c+=mi[pre]*float(np.sum(qv*qv))
            EC[i]+=px*c
    z=[1-v for v in EC]; RJ=float(sum(-math.log(v) for v in EC)-target); R2=None
    # R2 via E[-lnC] separately
    R2v=0.0
    for x in range(7**n):
        px=p[x]
        if px<=1e-16: continue
        K=(p*W[x,:]/m).reshape((7,)*n); masses=[]
        for i in range(n+1):
            axes=tuple(range(i,n)); mm=K.sum(axis=axes) if axes else K; masses.append(np.asarray(mm).reshape(7**i))
        for i in range(n):
            mi=masses[i]; mi1=masses[i+1].reshape(7**i,7)
            for pre in range(7**i):
                if mi[pre]>1e-300:
                    qv=mi1[pre]/mi[pre]; c=float(np.sum(qv*qv)); R2v+=px*mi[pre]*(-math.log(c))
    R2v-=target
    B1=float(sum(z)-target); B2=float(sum(zz+zz*zz/2 for zz in z)-target)
    return dict(R_J=RJ,R2=R2v,B1=B1,B2=B2,EC=EC,target=target,m=m,Ea=Ea)

# candidates
su=U1; den=5-su-su*su; a=1/den;b=(1-su)/den;c=(1+su-su*su)/den
p1=np.zeros(7); p1[[0,1,2,3,5]]=[a,b,b,a,c]
with open(CAMPAIGN/"runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json") as f:n2rows=json.load(f)
p2=np.array([r for r in n2rows if abs(r["s"]-U1)<1e-12][0]["p"],float);p2/=p2.sum()
Hidx=np.array([x0*49+x1*7+x2 for x0 in range(7) for x1 in range(7) for x2 in range(7) if (x0+2*x1+3*x2)%7==0])
pH=np.zeros(343);pH[Hidx]=1/49
tree=ast.parse(LOW.read_text());vals={}
for node in tree.body:
 if isinstance(node,ast.Assign) and len(node.targets)==1 and isinstance(node.targets[0],ast.Name) and node.targets[0].id in ("S62","S65","S87","N87"):vals[node.targets[0].id]=ast.literal_eval(node.value)
pstar=np.zeros(343)
for i,ni in zip(vals["S87"],vals["N87"]):pstar[i]=ni/623985576.0
W3_6=tensorW(3,0.6);pS={}
for nm in ["S62","S65"]:
 supp=vals[nm];k=len(supp);WS=W3_6[np.ix_(supp,supp)]
 sol=np.linalg.solve(np.block([[WS,-np.ones((k,1))],[np.ones((1,k)),np.zeros((1,1))]]),np.r_[np.zeros(k),1.0])
 pp=np.zeros(343);pp[supp]=sol[:k];pS[nm]=pp
cases=[("p1_n1",p1,U1,1),("p2_n2",p2,U1,2),("p1^2",np.kron(p1,p1),U1,2),("p1^3",np.kron(np.kron(p1,p1),p1),U1,3),("p1xp2",np.kron(p1,p2),U1,3),("H_n3",pH,U1,3),("uniform_n3",np.ones(343)/343,U1,3),("S62",pS["S62"],0.6,3),("S65",pS["S65"],0.6,3),("pstar",pstar,0.6,3)]

def slices(p,n,order="first"):
    p=np.asarray(p,float); arr=p.reshape((7,)*n); sl=[]
    for av in range(7):
        if order=="first":
            sub=arr[av] if n>1 else np.array([arr[av]])
        else:
            sub=np.take(arr,av,axis=n-1) if n>1 else np.array([arr[av]])
        w=float(np.sum(sub)); pp=(np.asarray(sub).reshape(-1)/w) if w>1e-15 else None
        sl.append((av,w,pp))
    return sl

rows=[]
for nm,p,s,n in cases:
    r=evaluate(p,s,n)
    S=dict(name=nm,n=n,s=s,full={k:r[k] for k in ("R_J","R2","B1","B2","EC","target")},slices={})
    for order in ["first","last"]:
        if n==1 and order=="last": continue
        ss=[]
        for av,w,pp in slices(p,n,order):
            if pp is None: ss.append(dict(a=av,mass=w,face=None));continue
            m=n-1; Wm=tensorW(m,s); res=float(np.max(np.abs(Wm@pp-1/TH**m))) if m>0 else float(abs(pp[0]-1))
            energy=float(pp@(Wm@pp)) if m>0 else 1.0
            rv=evaluate(pp,s,m) if m>=1 else dict(R_J=0,R2=0,B1=0,B2=0)
            ss.append(dict(a=av,mass=w,support=int(np.sum(pp>1e-10)),face_residual=res,energy=energy,face=bool(res<1e-7),R_J=rv["R_J"],R2=rv["R2"],B1=rv["B1"],B2=rv["B2"],EC=rv.get("EC")))
        S["slices"][order]=ss
    rows.append(S)
    nf_first=sum(1 for z in S["slices"]["first"] if z.get("face") is False)
    nf_last=sum(1 for z in S["slices"]["last"] if z.get("face") is False) if n>1 else None
    print("%-12s n%d full RJ %.6f | first nonface %s/%s maxres %.3g; last nonface %s maxres %.3g"%(nm,n,r["R_J"],nf_first,sum(1 for z in S["slices"]["first"] if z.get("face") is not None),max([z.get("face_residual",0) for z in S["slices"]["first"] if z.get("face_residual") is not None]+[0]),nf_last,max([z.get("face_residual",0) for z in S["slices"]["last"] if z.get("face_residual") is not None]+[0]) if n>1 else -1))
# print detailed H and p2
for nm in ["H_n3","p2_n2","p1xp2"]:
    S=[x for x in rows if x["name"]==nm][0]
    print("\nDETAIL",nm)
    for order in S["slices"]:
        for z in S["slices"][order]:
            if z.get("face") is None: continue
            print(order,"a",z["a"],"mass %.5f"%z["mass"],"supp",z["support"],"res %.4g"%z["face_residual"],"energy %.6f vs %.6f"%(z["energy"],1/TH**(S["n"]-1)),"face",z["face"],"RJ %.6f R2 %.6f"%(z["R_J"],z["R2"]))
out=dict(rows=rows,theta=TH,u1=U1,facenote="face membership in P_{n-1}: max |W_{n-1}p_a-theta^{-(n-1)}1|<1e-7 and energy=theta^{-(n-1)} (m constant). For n=1 P0 trivial.")
with open(OUT/"01_slices.json","w") as f:json.dump(out,f,indent=1)
