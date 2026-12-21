#!/usr/bin/env python3
"""Independent audit of R_rep: actual E_q[prod_i C_i] vs candidate E_q[sum_y K_x(y)^2],
R_rep=-ln EZ - n Lambda ln(1/s), R2=E[-ln Z]-target, Jensen R_rep<=R2.
Tests p1(n1), p2(n2), H(n3 u1), H(n3 s=.6), uniform n1-3."""
import itertools, math, json, numpy as np
P=7; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
def Wmat(s):
    W=np.zeros((7,7))
    for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
    return W
def compute(name,n,s,p):
    p=np.array(p,dtype=float); N=7**n
    W=np.array([[1.0]]); M=Wmat(s)
    for _ in range(n): W=np.kron(W,M)
    m=float(p@W@p); L=-math.log(m)
    K=np.zeros((N,N)); q=np.zeros((N,N))
    for x in range(N):
        if p[x]>1e-15:
            row=p*W[x]/m; K[x]=row; q[x]=p[x]*row
    states=[tuple(t) for t in itertools.product(range(P),repeat=n)]
    # E[Z] actual: for each x,y with q>0, product over i of C_i(x,y_<i)
    # Precompute C_i(x,prefix)
    Cvals={}
    for i in range(n):
        for x in range(N):
            if p[x]<=1e-15: continue
            for pref in itertools.product(range(P),repeat=i):
                vals=[0.0]*P
                for y in range(N):
                    if states[y][:i]==pref:
                        vals[states[y][i]]+=K[x,y]
                Z=sum(vals)
                if Z>0:
                    C=sum((v/Z)**2 for v in vals); Cvals[(i,x,pref)]=C
    EZ=0.0; ElogZ=0.0
    for x in range(N):
        for y in range(N):
            if q[x,y]<=0: continue
            st=states[y]; z=1.0
            for i in range(n): z*=Cvals[(i,x,st[:i])]
            EZ+=q[x,y]*z; ElogZ+=q[x,y]*(-math.log(z))
    candidate=float(np.sum(p[:,None]*(p[None,:]**2)*W**2)/m**2)
    # E_q[sum_y K_x(y)^2] = candidate
    Ea=0.0
    for x in range(N):
        sx=states[x]
        for y in range(N):
            if q[x,y]<=0: continue
            sy=states[y]; a=sum(1 for j in range(n) if (sy[j]-sx[j])%P in (1,6))
            Ea+=q[x,y]*a
    Lambda=Ea/n; target=n*Lambda*math.log(1/s)
    Rrep=-math.log(EZ)-target; R2=ElogZ-target
    return {"name":name,"n":n,"s":s,"m":m,"H2?":None,"EZ_actual":EZ,"candidate_m^{-2}sum p_x p_y^2 W^2":candidate,"diff_actual_minus_candidate":EZ-candidate,"identity_holds":bool(abs(EZ-candidate)<1e-10),
            "Lambda":Lambda,"target":target,"R_rep":Rrep,"R2":R2,"Jensen_gap_R2_minus_Rrep":R2-Rrep,"Rrep_le_R2":bool(Rrep<=R2+1e-12),"EZ_positive":bool(EZ>0)}
# p1
a1=1/(5-u1-u1*u1); b1=(1-u1)/(5-u1-u1*u1); c1=(1+u1-u1*u1)/(5-u1-u1*u1)
p1=np.zeros(7); p1[[0,1,2,3,5]]=[a1,b1,b1,a1,c1]
# p2 from phase9 n2
n2=json.load(open("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json"))
p2=np.array(n2[0]['p'],dtype=float); p2=np.where(p2<0,0,p2); p2/=p2.sum()
# H
Hstates=[x for x in itertools.product(range(P),repeat=3) if (x[0]+2*x[1]+3*x[2])%P==0]; Hset=set(Hstates); pH=[1/49 if x in Hset else 0.0 for x in itertools.product(range(P),repeat=3)]
rows=[]
rows.append(compute("p1",1,u1,p1)); rows.append(compute("p2",2,u1,p2)); rows.append(compute("H n3 u1",3,u1,pH)); rows.append(compute("H n3 s=.6",3,.6,pH))
for n in (1,2,3): rows.append(compute(f"uniform n{n}",n,u1,[1/7**n]*(7**n)))
print(json.dumps({"rows":rows,"min_Rrep":min(r["R_rep"] for r in rows),"any_negative":any(r["R_rep"]<=0 for r in rows)},indent=2))
