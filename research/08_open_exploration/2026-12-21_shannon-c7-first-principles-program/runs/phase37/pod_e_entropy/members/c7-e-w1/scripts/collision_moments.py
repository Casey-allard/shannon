#!/usr/bin/env python3
"""Phase-22: exact collision moments E C_i,E C_i^2,Var(C_i),Cov(C_i,C_j),
E[(1-C_i)^k] up to K=8 via full prefix-tree leaf enumeration; Taylor
truncation lower bounds T_K=sum_i sum_{j=1}^K E[(1-C_i)^j]/j - target."""
import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import OUT, U1, THETA, states, pstar_numpy, tensor_W
from bellman_lp import digits_support, row_pairs_vec

def solve_support(n,s,Sl):
    W=tensor_W(s,n); k=len(Sl); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W[np.ix_(Sl,Sl)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    sol=np.linalg.solve(M,b); pp=np.zeros(7**n); pp[Sl]=sol[:k]; return pp,float(sol[k])

def moments(p,s,n,m,K=8):
    p=np.asarray(p,float); p=p/p.sum(); st,S,coords=digits_support(n,p)
    EC=np.zeros(n); EC2=np.zeros(n); EK=np.zeros((n,K)); ECC=np.zeros((n,n)); leaves=0; E=0.0; Wsum=0.0
    for x in S:
        xd=np.array(st[x]); raw=row_pairs_vec(xd,coords,p,S,s,n,m); pairs=[(yd,k) for yd,k,a,y in raw]
        if not pairs: continue
        E+=p[x]*sum(k*a for _,k,a,_ in raw); px=p[x]
        def walk(ps,depth,prodq,Cvals):
            nonlocal leaves,E,EC,EC2,EK,ECC,Wsum
            if depth==n:
                w=px*prodq; leaves+=1; Wsum+=w
                for i in range(n):
                    c=Cvals[i]; EC[i]+=w*c; EC2[i]+=w*c*c
                    y=1.0-c; term=1.0
                    for k in range(K): term*=y; EK[i,k]+=w*term
                    for j in range(n): ECC[i,j]+=w*c*Cvals[j]
                return
            groups={}
            for yd,k in ps:
                z=yd[depth]; groups[z]=groups.get(z,0.0)+k
            den=sum(groups.values())
            if den<=1e-300: return
            qz={z:v/den for z,v in groups.items()}; C=sum(v*v for v in qz.values())
            for z,v in qz.items():
                sub=[(yd,k) for yd,k in ps if yd[depth]==z]
                walk(sub,depth+1,prodq*v,Cvals+(C,))
        walk(pairs,0,1.0,())
    target=E*math.log(1/s); Lam=E/n; var=EC2-EC*EC; cov=ECC-np.outer(EC,EC)
    RJ=float(np.sum(-np.log(EC))-target)
    Tsum=np.cumsum(EK.sum(axis=0)); TK=[float(Tsum[k-1]/k-target) for k in range(1,K+1)]  # wrong indexing: sum_{j<=k} E[...] / j
    # correct T_K = sum_{j=1}^K (sum_i E[(1-C_i)^j])/j - target
    Tcorrect=[]; acc=0.0
    for k in range(1,K+1):
        acc+=float(EK[:,k-1].sum())/k; Tcorrect.append(acc-target)
    T2_mv=float(np.sum((1-EC)+0.5*(var+(1-EC)**2))-target)
    Tmean=[]; accm=0.0
    for k in range(1,K+1):
        accm+=float(np.sum((1-EC)**k))/k; Tmean.append(accm-target)
    return dict(TK_mean=Tmean,T1_mean_over_RJ=float(Tmean[0]-RJ),name=None,n=n,s=float(s),m=m,Lambda=Lam,E=E,target=target,leaves=leaves,weight_sum=Wsum,EC=EC.tolist(),EC2=EC2.tolist(),Var=var.tolist(),Cov=cov.tolist(),corr=(cov/np.sqrt(np.outer(var,var))).tolist() if np.all(var>0) else None,
                E_one_minus_C_k=EK.tolist(),RJ=RJ,TK=Tcorrect,T2_meanvar_lower=T2_mv,
                T2_minus_T1=float(Tcorrect[1]-Tcorrect[0]))

def main():
    u=U1; den=5-u-u*u; p1=np.zeros(7); p1[0]=1/den; p1[1]=p1[2]=(1-u)/den; p1[3]=1/den; p1[5]=(1-u*u+u)/den
    # fix p1[5] same formula (1+u-u^2)/den
    p1[5]=(1+u-u*u)/den
    with open(OUT/'n2_minimizers.json') as f: J2=json.load(f)
    p2=np.array([o for o in J2 if abs(o['s']-u)<1e-12][0]['p']); m2=[o for o in J2 if abs(o['s']-u)<1e-12][0]['m']
    p2s6=np.array([o for o in J2 if abs(o['s']-.6)<1e-12][0]['p']); m2s6=[o for o in J2 if abs(o['s']-.6)<1e-12][0]['m']
    S=states(3); Hidx=[i for i,x in enumerate(S) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
    S62=[3,18,20,29,30,34,38,39,43,48,54,57,59,64,67,73,74,98,108,117,118,127,131,132,137,139,140,142,143,152,162,171,176,178,193,194,196,205,207,214,216,218,229,231,240,258,266,268,275,276,278,280,290,292,295,300,302,305,307,310,319,337]
    S65=[10,20,22,23,29,30,34,39,43,45,48,54,57,59,61,64,73,74,79,98,108,117,118,127,131,132,137,139,140,142,152,162,171,172,176,178,193,194,196,205,207,214,216,227,229,231,240,258,266,268,275,276,278,280,281,283,290,292,300,301,302,304,306,319,337]
    pS62,mS62=solve_support(3,.6,S62); pS65,mS65=solve_support(3,.6,S65)
    pts=[('p1',p1,u,1,THETA**-1),('p1^2',np.kron(p1,p1),u,2,THETA**-2),('p2',p2,u,2,m2),('n2 S20',p2s6,.6,2,m2s6),
         ('p1^3',np.kron(p1,np.kron(p1,p1)),u,3,THETA**-3),('p1xp2',np.kron(p1,p2),u,3,THETA**-1*m2),('H u1',pH,u,3,THETA**-3),('H s=.6',pH,.6,3,179/6125),
         ('uniform n3',np.ones(343)/343,u,3,((1+2*u)/7)**3),('S62',pS62,.6,3,mS62),('S65',pS65,.6,3,mS65),('p*',pstar_numpy(),.6,3,2218112/77998197),
         ('p1^4',np.kron(np.kron(p1,p1),np.kron(p1,p1)),u,4,THETA**-4),('p2^2',np.kron(p2,p2),u,4,m2*m2),('S20^2',np.kron(p2s6,p2s6),.6,4,m2s6*m2s6)]
    out=[]
    for name,p,s,n,m in pts:
        print('moments',name,flush=True); t0=time.time(); r=moments(p,s,n,m); r['name']=name; r['wall']=round(time.time()-t0,1); out.append(r)
        print('  RJ',round(r['RJ'],6),'EC',[round(x,6) for x in r['EC']],'Var',[round(x,6) for x in r['Var']],'T1..T4',[round(x,6) for x in r['TK'][:4]],'TK_min_positive',next((k+1 for k,v in enumerate(r['TK']) if v>0),None),flush=True)
    with open(OUT/'collision_moments.json','w') as f: json.dump(dict(rows=out,K=8,note='TK=sum_{j=1}^K sum_i E[(1-C_i)^j]/j - target; R_J>=TK, equality K->inf. T2_meanvar=T2 exact using mean+variance.'),f,indent=1)
    print('wrote')
if __name__=='__main__': main()
