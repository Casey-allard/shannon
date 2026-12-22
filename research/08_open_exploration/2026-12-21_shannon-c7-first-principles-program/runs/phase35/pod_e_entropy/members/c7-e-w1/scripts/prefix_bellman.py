#!/usr/bin/env python3
"""Phase-19: exact prefix tree for q; M(u)=E[prod_{j=1}^k C_{i+j}|u]/D with
D=exp(-k Lambda ln(1/s)-kc), c=.02708374, k=min(3,n); path-probability analogue
N(u)=E[prod q_{i+j}(Y_{i+j})|u]/D. Reports all positive-probability prefixes."""
import sys, os, json, math, itertools, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, OUT, U1, THETA, states, pstar_numpy
c=0.0812512110886527/3.0  # = .02708373702955, exact H R_full/3 (brief .02708374 rounded)

def row_pairs(x,p,s,n,m,st):
    xd=st[x]; pairs=[]
    for off in itertools.product((0,1,-1),repeat=n):
        yd=tuple((xd[i]+off[i])%7 for i in range(n)); y=0
        for v in yd: y=y*7+v
        py=p[y]
        if py<=1e-15: continue
        a=sum(1 for o in off if o!=0)
        pairs.append((yd,py*(s**a)/m,a))
    return pairs

def calc_MN(pairs,depth,k):
    if k==0: return 1.0,1.0
    groups={}
    for yd,kk,a in pairs:
        z=yd[depth]; groups[z]=groups.get(z,0.0)+kk
    den=sum(groups.values())
    if den<=1e-300: return 0.0,0.0
    qz={z:v/den for z,v in groups.items()}
    C=sum(v*v for v in qz.values())
    if k==1: return C,C
    sumM=0.0; sumN=0.0
    for z,v in qz.items():
        if v<=0: continue
        sub=[(yd,kk,a) for yd,kk,a in pairs if yd[depth]==z]
        cm,cn=calc_MN(sub,depth+1,k-1)
        sumM+=v*cm; sumN+=v*v*cn
    return C*sumM, sumN

def eval_candidate(name,p,s,n,m,kind=''):
    p=np.asarray(p,float); p=p/p.sum(); st=states(n); k=min(3,n)
    S=[i for i,v in enumerate(p) if v>1e-14]
    rows=[(x,row_pairs(x,p,s,n,m,st)) for x in S]
    E=0.0
    for x,pairs in rows: E+=p[x]*sum(kk*a for _,kk,a in pairs)
    Lam=E/n; D=math.exp(-k*Lam*math.log(1/s)-k*c)
    records=[]; exceed=[]; t0=time.time(); maxd=max(0,n-k)
    for x,pairs in rows:
        den0=sum(kk for _,kk,_ in pairs); px=p[x]
        def explore(prefix,pairs,den,depth):
            cm,cn=calc_MN(pairs,depth,k)
            rM=cm/D; rN=cn/D; w=px*den
            rec=dict(x=int(x),prefix=[int(v) for v in prefix],depth=depth,weight=float(w),M=float(cm),N=float(cn),ratioM=float(rM),ratioN=float(rN))
            records.append(rec)
            if (rM>1.0+1e-9 or rN>1.0+1e-9) and len(exceed)<30: exceed.append(rec)
            if depth<maxd:
                groups={}
                for yd,kk,a in pairs:
                    z=yd[depth]; groups[z]=groups.get(z,0.0)+kk
                for z,denz in groups.items():
                    if denz<=1e-16: continue
                    sub=[(yd,kk,a) for yd,kk,a in pairs if yd[depth]==z]
                    explore(prefix+(z,),sub,denz,depth+1)
        explore(tuple(),pairs,den0,0)
    wsum=sum(r['weight'] for r in records)
    meanM=sum(r['weight']*r['M'] for r in records)/wsum; meanN=sum(r['weight']*r['N'] for r in records)/wsum
    meanRM=sum(r['weight']*r['ratioM'] for r in records)/wsum; meanRN=sum(r['weight']*r['ratioN'] for r in records)/wsum
    cntM=sum(1 for r in records if r['ratioM']>1+1e-9); cntN=sum(1 for r in records if r['ratioN']>1+1e-9)
    wM=sum(r['weight'] for r in records if r['ratioM']>1+1e-9); wN=sum(r['weight'] for r in records if r['ratioN']>1+1e-9)
    top=sorted(records,key=lambda r:-r['ratioM'])[:5]
    return dict(name=name,n=n,s=float(s),kind=kind,m=m,Lambda=Lam,E=E,k=k,c=c,D=D,weight_sum=wsum,n_prefixes=len(records),
                min_ratioM=min(r['ratioM'] for r in records),max_ratioM=max(r['ratioM'] for r in records),mean_ratioM=meanRM,weighted_meanM=meanM,
                min_ratioN=min(r['ratioN'] for r in records),max_ratioN=max(r['ratioN'] for r in records),mean_ratioN=meanRN,weighted_meanN=meanN,
                count_M_gt1=cntM,count_N_gt1=cntN,weight_M_gt1=float(wM),weight_N_gt1=float(wN),
                exceed_sample=exceed[:20],top5=top,wall=round(time.time()-t0,1))

def solve_support(n,s,Sl):
    W=tensor_W(s,n); k=len(Sl); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W[np.ix_(Sl,Sl)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
    sol=np.linalg.solve(M,b); pp=np.zeros(7**n); pp[Sl]=sol[:k]; return pp,float(sol[k])

def main():
    u=U1; den=5-u-u*u; p1=np.zeros(7); p1[0]=1/den; p1[1]=p1[2]=(1-u)/den; p1[3]=1/den; p1[5]=(1+u-u*u)/den
    with open(OUT/'n2_minimizers.json') as f: J2=json.load(f)
    p2=np.array([o for o in J2 if abs(o['s']-u)<1e-12][0]['p']); m2=[o for o in J2 if abs(o['s']-u)<1e-12][0]['m']
    p2s6=np.array([o for o in J2 if abs(o['s']-.6)<1e-12][0]['p']); m2s6=[o for o in J2 if abs(o['s']-.6)<1e-12][0]['m']
    S=states(3); Hidx=[i for i,x in enumerate(S) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
    S62=[3,18,20,29,30,34,38,39,43,48,54,57,59,64,67,73,74,98,108,117,118,127,131,132,137,139,140,142,143,152,162,171,176,178,193,194,196,205,207,214,216,218,229,231,240,258,266,268,275,276,278,280,290,292,295,300,302,305,307,310,319,337]
    S65=[10,20,22,23,29,30,34,39,43,45,48,54,57,59,61,64,73,74,79,98,108,117,118,127,131,132,137,139,140,142,152,162,171,172,176,178,193,194,196,205,207,214,216,227,229,231,240,258,266,268,275,276,278,280,281,283,290,292,300,301,302,304,306,319,337]
    pS62,mS62=solve_support(3,.6,S62); pS65,mS65=solve_support(3,.6,S65)
    points=[]
    def add(name,p,s,n,m): points.append((name,p,s,n,m))
    add('p1',p1,u,1,THETA**-1)
    add('p1^2',np.kron(p1,p1),u,2,THETA**-2)
    add('p2',p2,u,2,m2)
    add('p1^3',np.kron(p1,np.kron(p1,p1)),u,3,THETA**-3)
    add('p1xp2',np.kron(p1,p2),u,3,THETA**-1*m2)
    add('H u1',pH,u,3,THETA**-3)
    add('H s=.6',pH,.6,3,179/6125)
    add('uniform n3',np.ones(343)/343,u,3,((1+2*u)/7)**3)
    add('S62',pS62,.6,3,mS62); add('S65',pS65,.6,3,mS65)
    add('p*',pstar_numpy(),.6,3,2218112/77998197)
    add('n2 S20 s=.6',p2s6,.6,2,m2s6)
    add('p1^4',np.kron(np.kron(p1,p1),np.kron(p1,p1)),u,4,THETA**-4)
    add('p2^2',np.kron(p2,p2),u,4,m2*m2)
    add('p1^2xp2',np.kron(np.kron(p1,p1),p2),u,4,THETA**-2*m2)
    pHH=np.kron(pH,pH); add('HxH n6',pHH,u,6,THETA**-6)
    out=[]; t0=time.time()
    for name,p,s,n,m in points:
        print('START',name,flush=True)
        r=eval_candidate(name,p,s,n,m); out.append(r)
        print('DONE',name,'prefixes',r['n_prefixes'],'maxM',round(r['max_ratioM'],6),'maxN',round(r['max_ratioN'],6),'meanM',round(r['mean_ratioM'],6),'meanN',round(r['mean_ratioN'],6),'cnt>1',r['count_M_gt1'],r['count_N_gt1'],'wall',r['wall'],flush=True)
    with open(OUT/'prefix_bellman.json','w') as f: json.dump(dict(rows=out,c=c,total_wall=round(time.time()-t0,1)),f,indent=1)
    print('wrote',OUT/'prefix_bellman.json')
if __name__=='__main__': main()
