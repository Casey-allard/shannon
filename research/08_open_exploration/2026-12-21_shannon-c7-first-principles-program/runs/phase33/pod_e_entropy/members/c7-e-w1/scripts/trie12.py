#!/usr/bin/env python3
"""Phase-29 w1: n=12 D-trie evaluator. D=Kperp cap {0,+-1}^12 filtered from
3^12=531441 signed offsets by the 4 orthogonality constraints (vectorized);
W_d=u^wt/Z; trie DP for EC,EH,Ephi,E[a],R_J,R2,R_phi,R_full,H-L.
Verify n12 direct sums K6+K6, K*+K*, K6+K*, n9shear+L3."""
import sys, os, json, math, itertools, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from phi_collision import phi
from entropy_lib import OUT
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln1u=math.log(1/u)

def hits_34(K,n):
    m=len(K); Kr=np.array(K,dtype=np.int64)
    # enumerate all coefficients in F7^m
    coeffs=np.array(list(itertools.product(range(7),repeat=m)),dtype=np.int64)
    V=(coeffs@Kr)%7
    for row in V[1:]:
        if not np.any((row==3)|(row==4)): return False,row.tolist()
    return True,None

def build_D_fast(K,n):
    t0=time.time(); N=3**n; idx=np.arange(N,dtype=np.int64); offs=np.empty((N,n),dtype=np.int16)
    for i in range(n):
        digit=(idx//(3**i))%3
        offs[:,i]=np.where(digit==0,0,np.where(digit==1,1,6)).astype(np.int16)
    Kmod=np.array([[int(x)%7 for x in row] for row in K],dtype=np.int16)
    dots=(offs.astype(np.int32)@Kmod.T.astype(np.int32))%7
    mask=np.all(dots==0,axis=1)
    sel=offs[mask]; Nsel=int(mask.sum()); wt=(sel!=0).sum(axis=1)
    # weights vectorized powers
    W=u**wt.astype(float); Z=float(W.sum())
    D=[]
    for row,w in zip(sel,W):
        D.append((tuple((-1 if x==6 else int(x)) for x in row),float(w)))
    return D,Z,float(time.time()-t0),Nsel

def trie_eval(name,K,n):
    t0=time.time(); hit,bad=hits_34(K,n)
    D,Z,tD,Nsel=build_D_fast(K,n)
    EC=np.zeros(n); EL=np.zeros(n); EH=np.zeros(n); EP=np.zeros(n); nodes=[0]*n
    def rec(items,depth,den):
        groups={}
        for d,w in items:
            z=d[depth]; groups[z]=groups.get(z,0.0)+w
        mass=den/Z; q={z:v/den for z,v in groups.items()}
        C=sum(v*v for v in q.values()); H=-sum(v*math.log(v) for v in q.values() if v>0); ph=phi(C)
        nodes[depth]+=1
        EC[depth]+=mass*C; EL[depth]+=mass*(-math.log(C)); EH[depth]+=mass*H; EP[depth]+=mass*ph
        if depth==n-1: return
        for z,v in groups.items():
            sub=[(d,w) for d,w in items if d[depth]==z]
            rec(sub,depth+1,v)
    rec(D,0,Z)
    Ea=sum(w*sum(1 for x in d if x!=0) for d,w in D)/Z
    target=Ea*ln1u
    Cfull=sum((w/Z)**2 for d,w in D)
    RJ=float(np.sum(-np.log(EC))-target); R2=float(np.sum(EL)-target); Rphi=float(np.sum(EP)-target)
    HL=float(np.sum(EH)-target); Rfull=float(-math.log(Cfull)-target)
    return dict(name=name,n=n,dimK=len(K),hitting=hit,bad=bad,D_size=len(D),Z=float(Z),m=float(Z/7**(n-len(K))),
                time_D=round(tD,3),nodes=nodes,EC=EC.tolist(),EL=EL.tolist(),EH_levels=EH.tolist(),Ephi_levels=EP.tolist(),
                Ea=float(Ea),target=float(target),C_full=float(Cfull),R_J=RJ,R2=R2,R_phi=Rphi,R_full=Rfull,HminusL=HL,
                sumEC=float(EC.sum()),sumEL=float(EL.sum()),sumEH=float(EH.sum()),sumEphi=float(EP.sum()),wall=round(time.time()-t0,3))

def main():
    K6=[[1,1,2,4,6,4],[5,3,2,1,5,6]]
    Kstar=[[4,2,1,4,3,0],[4,3,1,1,0,2]]
    L3=[1,2,3]
    # n9 shear from brief
    s1=[4,5,0,2,5,1,1,0,0]; s2=[5,3,4,5,5,6,6,1,1]; s3=[0,0,0,0,0,0,1,2,3]
    Kshear9=[s1,s2,s3]
    # n12 candidates
    def padleft(v,k): return list(v)+[0]*k
    KK=[padleft(v,6) for v in K6]+[[0]*6+v for v in K6]
    KSKS=[padleft(v,6) for v in Kstar]+[[0]*6+v for v in Kstar]
    KSK=[padleft(v,6) for v in K6]+[[0]*6+v for v in Kstar]
    Ksh12=[padleft(s1,3),padleft(s2,3),padleft(s3,3), [0]*9+L3]
    cands=[('K6 n6',K6,6),('K* n6',Kstar,6),('L3 n3',[L3],3),('n9shear n9',Kshear9,9),
           ('K6+K6 n12',KK,12),('K*+K* n12',KSKS,12),('K6+K* n12',KSK,12),('n9shear+L3 n12',Ksh12,12)]
    rows=[]; by={}
    for name,K,n in cands:
        r=trie_eval(name,K,n); rows.append(r); by[name]=r
        print(name,'hit',r['hitting'],'D',r['D_size'],'timeD',r['time_D'],'Ea',round(r['Ea'],9),'RJ',round(r['R_J'],9),'R2',round(r['R2'],9),'Rphi',round(r['R_phi'],9),'Rfull',round(r['R_full'],9),'HL',round(r['HminusL'],9),'wall',r['wall'],flush=True)
    # additive checks n12
    checks={}
    pairs=[('K6+K6 n12',['K6 n6','K6 n6']),('K*+K* n12',['K* n6','K* n6']),('K6+K* n12',['K6 n6','K* n6']),('n9shear+L3 n12',['n9shear n9','L3 n3'])]
    for full,parts in pairs:
        rr=by[full]; checks[full]={}
        for key in ['Ea','target','R_J','R2','R_phi','R_full','HminusL']:
            s=sum(by[p][key] for p in parts); checks[full][key]=[rr[key],s,rr[key]-s]
    expectedHL=8*math.log(7)-12*math.log(theta)
    out=dict(rows=rows,checks=checks,expected_HL_8ln7_12lntheta=expectedHL,total_wall=round(sum(r['wall'] for r in rows),3),
             formulas=dict(D='Kperp cap {0,+-1}^n, filtered from 3^n offsets by dimK mod7 orthogonality',W='u^wt',Z='sum W_d',m='Z/7^(n-dimK)',row='K_x(x+d)=W_d/Z',Ea='sum W_d wt/Z',target='Ea ln(1/u)',Cfull='sum (W_d/Z)^2',Rfull='-ln Cfull-target',R2='sum E[-ln C_i]-target',Rphi='sum E phi(C_i)-target',HminusL='sum EH_i-target=(n-dimK)ln7-n ln theta'))
    with open(OUT/'trie12.json','w') as f: json.dump(out,f,indent=1)
    print('checks K6+K6 R2',checks['K6+K6 n12']['R2']); print('expected H-L',expectedHL)
    print('wrote')
if __name__=='__main__': main()
