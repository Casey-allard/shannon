#!/usr/bin/env python3
"""Phase-28: translation-invariant D-trie/prefix DP for uniform p on Kperp
(K<=F7^n hitting {3,4}). D=Kperp cap {0,+-1}^n; leaf weights W_d=u1^wt/Z;
compute EC,EH,Ephi,R_J,R2,Rphi,E[a],H-L; verify n6 K/K* and n9 direct sums."""
import sys, os, json, math, itertools, time
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from phi_collision import phi
from entropy_lib import OUT
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln1u=math.log(1/u)

def dot_mod(a,b): return sum((0 if x==0 else x)*y for x,y in zip(a,b))%7

def hits_34(K,n):
    m=len(K)
    for coeff in itertools.product(range(7),repeat=m):
        if all(c==0 for c in coeff): continue
        v=[sum(coeff[j]*K[j][i] for j in range(m))%7 for i in range(n)]
        if not any(x in (3,4) for x in v): return False,v
    return True,None

def build_D(K,n):
    m=len(K); D=[]; Z=0.0
    for d in itertools.product((0,1,-1),repeat=n):
        vals=[0 if x==0 else x for x in d]
        if all(dot_mod(k,vals)==0 for k in K):
            wt=sum(1 for x in d if x!=0); w=u**wt; D.append((d,w)); Z+=w
    return D,Z

def trie_stats(K,n):
    t0=time.time(); hit,bad=hits_34(K,n); D,Z=build_D(K,n)
    EC=np.zeros(n); EL=np.zeros(n); EH=np.zeros(n); EP=np.zeros(n); nodes=[0]*n
    def rec(items,depth,den):
        groups={}
        for d,w in items:
            z=d[depth]; groups[z]=groups.get(z,0.0)+w
        mass=den/Z
        q={z:v/den for z,v in groups.items()}
        C=sum(v*v for v in q.values()); H=-sum(v*math.log(v) for v in q.values() if v>0)
        ph=phi(C); nodes[depth]+=1
        EC[depth]+=mass*C; EL[depth]+=mass*(-math.log(C)); EH[depth]+=mass*H; EP[depth]+=mass*ph
        if depth==n-1: return
        for z,v in groups.items():
            sub=[(d,w) for d,w in items if d[depth]==z]
            rec(sub,depth+1,v)
    rec(D,0,Z)
    Ea=sum(w*sum(1 for x in d if x!=0) for d,w in D)/Z
    target=Ea*ln1u
    RJ=float(np.sum(-np.log(EC))-target); R2=float(np.sum(EL)-target); Rphi=float(np.sum(EP)-target); HL=float(np.sum(EH)-target)
    return dict(name=None,n=n,dimK=len(K),hitting=hit,bad=bad,D_size=len(D),Z=float(Z),m=float(Z/7**(n-len(K))),nodes=nodes,
                EC=EC.tolist(),EL=EL.tolist(),EH_levels=EH.tolist(),Ephi_levels=EP.tolist(),
                Ea=float(Ea),target=float(target),R_J=RJ,R2=R2,R_phi=Rphi,HminusL=HL,
                sumEC=float(EC.sum()),sumEL=float(EL.sum()),sumEH=float(EH.sum()),sumEphi=float(EP.sum()),wall=round(time.time()-t0,3))

def main():
    out={}; rows=[]
    K6=[[1,1,2,4,6,4],[5,3,2,1,5,6]]
    Kstar=[[4,2,1,4,3,0],[4,3,1,1,0,2]]
    L3=[1,2,3]
    # n3 line only
    cands=[('L3 n3', [L3], 3),('K n6', K6,6),('K* n6', Kstar,6)]
    # n9 direct sums
    Kp=[v+[0,0,0] for v in K6]+[[0,0,0,0,0,0,1,2,3]]
    Ksp=[v+[0,0,0] for v in Kstar]+[[0,0,0,0,0,0,1,2,3]]
    K3lines=[[1,2,3,0,0,0,0,0,0],[0,0,0,1,2,3,0,0,0],[0,0,0,0,0,0,1,2,3]]
    cands += [('K6+L3 n9',Kp,9),('K*+L3 n9',Ksp,9),('L3^3 n9',K3lines,9)]
    for name,K,n in cands:
        r=trie_stats(K,n); r['name']=name; rows.append(r); print(name,'hit',r['hitting'],'D',r['D_size'],'Ea',r['Ea'],'RJ',r['R_J'],'R2',r['R2'],'Rphi',r['R_phi'],'HL',r['HminusL'],'Dsize',r['D_size'],'wall',r['wall'],flush=True)
    out['rows']=rows
    # expected direct-sum checks
    by={r['name']:r for r in rows}
    checks={
      'n3_line_R2_expected':.08125121108865,'n3_line_Rphi_expected':.15249066,
      'K6+L3_R2_additive':by['K n6']['R2']+by['L3 n3']['R2'],'K6+L3_Rphi_additive':by['K n6']['R_phi']+by['L3 n3']['R_phi'],
      'Kstar+L3_R2_additive':by['K* n6']['R2']+by['L3 n3']['R2'],'Kstar+L3_Rphi_additive':by['K* n6']['R_phi']+by['L3 n3']['R_phi'],
      '3lines_R2':by['L3 n3']['R2']*3,'3lines_Rphi':by['L3 n3']['R_phi']*3}
    out['checks']=checks
    print('CHECKS',checks)
    print('K6 expected lead RJ .1056487669 R2 .1902534730 Rphi .3288200506 HL .5880692707')
    print('K* expected lead RJ -.02039812 R2 .030747108 Rphi .328194578')
    with open(OUT/'trie_dp.json','w') as f: json.dump(out,f,indent=1)
    print('wrote')
if __name__=='__main__': main()
