#!/usr/bin/env python3
"""Phase-34 w1: n=18 D-trie via meet-in-middle split 9+9 (3^9=19683 each),
6 syndrome constraints Kd mod7 sum to0; weights W_d=u^wt/Z; trie DP for
EC,EH,Ephi,Cfull; R2,Rphi,RJ,Rfull,H-L. Verify n9/n12/n15 baselines and
n18 direct sums (n9best+n9best, n9rphibest+n9rphibest, mixed, n6+n12, etc.)."""
import sys, os, json, math, itertools, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from phi_collision import phi
from entropy_lib import OUT
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln1u=math.log(1/u)

def hits_34(K,n):
    m=len(K); Kr=np.array(K,dtype=np.int64)
    coeffs=np.array(list(itertools.product(range(7),repeat=m)),dtype=np.int64)
    V=(coeffs@Kr)%7
    for row in V[1:]:
        if not np.any((row==3)|(row==4)): return False,row.tolist()
    return True,None

def signed_offsets(k): return list(itertools.product((0,1,-1),repeat=k))

def build_D_mitm(K,n):
    t0=time.time(); d=len(K); n1=n//2; n2=n-n1
    Kmod=[[int(x)%7 for x in row] for row in K]
    left=signed_offsets(n1); right=signed_offsets(n2)
    Larr=np.array(left,dtype=np.int16); Rarr=np.array(right,dtype=np.int16)
    Lmod=np.where(Larr==-1,6,Larr).astype(np.int16); Rmod=np.where(Rarr==-1,6,Rarr).astype(np.int16)
    KL=np.array([row[:n1] for row in Kmod],dtype=np.int16); KR=np.array([row[n1:] for row in Kmod],dtype=np.int16)
    Lsyn=(Lmod.astype(np.int32)@KL.T.astype(np.int32))%7
    Rsyn=(Rmod.astype(np.int32)@KR.T.astype(np.int32))%7
    Lwt=(Larr!=0).sum(axis=1); Rwt=(Rarr!=0).sum(axis=1)
    bucket={}
    for j,srow in enumerate(Rsyn):
        key=tuple(int(x) for x in srow); bucket.setdefault(key,[]).append(j)
    D=[]
    for i,srow in enumerate(Lsyn):
        key=tuple(int(x) for x in (-srow)%7)
        for j in bucket.get(key,[]):
            dd=tuple(left[i])+tuple(right[j]); wt=int(Lwt[i]+Rwt[j]); D.append((dd,float(u**wt)))
    Z=sum(w for d,w in D)
    return D,Z,float(time.time()-t0),len(left)+len(right)

def trie_eval(name,K,n,check_hit=True):
    t0=time.time(); hit,bad=hits_34(K,n) if check_hit else (None,None)
    D,Z,tD,eneum=build_D_mitm(K,n)
    EC=np.zeros(n); EL=np.zeros(n); EH=np.zeros(n); EP=np.zeros(n); nodes=[0]*n
    def rec(items,depth,den):
        groups={}
        for d,w in items:
            z=d[depth]; groups[z]=groups.get(z,0.0)+w
        mass=den/Z; q={z:v/den for z,v in groups.items()}
        C=sum(v*v for v in q.values()); H=-sum(v*math.log(v) for v in q.values() if v>0); ph=phi(C)
        nodes[depth]+=1; EC[depth]+=mass*C; EL[depth]+=mass*(-math.log(C)); EH[depth]+=mass*H; EP[depth]+=mass*ph
        if depth==n-1: return
        for z,v in groups.items():
            sub=[(d,w) for d,w in items if d[depth]==z]
            rec(sub,depth+1,v)
    rec(D,0,Z)
    Ea=sum(w*sum(1 for x in d if x!=0) for d,w in D)/Z; target=Ea*ln1u
    Cfull=sum((w/Z)**2 for d,w in D)
    RJ=float(np.sum(-np.log(EC))-target); R2=float(np.sum(EL)-target); Rphi=float(np.sum(EP)-target); HL=float(np.sum(EH)-target); Rfull=float(-math.log(Cfull)-target)
    return dict(name=name,n=n,dimK=len(K),hitting=hit,bad=bad,D_size=len(D),Z=float(Z),m=float(Z/7**(n-len(K))),time_D=round(tD,3),enum_halves=eneum,nodes=nodes,
                EC=EC.tolist(),EL=EL.tolist(),EH_levels=EH.tolist(),Ephi_levels=EP.tolist(),Ea=float(Ea),target=float(target),C_full=float(Cfull),
                R_J=RJ,R2=R2,R_phi=Rphi,R_full=Rfull,HminusL=HL,wall=round(time.time()-t0,3))

def rpad(v,n): return list(v)+[0]*(n-len(v))

def main():
    K6=[[1,1,2,4,6,4],[5,3,2,1,5,6]]
    Kstar=[[4,2,1,4,3,0],[4,3,1,1,0,2]]
    L3=[1,2,3]
    K9=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
    KR=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]
    sh=K9  # alias
    K12star=[rpad(v,12) for v in Kstar]+[rpad([0]*6+list(v),12) for v in Kstar]
    # n18 constructions
    K9_2=[rpad(v,18) for v in K9]+[rpad([0]*9+list(v),18) for v in K9]
    KR_2=[rpad(v,18) for v in KR]+[rpad([0]*9+list(v),18) for v in KR]
    K9R=[rpad(v,18) for v in K9]+[rpad([0]*9+list(v),18) for v in KR]
    K6_12star=[rpad(v,18) for v in K6]+[rpad([0]*6+list(v),18) for v in K12star]
    K6_3=[rpad(v,18) for v in K6]+[rpad([0]*6+list(v),18) for v in K6]+[rpad([0]*12+list(v),18) for v in K6]
    Ks_3=[rpad(v,18) for v in Kstar]+[rpad([0]*6+list(v),18) for v in Kstar]+[rpad([0]*12+list(v),18) for v in Kstar]
    K15base=[rpad(v,15) for v in K6]+[rpad([0]*6+list(v),15) for v in sh]
    K15sh=[rpad(v,18) for v in K6]+[rpad([0]*6+list(v),18) for v in sh]
    K15sh_line=K15sh+[rpad([0]*15+list(L3),18)]
    # baseline n15 K6+shear for verification
    K15=K15sh
    cands=[('K6 n6',K6,6),('K* n6',Kstar,6),('L3 n3',[L3],3),('n9best n9',K9,9),('n9rphibest n9',KR,9),('K*+K* n12',K12star,12),('K6+shear n15',K15base,15),
           ('n9best+n9best n18',K9_2,18),('n9rphi+n9rphi n18',KR_2,18),('n9best+n9rphi n18',K9R,18),('K6+K*+K* n18',K6_12star,18),('K6^3 n18',K6_3,18),('K*^3 n18',Ks_3,18),('n15best+line n18',K15sh_line,18)]
    rows=[]; by={}
    for name,K,n in cands:
        r=trie_eval(name,K,n,check_hit=True); rows.append(r); by[name]=r
        print(name,'hit',r['hitting'],'D',r['D_size'],'timeD',r['time_D'],'Ea',round(r['Ea'],9),'RJ',round(r['R_J'],9),'R2',round(r['R2'],9),'Rphi',round(r['R_phi'],9),'Rfull',round(r['R_full'],9),'HL',round(r['HminusL'],9),'wall',r['wall'],flush=True)
    checks={}
    def chk(full,parts):
        rr=by[full]; checks[full]={}
        for key in ['Ea','target','R_J','R2','R_phi','R_full','HminusL']:
            s=sum(by[p][key] for p in parts); checks[full][key]=[rr[key],s,rr[key]-s]
    chk('n9best+n9best n18',['n9best n9','n9best n9']); chk('n9rphi+n9rphi n18',['n9rphibest n9','n9rphibest n9']); chk('n9best+n9rphi n18',['n9best n9','n9rphibest n9'])
    chk('K6+K*+K* n18',['K6 n6','K* n6','K* n6']); chk('K6^3 n18',['K6 n6','K6 n6','K6 n6']); chk('K*^3 n18',['K* n6','K* n6','K* n6'])
    chk('n15best+line n18',['K6+shear n15','L3 n3'])
    expectedHL=12*math.log(7)-18*math.log(theta)
    out=dict(rows=rows,checks=checks,expected_HL_12ln7_18lntheta=expectedHL,
             mitm='split9+9; enumerate 3^9=19683 signed halves each; syndromes in F7^6; match sL+sR=0; total half offsets39366 vs 3^18=387420489')
    with open(OUT/'trie18.json','w') as f: json.dump(out,f,indent=1)
    print('expectedHL',expectedHL)
    for full in checks: print('CHECK',full,'R2',checks[full]['R2'],'Rphi',checks[full]['R_phi'],'RJ',checks[full]['R_J'],'Rfull',checks[full]['R_full'],'HL',checks[full]['HminusL'])
    print('wrote')
if __name__=='__main__': main()
