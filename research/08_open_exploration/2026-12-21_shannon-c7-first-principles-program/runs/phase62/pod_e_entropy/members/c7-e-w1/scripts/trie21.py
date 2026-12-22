#!/usr/bin/env python3
"""Phase-36 w1: n=21 MITM D-trie split 10+11 (3^10=59049,3^11=177147),
syndromes in F7^7 sum0. Verify baselines n9/n12/n18 and n21 direct sums
(additive), report D sizes/timing/R2,Rphi,RJ,Rfull,H-L."""
import sys, os, json, math, itertools, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from phi_collision import phi
from entropy_lib import OUT
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln1u=math.log(1/u)
COEFF7=None

def hits_34(K,n,chunk=60000):
    global COEFF7
    m=len(K); Kr=np.array(K,dtype=np.int64)
    if m<=4:
        coeffs=np.array(list(itertools.product(range(7),repeat=m)),dtype=np.int64)[1:]
        V=(coeffs@Kr)%7
        return bool(np.all(np.any((V==3)|(V==4),axis=1)))
    if m>=5:
        if m==7:
            if COEFF7 is None:
                COEFF7=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int32)[1:]
            coeffarr=COEFF7
        else:
            coeffarr=np.array(list(itertools.product(range(7),repeat=m)),dtype=np.int32)[1:]
        Kr32=np.array(K,dtype=np.int32)
        for start in range(0,len(coeffarr),chunk):
            V=(coeffarr[start:start+chunk]@Kr32)%7
            if not np.all(np.any((V==3)|(V==4),axis=1)): return False
        return True
    return None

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
    # encode syndromes as integer base7
    pow7=[7**(d-1-i) for i in range(d)]
    Lcode=sum(Lsyn[:,i]*pow7[i] for i in range(d)); Rcode=sum(Rsyn[:,i]*pow7[i] for i in range(d))
    bucket={}
    for j,code in enumerate(Rcode): bucket.setdefault(int(code),[]).append(j)
    # left key (-s) mod7 encode
    Lneg=(-Lsyn)%7; Lkey=sum(Lneg[:,i]*pow7[i] for i in range(d))
    D=[]
    for i,key in enumerate(Lkey):
        js=bucket.get(int(key))
        if not js: continue
        for j in js:
            dd=tuple(left[i])+tuple(right[j]); wt=int(Lwt[i]+Rwt[j]); D.append((dd,float(u**wt)))
    Z=sum(w for d,w in D)
    return D,Z,float(time.time()-t0),len(left)+len(right)

def trie_eval(name,K,n,check_hit=True):
    t0=time.time(); hit=hits_34(K,n) if check_hit else None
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
    return dict(name=name,n=n,dimK=len(K),hitting=hit,D_size=len(D),Z=float(Z),m=float(Z/7**(n-len(K))),time_D=round(tD,3),enum_halves=eneum,nodes=nodes,
                EC=EC.tolist(),EL=EL.tolist(),EH_levels=EH.tolist(),Ephi_levels=EP.tolist(),Ea=float(Ea),target=float(target),C_full=float(Cfull),
                R_J=float(np.sum(-np.log(EC))-target),R2=float(EL.sum()-target),R_phi=float(EP.sum()-target),R_full=float(-math.log(Cfull)-target),HminusL=float(EH.sum()-target),wall=round(time.time()-t0,3))

def rpad(v,n): return list(v)+[0]*(n-len(v))

def main():
    K6=[[1,1,2,4,6,4],[5,3,2,1,5,6]]; Kstar=[[4,2,1,4,3,0],[4,3,1,1,0,2]]; L3=[1,2,3]
    K9=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
    KR=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]
    # n12 best R2 plane from Phase29 summary basis + order (D columns permuted D[:,order])
    basis12=[[0,2,3,1,1,0,0,0,0,0,0,0],[1,5,3,2,0,2,0,0,0,0,0,0],[0,0,0,0,0,0,0,2,3,1,1,0],[0,0,0,0,0,0,1,5,3,2,0,2]]
    order12=[6,9,7,0,8,3,4,5,2,11,10,1]
    K12best=[[row[order12[j]] for j in range(12)] for row in basis12]  # K_new[:,j]=K_old[:,order[j]]
    K12star=[rpad(v,12) for v in Kstar]+[rpad([0]*6+list(v),12) for v in Kstar]
    K9_2=[rpad(v,18) for v in K9]+[rpad([0]*9+list(v),18) for v in K9]
    Kstar3=[rpad(v,18) for v in Kstar]+[rpad([0]*6+list(v),18) for v in Kstar]+[rpad([0]*12+list(v),18) for v in Kstar]
    # n21 direct sums (dim7)
    K21_12best_9=[rpad(v,21) for v in K12best]+[rpad([0]*12+list(v),21) for v in K9]
    K21_9_9_L=[rpad(v,21) for v in K9]+[rpad([0]*9+list(v),21) for v in K9]+[rpad([0]*18+list(L3),21)]
    K21_Ks3_L=[rpad(v,21) for v in Kstar]+[rpad([0]*6+list(v),21) for v in Kstar]+[rpad([0]*12+list(v),21) for v in Kstar]+[rpad([0]*18+list(L3),21)]
    K21_K6_3_L=[rpad(v,21) for v in K6]+[rpad([0]*6+list(v),21) for v in K6]+[rpad([0]*12+list(v),21) for v in K6]+[rpad([0]*18+list(L3),21)]
    K21_12star_9=[rpad(v,21) for v in K12star]+[rpad([0]*12+list(v),21) for v in K9]
    K21_9_2_L=[rpad(v,21) for v in K9]+[rpad([0]*9+list(v),21) for v in K9]+[rpad([0]*18+list(L3),21)]
    cands=[('n9best n9',K9,9),('n9rphibest n9',KR,9),('n12best n12',K12best,12),('n12star n12',K12star,12),('n18 n9best^2',K9_2,18),('n18 K*^3',Kstar3,18),
           ('n21 n12best+n9best',K21_12best_9,21),('n21 n9best^2+L3',K21_9_2_L,21),('n21 K*^3+L3',K21_Ks3_L,21),('n21 K6^3+L3',K21_K6_3_L,21),('n21 n12star+n9best',K21_12star_9,21)]
    rows=[]; by={}
    for name,K,n in cands:
        r=trie_eval(name,K,n,check_hit=True); rows.append(r); by[name]=r
        print(name,'hit',r['hitting'],'D',r['D_size'],'timeD',r['time_D'],'Ea',round(r['Ea'],9),'RJ',round(r['R_J'],9),'R2',round(r['R2'],9),'Rphi',round(r['R_phi'],9),'Rfull',round(r['R_full'],9),'HL',round(r['HminusL'],9),'wall',r['wall'],flush=True)
    checks={}
    def chk(full,parts):
        rr=by[full]; checks[full]={}
        for key in ['Ea','target','R_J','R2','R_phi','R_full','HminusL']:
            s=sum(by[p][key] for p in parts); checks[full][key]=[rr[key],s,rr[key]-s]
    chk('n21 n12best+n9best',['n12best n12','n9best n9']); chk('n21 n9best^2+L3',['n9best n9','n9best n9','n9best n9','n3 L3_placeholder']) if False else None
    # manual L3 baseline not in rows: create mini object via eval
    rL=trie_eval('L3 n3',[L3],3,check_hit=True); rows.append(rL); by['L3 n3']=rL
    chk('n21 n9best^2+L3',['n9best n9','n9best n9','L3 n3']); chk('n21 K*^3+L3',['Kstar n6_placeholder']) if False else None
    # n6 baselines for checks
    for nm,K in [('K6 n6',K6),('Kstar n6',Kstar)]:
        r6=trie_eval(nm,K,6,check_hit=True); rows.append(r6); by[nm]=r6
    chk('n21 K*^3+L3',['Kstar n6','Kstar n6','Kstar n6','L3 n3']); chk('n21 K6^3+L3',['K6 n6','K6 n6','K6 n6','L3 n3'])
    chk('n21 n12star+n9best',['n12star n12','n9best n9']); chk('n18 n9best^2',['n9best n9','n9best n9']); chk('n18 K*^3',['Kstar n6','Kstar n6','Kstar n6'])
    expectedHL=14*math.log(7)-21*math.log(theta)
    out=dict(rows=rows,checks=checks,expected_HL_14ln7_21lntheta=expectedHL,
             mitm='split10+11; enumerate 3^10=59049 and 3^11=177147 signed halves; syndromes in F7^7 encoded base7; match sL+sR=0; total236196 half offsets vs 3^21=10460353203')
    with open(OUT/'trie21.json','w') as f: json.dump(out,f,indent=1)
    print('expectedHL',expectedHL)
    for full in checks: print('CHECK',full,'R2',checks[full]['R2'],'Rphi',checks[full]['R_phi'],'RJ',checks[full]['R_J'],'Rfull',checks[full]['R_full'],'HL',checks[full]['HminusL'])
    print('wrote')
if __name__=='__main__': main()
