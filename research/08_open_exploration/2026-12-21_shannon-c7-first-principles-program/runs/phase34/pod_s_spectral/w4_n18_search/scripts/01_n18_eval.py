#!/usr/bin/env python3
"""Phase34/w4: n18 MITM D-trie evaluator and validation."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u);TH=7/(1+2*u);LN3=math.log(3)
# D9 and weights
D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16);a9=np.sum(D9!=0,axis=1);w9=(u**a9).astype(float)
pw=np.array([7**i for i in range(6)],dtype=np.int32)
phi_cache={}
def phi(C):
    if C<=1/7+1e-14:return math.log(7)
    kk=round(C,12)
    if kk in phi_cache:return phi_cache[kk]
    best=1e9
    for m in range(1,8):
        if abs(C-1/m)<1e-12:best=min(best,math.log(m))
        if m==1:continue
        for k in range(1,m):
            var=C/m-1/(m*m)
            if var<-1e-14:continue
            var=max(0,var);d=math.sqrt(var/(k/m*(1-k/m)));b=1/m+(1-k/m)*d;a=1/m-(k/m)*d
            if a<-1e-12 or b<-1e-12:continue
            a=max(0,a);b=max(0,b);H=0
            if b>0:H-=k*b*math.log(b)
            if a>0:H-=(m-k)*a*math.log(a)
            best=min(best,H)
    phi_cache[kk]=best;return best

def A_mitm(K):
    KL=K[:,:9];KR=K[:,9:]
    SL=(D9@KL.T)%P;SR=(D9@KR.T)%P
    # encode syndromes negative for left
    negL=(-SL)%P;codes=(negL.astype(np.int32)*pw[None,:]).sum(axis=1)
    from collections import defaultdict
    d=defaultdict(list)
    for idx,code in enumerate(codes.tolist()):d[code].append(idx)
    codesR=(SR.astype(np.int32)*pw[None,:]).sum(axis=1)
    # collect matched pairs
    li=[];ri=[]
    for j,code in enumerate(codesR.tolist()):
        arr=d.get(code)
        if arr:
            li.extend(arr);ri.extend([j]*len(arr))
    if not li:return None
    ds=np.concatenate([D9[np.array(li,dtype=np.int64)],D9[np.array(ri,dtype=np.int64)]],axis=1)
    wt=w9[np.array(li,dtype=np.int64)]*w9[np.array(ri,dtype=np.int64)]
    return ds,wt

def analyze18(K,do_hit=True):
    K=np.asarray(K,dtype=np.int64)%P
    if do_hit:
        # hitting all nonzero k in F7^6: check projective directions + scales? need all k nonzero 117648
        # generate nonzero k; too many precompute global once
        pass
    res=A_mitm(K)
    if res is None:return None
    ds,wt=res;Z=float(wt.sum());prob=wt/Z;aa=np.sum(ds!=0,axis=1);E=float(np.sum(prob*aa));target=E*LN;Cfull=float(np.sum(prob*prob))
    n=18;EC=np.zeros(n);Elog=np.zeros(n);Ephi=np.zeros(n)
    # convert to list for recursion speed
    ds_list=[tuple(int(x) for x in row) for row in ds];prob_list=prob.tolist()
    def rec(ids,lev):
        if not ids:return
        by={}
        for ii in ids:
            sy=ds_list[ii][lev];by[sy]=by.get(sy,0.0)+prob_list[ii]
        tot=sum(by.values())
        if tot<=0:return
        Cc=sum((v/tot)**2 for v in by.values());EC[lev]+=tot*Cc;Elog[lev]+=tot*(-math.log(Cc));Ephi[lev]+=tot*phi(Cc)
        if lev+1<n:
            for sy in by:rec([ii for ii in ids if ds_list[ii][lev]==sy],lev+1)
    rec(list(range(len(ds))),0)
    return {'K':K.tolist(),'A_size':len(ds),'Z':Z,'C_full':Cfull,'E':E,'target':target,'R_full':-math.log(Cfull)-target,
            'R_J':float(-np.sum(np.log(EC))-target),'R2':float(np.sum(Elog)-target),'R_phi':float(np.sum(Ephi)-target),'EC':EC.tolist(),'gap_sum':float(np.sum(Elog+np.log(EC)))}

if __name__=='__main__':
    # validate direct sums n9 best R2 and n12 maybe by known
    K9=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]])
    K18=np.zeros((6,18),dtype=np.int64);K18[:3,:9]=K9;K18[3:,9:]=K9
    t=time.time();r=analyze18(K18);print('direct n9+n9 time',time.time()-t,'A',r['A_size'],'R2',r['R2'],'Rphi',r['R_phi'],'RJ',r['R_J'],'Rfull',r['R_full'],'E',r['E'])
    # n6+n9 n15? direct sum n6best + n9best gives dim5 n15; then +line n3 gives dim6 n18
    K6=np.array([[1,0,5,5,1,4],[1,1,5,6,3,0]])
    K18b=np.zeros((6,18),dtype=np.int64);K18b[:2,:6]=K6;K18b[2:5,6:15]=K9;K18b[5,15:]=[1,2,3]
    t=time.time();rb=analyze18(K18b);print('n6best+n9+n3 baseline time',time.time()-t,'A',rb['A_size'],'R2',rb['R2'],'Rphi',rb['R_phi'],'RJ',rb['R_J'],'Rfull',rb['R_full'],'E',rb['E'])
