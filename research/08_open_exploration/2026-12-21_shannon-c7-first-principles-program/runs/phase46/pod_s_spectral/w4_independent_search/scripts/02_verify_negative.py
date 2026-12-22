#!/usr/bin/env python3
"""Phase46/w4: independent verification of negative-R2 n12 candidates."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
D12=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int8);a12=np.sum(D12!=0,axis=1);w12=(u**a12).astype(float)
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
def verify(K):
    K=np.array(K,dtype=np.int64);syn=(D12.astype(np.int16)@K.T.astype(np.int16))%P;mask=np.all(syn==0,axis=1);D=D12[mask];wt=w12[mask]
    Z=float(wt.sum());prob=wt/Z;aa=np.sum(D!=0,axis=1);E=float(np.sum(prob*aa));target=E*LN;Cfull=float(np.sum(prob*prob));n=12;EC=np.zeros(n);El=np.zeros(n);Ep=np.zeros(n);dl=[tuple(int(x) for x in r) for r in D];pl=prob.tolist()
    def rec(ids,lev):
        if not ids:return
        by={}
        for ii in ids:
            sy=dl[ii][lev];by[sy]=by.get(sy,0.0)+pl[ii]
        ts=sum(by.values());C=sum((v/ts)**2 for v in by.values());EC[lev]+=ts*C;El[lev]+=ts*(-math.log(C));Ep[lev]+=ts*phi(C)
        if lev+1<n:
            for sy in by:rec([ii for ii in ids if dl[ii][lev]==sy],lev+1)
    rec(list(range(len(dl))),0)
    gap=El+np.log(EC);R2=float(np.sum(El)-target);RJ=float(-np.sum(np.log(EC))-target);Rphi=float(np.sum(Ep)-target)
    kco4=np.array([k for k in itertools.product(range(7),repeat=4) if k!=(0,)*4],dtype=np.int16);kk=(kco4@K)%7;bad=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)))
    return {'K':K.tolist(),'rank':int(np.linalg.matrix_rank(K)),'hitting_bad_2400':bad,'D_size':int(len(D)),'Z':Z,'C_full':Cfull,'E':E,'target':target,'R2':R2,'R_phi':Rphi,'R_J':RJ,'R_full':-math.log(Cfull)-target,'EC':EC.tolist(),'Elog':El.tolist(),'Ephi':Ep.tolist(),'gap_sum':float(np.sum(gap)),'gap':gap.tolist(),'check_R2_RJ_gap':abs(R2-(RJ+float(np.sum(gap))))}
if __name__=='__main__':
    data=json.loads((ROOT/'outputs'/'01_D171_search.json').read_text());out={}
    for name,K in [('best_perm',data['perm']['best_R2']['K']),('best_single_edit',data['single_edits']['best_R2']['K']),('baseline',data['baseline']['K'])]:
        t=time.time();r=verify(K);out[name]=r;print(name,'D',r['D_size'],'rank',r['rank'],'bad',r['hitting_bad_2400'],'R2',r['R2'],'Rphi',r['R_phi'],'RJ',r['R_J'],'Rfull',r['R_full'],'diff',r['check_R2_RJ_gap'],'sec',time.time()-t,flush=True)
    (ROOT/'outputs'/'02_verify_negative.json').write_text(json.dumps(out,indent=2)+'\n');print('wrote')
