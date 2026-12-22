#!/usr/bin/env python3
"""Phase68/w4: independent verification n21=n15new(D451)+K6min, n24=n15new+n9C1; additive audit."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'02_final_D563_verify.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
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
def statsD(D,wt):
    n=D.shape[1];Z=float(wt.sum());r=wt/Z;E=float(np.sum(r*np.sum(D!=0,axis=1)));target=E*LN;Cfull=float(np.sum(r*r));EC=np.zeros(n);El=np.zeros(n);Ep=np.zeros(n);dl=[tuple(int(x) for x in row) for row in D];pl=r.tolist()
    def rec(ids,lev):
        if not ids:return
        by={}
        for ii in ids:
            sy=dl[ii][lev];by[sy]=by.get(sy,0.0)+pl[ii]
        ts=sum(by.values())
        if ts<=0:return
        C=sum((v/ts)**2 for v in by.values());EC[lev]+=ts*C;El[lev]+=ts*(-math.log(C));Ep[lev]+=ts*phi(C)
        if lev+1<n:
            for sy in by:rec([ii for ii in ids if dl[ii][lev]==sy],lev+1)
    rec(list(range(len(dl))),0)
    return {'n':n,'D_size':len(dl),'Z':Z,'E':E,'target':target,'C_full':Cfull,'R_full':-math.log(Cfull)-target,'R2':float(np.sum(El)-target),'R_phi':float(np.sum(Ep)-target),'R_J':float(-np.sum(np.log(EC))-target),'EC':EC.tolist()}
t0=time.time()
K15=np.array([[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]],dtype=np.int64)
K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=np.int64)
K9=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
# MITM D15
DL=np.array(list(itertools.product((0,1,6),repeat=7)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=8)),dtype=np.int8)
SL=(DL.astype(np.int16)@K15[:,:7].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K15[:,7:].T.astype(np.int16))%P
def codes(S):
    c=np.zeros(len(S),dtype=np.int32);m=1
    for j in range(5):c+=S[:,j].astype(np.int32)*m;m*=7
    return c
d={}
for i,c in enumerate(codes(SL).tolist()):d.setdefault(c,[]).append(i)
li=[];ri=[]
for j,row in enumerate(SR):
    t=(-row)%P;c=0;m=1
    for x in t:c+=int(x)*m;m*=7
    arr=d.get(c)
    if arr:
        for i in arr:li.append(i);ri.append(j)
D15=np.concatenate([DL[np.array(li,dtype=np.int64)],DR[np.array(ri,dtype=np.int64)]],axis=1);w15=np.array([u**int(np.sum(d!=0)) for d in D15])
r15=statsD(D15,w15);print('D15',len(D15),'Rphi',r15['R_phi'],'R2',r15['R2'],'RJ',r15['R_J'],'Rfull',r15['R_full'],'E',r15['E'],'target',r15['target'],'Cfull',r15['C_full'],flush=True)
# factors D6 and D9 via box filter
def boxD(n):
    D=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int8);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
D6b,w6b=boxD(6);mask=np.all((D6b.astype(np.int16)@K6.T.astype(np.int16))%P==0,axis=1);D6=D6b[mask];w6=w6b[mask];r6=statsD(D6,w6);print('D6',len(D6),'Rphi',r6['R_phi'],'R2',r6['R2'],'Z',r6['Z'],'Cfull',r6['C_full'],flush=True)
D9b,w9b=boxD(9);mask=np.all((D9b.astype(np.int16)@K9.T.astype(np.int16))%P==0,axis=1);D9=D9b[mask];w9=w9b[mask];r9=statsD(D9,w9);print('D9',len(D9),'Rphi',r9['R_phi'],'R2',r9['R2'],'Z',r9['Z'],'Cfull',r9['C_full'],flush=True)
# products K21,K24 and D
K21=np.zeros((7,21),dtype=np.int64);K21[:5,:15]=K15;K21[5:,15:]=K6
K24=np.zeros((8,24),dtype=np.int64);K24[:5,:15]=K15;K24[5:,15:]=K9
D21=np.concatenate([np.repeat(D15,len(D6),axis=0),np.tile(D6,(len(D15),1))],axis=1);w21=np.repeat(w15,len(D6))*np.tile(w6,len(D15))
t1=time.time();r21=statsD(D21,w21);print('D21 stats time',round(time.time()-t1,2),'D',len(D21),'Rphi',r21['R_phi'],'R2',r21['R2'],'RJ',r21['R_J'],'Rfull',r21['R_full'],'E',r21['E'],'target',r21['target'],'Cfull',r21['C_full'],flush=True)
D24=np.concatenate([np.repeat(D15,len(D9),axis=0),np.tile(D9,(len(D15),1))],axis=1);w24=np.repeat(w15,len(D9))*np.tile(w9,len(D15))
t1=time.time();r24=statsD(D24,w24);print('D24 stats time',round(time.time()-t1,2),'D',len(D24),'Rphi',r24['R_phi'],'R2',r24['R2'],'RJ',r24['R_J'],'Rfull',r24['R_full'],'E',r24['E'],'target',r24['target'],'Cfull',r24['C_full'],flush=True)
# hitting/rank
def hitcheck(K):
    m,n=K.shape;ks=np.array(list(itertools.product(range(7),repeat=m)),dtype=np.int8);ks=ks[np.any(ks!=0,axis=1)];bad=0
    for st in range(0,len(ks),30000):
        kk=(ks[st:st+30000].astype(np.int16)@K.astype(np.int16))%P
        bad+=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)))
    return {'nonzero':int(len(ks)),'bad':bad,'all_hit':bad==0,'rank':int(np.linalg.matrix_rank(K))}
h21=hitcheck(K21);h24=hitcheck(K24);print('K21',h21,'K24',h24,flush=True)
# additive predicted metrics
def pred(rA,rB):
    return {'Z':rA['Z']*rB['Z'],'E':rA['E']+rB['E'],'target':rA['target']+rB['target'],'C_full':rA['C_full']*rB['C_full'],'R2':rA['R2']+rB['R2'],'R_phi':rA['R_phi']+rB['R_phi'],'R_J':rA['R_J']+rB['R_J'],'R_full':rA['R_full']+rB['R_full']}
p21=pred(r15,r6);p24=pred(r15,r9)
out={'K15':K15.tolist(),'K6min':K6.tolist(),'K9C1':K9.tolist(),'factors':{'n15new':r15,'n6min':r6,'n9C1':r9},'K21':K21.tolist(),'K24':K24.tolist(),'n21':{'rank':h21['rank'],'hitting_nonzero':h21['nonzero'],'hitting_bad':h21['bad'],'D':len(D21),'metrics':r21},'n24':{'rank':h24['rank'],'hitting_nonzero':h24['nonzero'],'hitting_bad':h24['bad'],'D':len(D24),'metrics':r24},'additivity_checks':{'n21':{k:{'product':r21[k],'predicted':v,'diff':r21[k]-v} for k,v in p21.items()},'n24':{k:{'product':r24[k],'predicted':v,'diff':r24[k]-v} for k,v in p24.items()}},'comparisons':{'n21_current_record_before_D563':0.9887710714387765,'n21_predicted_new':p21['R_phi'],'n24_current_record_before_D563':1.118176560579,'n24_predicted_new':p24['R_phi'],'n21_new_record':r21['R_phi']<0.9887710714387765,'n24_new_record':r24['R_phi']<1.118176560579},'landscape_from_D451':{'n18_D563_L3':r15['R_phi']+0.1524906629536505,'n21_D563_2L3':r15['R_phi']+2*0.1524906629536505,'n27_D563_n12new':r15['R_phi']+0.5590882802896164,'n30_D563_sq':2*r15['R_phi']},'wall':time.time()-t0}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('comparisons',out['comparisons'],'wall',time.time()-t0);print('wrote',OUT)
