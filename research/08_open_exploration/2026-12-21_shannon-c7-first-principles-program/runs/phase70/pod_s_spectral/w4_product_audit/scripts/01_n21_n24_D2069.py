#!/usr/bin/env python3
"""Phase70/w4: independent n21=n18new(D2069)+L3 and n24=n18new+K6min verification."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_n21_n24_D2069.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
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
def boxD(n):
    D=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int8);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
t0=time.time()
K18=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
L=np.array([1,2,3],dtype=np.int64);K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=np.int64)
# MITM split9+9 for D18 (dim6)
DL=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int8);DR=DL
SL=(DL.astype(np.int16)@K18[:,:9].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K18[:,9:].T.astype(np.int16))%P
def codes(S):
    c=np.zeros(len(S),dtype=np.int32);m=1
    for j in range(6):c+=S[:,j].astype(np.int32)*m;m*=7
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
D18=np.concatenate([DL[np.array(li,dtype=np.int64)],DR[np.array(ri,dtype=np.int64)]],axis=1);w18=np.array([u**int(np.sum(d!=0)) for d in D18]);print('D18',len(D18),'time',round(time.time()-t0,2),flush=True)
r18=statsD(D18,w18);print('D18 Rphi',r18['R_phi'],'R2',r18['R2'],'RJ',r18['R_J'],'Rfull',r18['R_full'],'E',r18['E'],'target',r18['target'],'Cfull',r18['C_full'],'Z',r18['Z'],flush=True)
# factors D3,D6
D3b,w3b=boxD(3);mask=np.all((D3b.astype(np.int16)@L.reshape(1,3).T.astype(np.int16))%P==0,axis=1);D3=D3b[mask];w3=w3b[mask];r3=statsD(D3,w3)
D6b,w6b=boxD(6);mask=np.all((D6b.astype(np.int16)@K6.T.astype(np.int16))%P==0,axis=1);D6=D6b[mask];w6=w6b[mask];r6=statsD(D6,w6)
print('D3',len(D3),r3['R_phi'],'D6',len(D6),r6['R_phi'],flush=True)
# full K
K21=np.zeros((7,21),dtype=np.int64);K21[:6,:18]=K18;K21[6,18:]=L
K24=np.zeros((8,24),dtype=np.int64);K24[:6,:18]=K18;K24[6:,18:]=K6
D21=np.concatenate([np.repeat(D18,len(D3),axis=0),np.tile(D3,(len(D18),1))],axis=1);w21=np.repeat(w18,len(D3))*np.tile(w3,len(D18))
D24=np.concatenate([np.repeat(D18,len(D6),axis=0),np.tile(D6,(len(D18),1))],axis=1);w24=np.repeat(w18,len(D6))*np.tile(w6,len(D18))
t1=time.time();r21=statsD(D21,w21);print('D21 time',round(time.time()-t1,2),'D',len(D21),'Rphi',r21['R_phi'],'R2',r21['R2'],'RJ',r21['R_J'],'Rfull',r21['R_full'],'E',r21['E'],'target',r21['target'],'Cfull',r21['C_full'],'Z',r21['Z'],flush=True)
t1=time.time();r24=statsD(D24,w24);print('D24 time',round(time.time()-t1,2),'D',len(D24),'Rphi',r24['R_phi'],'R2',r24['R2'],'RJ',r24['R_J'],'Rfull',r24['R_full'],'E',r24['E'],'target',r24['target'],'Cfull',r24['C_full'],'Z',r24['Z'],flush=True)
def hitcheck(K):
    m,n=K.shape;ks=np.array(list(itertools.product(range(7),repeat=m)),dtype=np.int8);ks=ks[np.any(ks!=0,axis=1)];bad=0
    for st in range(0,len(ks),30000):
        kk=(ks[st:st+30000].astype(np.int16)@K.astype(np.int16))%P
        bad+=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)))
    return {'nonzero':int(len(ks)),'bad':bad,'all_hit':bad==0,'rank':int(np.linalg.matrix_rank(K))}
h21=hitcheck(K21);h24=hitcheck(K24);print('h21',h21,'h24',h24,flush=True)
def pred(a,b):return {'Z':a['Z']*b['Z'],'E':a['E']+b['E'],'target':a['target']+b['target'],'C_full':a['C_full']*b['C_full'],'R2':a['R2']+b['R2'],'R_phi':a['R_phi']+b['R_phi'],'R_J':a['R_J']+b['R_J'],'R_full':a['R_full']+b['R_full']}
p21=pred(r18,r3);p24=pred(r18,r6)
out={'K18':K18.tolist(),'K21':K21.tolist(),'K24':K24.tolist(),'factors':{'n18new':r18,'L3':r3,'K6min':r6},'n21':{'D':len(D21),'rank':h21['rank'],'hitting_nonzero':h21['nonzero'],'hitting_bad':h21['bad'],'metrics':r21},'n24':{'D':len(D24),'rank':h24['rank'],'hitting_nonzero':h24['nonzero'],'hitting_bad':h24['bad'],'metrics':r24},'additivity_checks':{'n21':{k:{'product':r21[k],'predicted':v,'diff':r21[k]-v} for k,v in p21.items()},'n24':{k:{'product':r24[k],'predicted':v,'diff':r24[k]-v} for k,v in p24.items()}},'comparisons':{'n21_current_record':0.9843323603923446,'n21_new_predicted':p21['R_phi'],'n24_current_record':1.1171677472001178,'n24_new_predicted':p24['R_phi'],'n21_new_record':r21['R_phi']<0.9843323603923446,'n24_new_record':r24['R_phi']<1.1171677472001178},'landscape_from_n18new':{'n24_2L3':r18['R_phi']+2*0.1524906629536505,'n27_n9C1':r18['R_phi']+0.429682791149131,'n30_n12new':r18['R_phi']+0.5590882802896164,'n30_2K6min':r18['R_phi']+2*0.2968474043413578,'n36_sq':2*r18['R_phi']},'wall':time.time()-t0}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('comparisons',out['comparisons'],'wall',time.time()-t0);print('wrote',OUT)
