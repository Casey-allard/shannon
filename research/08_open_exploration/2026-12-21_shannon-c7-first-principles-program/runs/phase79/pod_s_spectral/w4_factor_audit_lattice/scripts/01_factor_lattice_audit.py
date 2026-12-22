#!/usr/bin/env python3
"""Phase79/w4: independent full-kernel factor witness audit + additive lattice DP minima."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_factor_lattice_audit.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u);t0=time.time()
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
def filter_box(n,K):
    D,wt=boxD(n);K=np.asarray(K,dtype=np.int64)%P;mask=np.all((D.astype(np.int16)@K.T.astype(np.int16))%P==0,axis=1);return D[mask],wt[mask]
def mitmD(K,split):
    m,n=K.shape;nL,nR=split;DL=np.array(list(itertools.product((0,1,6),repeat=nL)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=nR)),dtype=np.int8)
    SL=(DL.astype(np.int16)@K[:,:nL].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,nL:].T.astype(np.int16))%P
    def codes(S):
        c=np.zeros(len(S),dtype=np.int32);mul=1
        for j in range(m):c+=S[:,j].astype(np.int32)*mul;mul*=7
        return c
    cL=codes(SL);cR=codes(((-SR)%P).astype(np.int16));uL,invL,cntL=np.unique(cL,return_inverse=True,return_counts=True);uR,invR,cntR=np.unique(cR,return_inverse=True,return_counts=True);common,iL,iR=np.intersect1d(uL,uR,return_indices=True);oL=np.argsort(invL,kind='stable');oR=np.argsort(invR,kind='stable');sL=np.concatenate([[0],np.cumsum(cntL)]);sR=np.concatenate([[0],np.cumsum(cntR)]);lip=[];rip=[]
    for k in range(len(common)):
        la=oL[sL[iL[k]]:sL[iL[k]+1]];ra=oR[sR[iR[k]]:sR[iR[k]+1]];lip.append(np.repeat(la,len(ra)));rip.append(np.tile(ra,len(la)))
    li=np.concatenate(lip);ri=np.concatenate(rip);D=np.concatenate([DL[li],DR[ri]],axis=1);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
def hitcheck(K,maxchunk=50000):
    m,n=K.shape;ks=np.array(list(itertools.product(range(7),repeat=m)),dtype=np.int8);ks=ks[np.any(ks!=0,axis=1)];bad=0
    for st in range(0,len(ks),maxchunk):
        kk=(ks[st:st+maxchunk].astype(np.int16)@K.astype(np.int16))%P;bad+=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)))
    return {'nonzero':int(len(ks)),'bad':bad,'rank':int(np.linalg.matrix_rank(K))}
# factor witnesses
K3=np.array([[1,2,3]],dtype=np.int64)
K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=np.int64)
K9=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
K15=np.array([[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]],dtype=np.int64)
K18=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K24=np.zeros((8,24),dtype=np.int64);K24[:7,:21]=K21;K24[7,21:]=[1,2,3]
factors={}
# direct small
for name,K,n in [('n3_line',K3,3),('n6_min',K6,6),('n9_C1',K9,9),('n12_current',K12,12)]:
    D,wt=filter_box(n,K);r=statsD(D,wt);hv=hitcheck(K);factors[name]={'K':K.tolist(),'metrics':r,'hit':hv};print(name,'D',len(D),'Rphi',r['R_phi'],'R2',r['R2'],'hit',hv,flush=True)
# MITM for n15,18,21
for name,K,split,n in [('n15_final',K15,(7,8),15),('n18_new',K18,(9,9),18),('n21_current',K21,(10,11),21)]:
    D,wt=mitmD(K,split);r=statsD(D,wt);hv=hitcheck(K);factors[name]={'K':K.tolist(),'metrics':r,'hit':hv};print(name,'D',len(D),'Rphi',r['R_phi'],'R2',r['R2'],'hit',hv,'time',round(time.time()-t0,2),flush=True)
# n24 direct product D of D21 and D3 line
D21,_=mitmD(K21,(10,11));w21=np.array([u**int(np.sum(d!=0)) for d in D21]);D3,w3=filter_box(3,K3);D24=np.concatenate([np.repeat(D21,len(D3),axis=0),np.tile(D3,(len(D21),1))],axis=1);w24=np.repeat(w21,len(D3))*np.tile(w3,len(D21));r24=statsD(D24,w24);hv24=hitcheck(K24);factors['n24_current']={'K':K24.tolist(),'metrics':r24,'hit':hv24};print('n24_current D',len(D24),'Rphi',r24['R_phi'],'R2',r24['R2'],'hit',hv24,'time',round(time.time()-t0,2),flush=True)
# additivity n24 = n21 + n3
m21=factors['n21_current']['metrics'];m3=factors['n3_line']['metrics']
# DP additive up to48 using factors lengths 3,6,9,12,15,18,21,24 best per length
best_by_len={3:('n3_line',factors['n3_line']['metrics']),6:('n6_min',factors['n6_min']['metrics']),9:('n9_C1',factors['n9_C1']['metrics']),12:('n12_current',factors['n12_current']['metrics']),15:('n15_final',factors['n15_final']['metrics']),18:('n18_new',factors['n18_new']['metrics']),21:('n21_current',factors['n21_current']['metrics']),24:('n24_current',factors['n24_current']['metrics'])}
# ensure n24 factor metrics equals additive
Nmax=48;dp=[None]*(Nmax+1);dp[0]={'R_phi':0.0,'R2':0.0,'R_J':0.0,'R_full':0.0,'E':0.0,'target':0.0,'C_full':1.0,'Z':1.0,'decomp':[]}
for n in range(1,Nmax+1):
    cands=[]
    for l,(nm,m) in best_by_len.items():
        if l<=n and dp[n-l] is not None:
            prev=dp[n-l];cand={'R_phi':prev['R_phi']+m['R_phi'],'R2':prev['R2']+m['R2'],'R_J':prev['R_J']+m['R_J'],'R_full':prev['R_full']+m['R_full'],'E':prev['E']+m['E'],'target':prev['target']+m['target'],'C_full':prev['C_full']*m['C_full'],'Z':prev['Z']*m['Z'],'decomp':prev['decomp']+[nm]};cands.append(cand)
    if cands:dp[n]=min(cands,key=lambda c:c['R_phi'])
targets=[27,33,36,39,42,45,48]
oldmins={27:1.2465732363406032,33:1.5076336597110167,36:1.6402974073200598,39:1.7808284354017636,42:1.9213594634834674}
land={}
for n in targets:
    land[n]=dp[n];print('DP',n,'Rphi',dp[n]['R_phi'],'R2',dp[n]['R2'],'decomp',dp[n]['decomp'],'old',oldmins.get(n),'delta',None if n not in oldmins else dp[n]['R_phi']-oldmins[n],flush=True)
# explicit lifts requested
lifts={
 'n27_n21_n6':{'R_phi':m21['R_phi']+factors['n6_min']['metrics']['R_phi'],'R2':m21['R2']+factors['n6_min']['metrics']['R2'],'decomp':['n21_current','n6_min']},
 'n33_n21_n12':{'R_phi':m21['R_phi']+factors['n12_current']['metrics']['R_phi'],'R2':m21['R2']+factors['n12_current']['metrics']['R2'],'decomp':['n21_current','n12_current']},
 'n36_n21_n15':{'R_phi':m21['R_phi']+factors['n15_final']['metrics']['R_phi'],'R2':m21['R2']+factors['n15_final']['metrics']['R2'],'decomp':['n21_current','n15_final']},
 'n39_n21_n18':{'R_phi':m21['R_phi']+factors['n18_new']['metrics']['R_phi'],'R2':m21['R2']+factors['n18_new']['metrics']['R2'],'decomp':['n21_current','n18_new']},
 'n42_n21_sq':{'R_phi':2*m21['R_phi'],'R2':2*m21['R2'],'decomp':['n21_current','n21_current']},
 'n45_n24_n21':{'R_phi':r24['R_phi']+m21['R_phi'],'R2':r24['R2']+m21['R2'],'decomp':['n24_current','n21_current']},
 'n48_n21_n27':{'R_phi':m21['R_phi']+dp[27]['R_phi'],'R2':m21['R2']+dp[27]['R2'],'decomp':['n21_current']+dp[27]['decomp']}
}
out={'factors':factors,'n24_additivity':{'product':r24,'predicted':{'R_phi':m21['R_phi']+m3['R_phi'],'R2':m21['R2']+m3['R2'],'R_J':m21['R_J']+m3['R_J'],'R_full':m21['R_full']+m3['R_full'],'E':m21['E']+m3['E'],'target':m21['target']+m3['target'],'C_full':m21['C_full']*m3['C_full'],'Z':m21['Z']*m3['Z']}},'additive_lattice_DP':land,'explicit_lifts':lifts,'old_minima_reported':oldmins,'wall':time.time()-t0}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('lifts',lifts);print('wrote',OUT,'wall',time.time()-t0)
