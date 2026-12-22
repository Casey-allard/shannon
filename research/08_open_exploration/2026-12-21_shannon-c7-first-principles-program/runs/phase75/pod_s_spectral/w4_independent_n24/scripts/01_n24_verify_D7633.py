#!/usr/bin/env python3
"""Phase75/w4: independent full n24=n21new(D7633)+line verification, all lines, order polish."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'01_n24_verify_D7633.json';P=7;LN=math.log(1/u);rng=np.random.default_rng(757575);t0=time.time()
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
K21=np.array([[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0],[0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],[0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],[0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4],[0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0]],dtype=np.int64)
DL=np.array(list(itertools.product((0,1,6),repeat=10)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=11)),dtype=np.int8);kco7=np.array([k for k in itertools.product(range(7),repeat=7) if k!=(0,)*7],dtype=np.int8);kco8=np.array([k for k in itertools.product(range(7),repeat=8) if k!=(0,)*8],dtype=np.int8)
def codes7(S):
    c=np.zeros(len(S),dtype=np.int32);m=1
    for j in range(7):c+=S[:,j].astype(np.int32)*m;m*=7
    return c
SL=(DL.astype(np.int16)@K21[:,:10].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K21[:,10:].T.astype(np.int16))%P;cL=codes7(SL);cR=codes7(((-SR)%P).astype(np.int16));uL,invL,cntL=np.unique(cL,return_inverse=True,return_counts=True);uR,invR,cntR=np.unique(cR,return_inverse=True,return_counts=True);common,iL,iR=np.intersect1d(uL,uR,return_indices=True);orderL=np.argsort(invL,kind='stable');orderR=np.argsort(invR,kind='stable');startsL=np.concatenate([[0],np.cumsum(cntL)]);startsR=np.concatenate([[0],np.cumsum(cntR)]);lip=[];rip=[]
for k in range(len(common)):
    la=orderL[startsL[iL[k]]:startsL[iL[k]+1]];ra=orderR[startsR[iR[k]]:startsR[iR[k]+1]];lip.append(np.repeat(la,len(ra)));rip.append(np.tile(ra,len(la)))
li=np.concatenate(lip);ri=np.concatenate(rip);D21=np.concatenate([DL[li],DR[ri]],axis=1);w21=np.array([u**int(np.sum(d!=0)) for d in D21]);print('D21',len(D21),'MITM time',round(time.time()-t0,2),flush=True)
# verify K21 hitting/rank
bad21=0
for st in range(0,len(kco7),50000):
    kk=(kco7[st:st+50000].astype(np.int16)@K21.astype(np.int16))%P;bad21+=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)))
r21=statsD(D21,w21);print('K21 rank',np.linalg.matrix_rank(K21),'hitbad',bad21,'Rphi',r21['R_phi'],'R2',r21['R2'],'RJ',r21['R_J'],'Rfull',r21['R_full'],'E',r21['E'],'target',r21['target'],'Cfull',r21['C_full'],'Z',r21['Z'],'t',round(time.time()-t0,2),flush=True)
# hitting lines3
lines3=[];seen=set()
for kv in itertools.product(range(7),repeat=3):
    if kv==(0,0,0):continue
    fn=next(x for x in kv if x!=0);can=tuple((x*pow(fn,-1,7))%7 for x in kv)
    if can in seen:continue
    seen.add(can)
    if all(any((t*kv[i])%7 in (3,4) for i in range(3)) for t in range(1,7)):lines3.append(tuple(int(x) for x in kv))
print('lines3',len(lines3),flush=True)
line_results=[];best=None
D3all=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=np.int8);w3all=np.array([u**int(np.sum(d!=0)) for d in D3all])
for L in lines3:
    Larr=np.array(L,dtype=np.int64);mask=np.all((D3all.astype(np.int16)@Larr.reshape(1,3).T.astype(np.int16))%P==0,axis=1);D3=D3all[mask];w3=w3all[mask]
    K24=np.zeros((8,24),dtype=np.int64);K24[:7,:21]=K21;K24[7,21:]=L
    D24=np.concatenate([np.repeat(D21,len(D3),axis=0),np.tile(D3,(len(D21),1))],axis=1);w24=np.repeat(w21,len(D3))*np.tile(w3,len(D21))
    r24=statsD(D24,w24);rec={'line':list(L),'D3':len(D3),'D24':len(D24),'R_phi':r24['R_phi'],'R2':r24['R2'],'R_J':r24['R_J'],'R_full':r24['R_full'],'E':r24['E'],'target':r24['target'],'C_full':r24['C_full'],'Z':r24['Z']};line_results.append(rec)
    if best is None or rec['R_phi']<best['R_phi']-1e-13:best=rec
    print('line',L,'D24',len(D24),'Rphi',r24['R_phi'],'time',round(time.time()-t0,2),flush=True)
bestline=best['line'];K24=np.zeros((8,24),dtype=np.int64);K24[:7,:21]=K21;K24[7,21:]=bestline
# full hitting/rank K24 chosen line
bad24=0
for st in range(0,len(kco8),30000):
    kk=(kco8[st:st+30000].astype(np.int16)@K24.astype(np.int16))%P;bad24+=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)))
print('K24 rank',np.linalg.matrix_rank(K24),'hitbad',bad24,'time',round(time.time()-t0,2),flush=True)
# order polish within first21 factor using fast_stats random20+swaps30 around baseline D24
D24best=D24;w24best=w24
# reorder D24 for chosen bestline: we need D3best/w3best from last? recompute
Larr=np.array(bestline,dtype=np.int64);mask=np.all((D3all.astype(np.int16)@Larr.reshape(1,3).T.astype(np.int16))%P==0,axis=1);D3b=D3all[mask];w3b=w3all[mask];D24=np.concatenate([np.repeat(D21,len(D3b),axis=0),np.tile(D3b,(len(D21),1))],axis=1);w24=np.repeat(w21,len(D3b))*np.tile(w3b,len(D21))
base=line_results[0];basebest={'R_phi':best['R_phi'],'perm':list(range(24))};tested=0
# permutations only within first21; inter-factor order invariant for blocks but check random full24 too
for tr in range(15):
    p=list(range(24));q=list(rng.permutation(21))+list(range(21,24));st=fs.stats_fast(D24[:,q],w24,24);tested+=1
    if st['R_phi']<basebest['R_phi']-1e-12:basebest={'R_phi':float(st['R_phi']),'perm':q,'R2':float(st['R2'])};print('order improve',basebest['R_phi'],q,flush=True)
print('order random done tested',tested,'best',basebest['R_phi'],'time',round(time.time()-t0,2),flush=True)
out={'K21':K21.tolist(),'K21_verify':{'rank':int(np.linalg.matrix_rank(K21)),'hitting_bad_823542':bad21,'D':len(D21),'metrics':r21},'lines':line_results,'best_line':bestline,'K24':K24.tolist(),'K24_verify':{'rank':int(np.linalg.matrix_rank(K24)),'hitting_bad_5764800':bad24,'D':len(D24),'metrics':next(r for r in line_results if r['line']==bestline)},'order_polish':{'tested':tested,'best':basebest,'improved':basebest['R_phi']<best['R_phi']-1e-12},'comparisons':{'current_n24_record':1.1169961080013877,'new_predicted':1.1131703946954562,'new_record_expected':True},'wall':time.time()-t0}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST line',bestline,'Rphi',best['R_phi'],'R2',best['R2'],'orderbest',basebest['R_phi'],'wall',time.time()-t0);print('wrote',OUT)
