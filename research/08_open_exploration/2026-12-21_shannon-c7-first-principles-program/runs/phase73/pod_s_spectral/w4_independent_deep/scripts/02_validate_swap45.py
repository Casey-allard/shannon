#!/usr/bin/env python3
"""Phase73/w4: independently validate w1/w2 n21 order swap[4,5] and adjacent-swap polish."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'02_swap45_validation.json';P=7;t0=time.time()
DL=np.array(list(itertools.product((0,1,6),repeat=10)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=11)),dtype=np.int8)
kco=np.array([k for k in itertools.product(range(7),repeat=7) if k!=(0,)*7],dtype=np.int8)
def codes7(S):
    c=np.zeros(len(S),dtype=np.int32);m=1
    for j in range(7):c+=S[:,j].astype(np.int32)*m;m*=7
    return c
def fullD(K):
    K=np.asarray(K,dtype=np.int64)%P;SL=(DL.astype(np.int16)@K[:,:10].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,10:].T.astype(np.int16))%P;cL=codes7(SL);cR=codes7(((-SR)%P).astype(np.int16));uL,invL,cntL=np.unique(cL,return_inverse=True,return_counts=True);uR,invR,cntR=np.unique(cR,return_inverse=True,return_counts=True);common,iL,iR=np.intersect1d(uL,uR,return_indices=True);orderL=np.argsort(invL,kind='stable');orderR=np.argsort(invR,kind='stable');startsL=np.concatenate([[0],np.cumsum(cntL)]);startsR=np.concatenate([[0],np.cumsum(cntR)]);lip=[];rip=[]
    for k in range(len(common)):
        la=orderL[startsL[iL[k]]:startsL[iL[k]+1]];ra=orderR[startsR[iR[k]]:startsR[iR[k]+1]];lip.append(np.repeat(la,len(ra)));rip.append(np.tile(ra,len(la)))
    li=np.concatenate(lip);ri=np.concatenate(rip);D=np.concatenate([DL[li],DR[ri]],axis=1);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
def analyze(K):
    D,w=fullD(K);st=fs.stats_fast(D,w,21);return {'D':len(D),'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'EC':st['EC']}
def hit(K):
    K=np.asarray(K,dtype=np.int16);bad=0
    for st in range(0,len(kco),50000):
        kk=(kco[st:st+50000].astype(np.int16)@K)%P;bad+=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)))
    return bad
K=np.array([[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],[0,1,0,0,0,2,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],[0,0,1,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],[0,0,0,1,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],[0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]],dtype=np.int64)
perm=[0,1,2,3,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20];Ksw=K[:,perm]
rsw=analyze(Ksw);print('swap45 Rphi',rsw['R_phi'],'R2',rsw['R2'],'D',rsw['D'],'time',round(time.time()-t0,2),flush=True)
# adjacent swaps around swap45
best=dict(perm=perm,**rsw);tested=1;rows=[]
for i in range(20):
    p=perm.copy();p[i],p[i+1]=p[i+1],p[i];r=analyze(K[:,p]);tested+=1;rows.append({'swap_adj':[i,i+1],'R_phi':r['R_phi'],'R2':r['R2']})
    if r['R_phi']<best['R_phi']-1e-12:best=dict(perm=p,**r);print('adj improve',best['R_phi'],'p',p,flush=True)
print('adj done tested',tested,'best Rphi',best['R_phi'],'perm',best['perm'],'time',round(time.time()-t0,2),flush=True)
Kbest=K[:,best['perm']];bad=hit(Kbest);print('hit bad',bad,'rank',np.linalg.matrix_rank(Kbest),flush=True)
out={'baseline_current_Rphi':0.9694505041325705,'swap45_perm':perm,'swap45_metrics':rsw,'swap45_matches_lead_0.9689125033622359':abs(rsw['R_phi']-0.9689125033622359)<1e-9,'best_after_adjacent_assessment':{'perm':best['perm'],'D':best['D'],'R_phi':best['R_phi'],'R2':best['R2'],'R_J':best['R_J'],'R_full':best['R_full'],'E':best['E'],'target':best['target'],'C_full':best['C_full'],'EC':best['EC'],'K':Kbest.tolist(),'rank':int(np.linalg.matrix_rank(Kbest)),'hitting_bad_823542':bad},'adjacent_rows':rows,'tested':tested,'wall':time.time()-t0,'note':'full-kernel MITM split10+11 rebuild each candidate; no D-slice shortcut'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST',best['R_phi'],best['perm'],'wall',time.time()-t0);print('wrote',OUT)
