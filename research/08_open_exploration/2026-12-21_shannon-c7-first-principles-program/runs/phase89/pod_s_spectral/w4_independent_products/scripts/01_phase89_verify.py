#!/usr/bin/env python3
"""Phase89/w4: independent full-kernel verification n9 Kopt variants, direct products, additive records."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'01_phase89_verify.json';P=7;t0=time.time()
def boxD(n):
    D=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int8);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
def mitmD(K,split):
    K=np.asarray(K,dtype=np.int64)%P;m=K.shape[0];nL,nR=split;DL=np.array(list(itertools.product((0,1,6),repeat=nL)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=nR)),dtype=np.int8);SL=(DL.astype(np.int16)@K[:,:nL].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,nL:].T.astype(np.int16))%P
    def codes(S):
        c=np.zeros(len(S),dtype=np.int32);mul=1
        for j in range(m):c+=S[:,j].astype(np.int32)*mul;mul*=7
        return c
    cL=codes(SL);cR=codes(((-SR)%P).astype(np.int16));uL,invL,cntL=np.unique(cL,return_inverse=True,return_counts=True);uR,invR,cntR=np.unique(cR,return_inverse=True,return_counts=True);common,iL,iR=np.intersect1d(uL,uR,return_indices=True);oL=np.argsort(invL,kind='stable');oR=np.argsort(invR,kind='stable');sL=np.concatenate([[0],np.cumsum(cntL)]);sR=np.concatenate([[0],np.cumsum(cntR)]);lip=[];rip=[]
    for k in range(len(common)):
        la=oL[sL[iL[k]]:sL[iL[k]+1]];ra=oR[sR[iR[k]]:sR[iR[k]+1]];lip.append(np.repeat(la,len(ra)));rip.append(np.tile(ra,len(la)))
    li=np.concatenate(lip);ri=np.concatenate(rip);D=np.concatenate([DL[li],DR[ri]],axis=1);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
def hit(K):
    m=K.shape[0];ks=np.array(list(itertools.product(range(7),repeat=m)),dtype=np.int8);ks=ks[np.any(ks!=0,axis=1)];bad=0
    for st in range(0,len(ks),100000):
        kk=(ks[st:st+100000].astype(np.int16)@K.astype(np.int16))%P;bad+=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)))
    return {'nonzero':int(len(ks)),'bad':bad,'rank':int(np.linalg.matrix_rank(K))}
def metrics(st):return {'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'EC':st.get('EC')}
# K9 variants
K9_json=np.array([[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]],dtype=np.int64)
K9_w1=np.array([[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]],dtype=np.int64)
D9j,w9j=mitmD(K9_json,(4,5));st9j=fs.stats_fast(D9j,w9j,9);hj=hit(K9_json);print('K9_json D',len(D9j),'Rphi',st9j['R_phi'],'R2',st9j['R2'],'hit',hj,'Z',float(w9j.sum()),flush=True)
D9w,w9w=mitmD(K9_w1,(4,5));st9w=fs.stats_fast(D9w,w9w,9);hw=hit(K9_w1);print('K9_w1 D',len(D9w),'Rphi',st9w['R_phi'],'R2',st9w['R2'],'hit',hw,'Z',float(w9w.sum()),flush=True)
K18=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
D18,w18=mitmD(K18,(9,9));st18=fs.stats_fast(D18,w18,18);h18=hit(K18);print('n18 D',len(D18),'Rphi',st18['R_phi'],flush=True)
D21,w21=mitmD(K21,(10,11));st21=fs.stats_fast(D21,w21,21);h21=hit(K21);print('n21 D',len(D21),'Rphi',st21['R_phi'],flush=True)
D12,w12=mitmD(K12,(6,6));st12=fs.stats_fast(D12,w12,12);h12=hit(K12);print('n12 D',len(D12),'Rphi',st12['R_phi'],flush=True)
# Direct product n18 x n9w1
def cart(D1,w1,D2,w2):
    D=np.concatenate([np.repeat(D1,len(D2),axis=0),np.tile(D2,(len(D1),1))],axis=1);w=np.repeat(w1,len(D2))*np.tile(w2,len(D1));return D,w
D27,w27=cart(D18,w18,D9w,w9w);t1=time.time();st27=fs.stats_fast(D27,w27,27);print('direct n18+n9 D',len(D27),'Rphi',st27['R_phi'],'R2',st27['R2'],'time',round(time.time()-t1,2),flush=True)
D30,w30=cart(D21,w21,D9w,w9w);t1=time.time();st30=fs.stats_fast(D30,w30,30);print('direct n21+n9 D',len(D30),'Rphi',st30['R_phi'],'R2',st30['R2'],'time',round(time.time()-t1,2),flush=True)
# additive records arithmetic
m9=metrics(st9w);m18=metrics(st18);m21=metrics(st21);m12=metrics(st12)
def add(fslist):
    r={'R_phi':sum(x['R_phi'] for x in fslist),'R2':sum(x['R2'] for x in fslist),'R_J':sum(x['R_J'] for x in fslist),'R_full':sum(x['R_full'] for x in fslist),'E':sum(x['E'] for x in fslist),'target':sum(x['target'] for x in fslist),'C_full':1.0,'Z':1.0}
    for x in fslist:r['C_full']*=x['C_full'];r['Z']*=x['Z']
    return r
F={'n9':dict(m9,Z=float(w9w.sum())),'n18':dict(m18,Z=float(w18.sum())),'n21':dict(m21,Z=float(w21.sum())),'n12':dict(m12,Z=float(w12.sum()))}
def rec(parts):
    r=add([F[p] for p in parts]);r['parts']=parts;r['D_product']=1;r['rank']=0
    for p in parts:r['D_product']*=len({'n9':D9w,'n18':D18,'n21':D21,'n12':D12}[p]);r['rank']+= {'n9':3,'n18':6,'n21':7,'n12':4}[p]
    return r
recs={'n48':rec(['n21','n18','n9']),'n51':rec(['n21','n21','n9']),'n54':rec(['n21','n21','n12'])}
# compare direct vs additive
add27=add([F['n18'],F['n9']]);add30=add([F['n21'],F['n9']])
# old DP using old factors excluding new n9 (use old n9 .429682791149131 and prior factors)
oldf={3:(0.1524906629536505,0.08125121108865302,0.08125121108865235,0.08125121108865258,0.7642479631112007,0.4500370470057176,0.5878471827791364,1.3418303776543588),6:(0.2968474043413578,0.17195478994956304,0.14589101945006377,0.04817111107854677,1.7703915576058786,1.0425173858302763,0.33598508935985066,1.8005087623960394),9:(0.429682791149131,0.2614514876514815,0.2026295731376715,-0.047144442520557606,2.9012878582537067,1.7084599282760002,0.18988901942754208,2.4159773526158603),12:(0.5590882802896164,0.3340663669789663,0.25179456745262874,-0.1444046802902026,4.029036883450887,2.372549157898806,0.10772813676838937,3.241831803465),15:(0.6874849560509868,0.425035448063415,0.30796384157477,-0.27497497505775,5.228641366336081,3.078951379573974,0.0605687373390242,4.349988393135243),18:(0.8201487036600299,0.5210083565049737,0.3715502260715797,-0.3661345472349429,6.359843424194515,3.7450739710074648,0.03408358381113028,5.836946568352741),21:(0.9468978101681191,0.6035790071966929,0.4161688672918826,-0.46817531913866617,7.4952505068511135,4.4136727443008965,0.019341592981391726,7.832192218161073),24:(1.09938847312134,0.68483021828534,0.497420078379, -0.38692410805,8.25949846996,4.8637097913,0.011369900944,10.509473441956604)}
lens=sorted(oldf);dp=[None]*55;dp[0]=0.0
for n in range(1,55):
    c=[dp[n-l]+oldf[l][0] for l in lens if l<=n and dp[n-l] is not None]
    if c:dp[n]=min(c)
out={'discrepancy':{'K_json':K9_json.tolist(),'K_json_D':len(D9j),'K_json_Rphi':float(st9j['R_phi']),'K_json_R2':float(st9j['R2']),'K_json_hit':hj,'K_w1_order_optimized':K9_w1.tolist(),'K_w1_D':len(D9w),'K_w1_Rphi':float(st9w['R_phi']),'K_w1_R2':float(st9w['R2']),'K_w1_RJ':float(st9w['R_J']),'K_w1_Rfull':float(st9w['R_full']),'K_w1_E':float(st9w['E_a']),'K_w1_target':float(st9w['target']),'K_w1_Cfull':float(st9w['C_full']),'K_w1_Z':float(w9w.sum()),'K_w1_hit':hw,'resolution':'w1 order_optimized_K is K_w1 (matches Rphi .418965...); PHASE88_RESULTS.json K_json is a different matrix/metrics (see values); use K_w1 as verified n9 record witness.'},'factors':{'n9_w1':F['n9'],'n9_json':dict(metrics(st9j),Z=float(w9j.sum()),D=len(D9j),hit=hj),'n18':F['n18'],'n21':F['n21'],'n12':F['n12']},'direct_products':{'n27_n18_n9':{'D':len(D27),'metrics':metrics(st27),'predicted_additive':add27,'diff_Rphi':float(st27['R_phi'])-add27['R_phi'],'diff_R2':float(st27['R2'])-add27['R2']},'n30_n21_n9':{'D':len(D30),'metrics':metrics(st30),'predicted_additive':add30,'diff_Rphi':float(st30['R_phi'])-add30['R_phi'],'diff_R2':float(st30['R2'])-add30['R2']}},'additive_records':recs,'old_prior_DP_min':{'n48':dp[48],'n51':dp[51],'n54':dp[54]},'comparisons':{'n48_lead_old':2.1906430246775965,'n48_new':recs['n48']['R_phi'],'n48_improvement':2.1906430246775965-recs['n48']['R_phi'],'n48_equivalence':'n39+n9 = n30+n18 = n21+n18+n9','n51_new':recs['n51']['R_phi'],'n51_old_dp':dp[51],'n51_improvement':dp[51]-recs['n51']['R_phi'] if dp[51] else None,'n54_new':recs['n54']['R_phi'],'n54_old_dp':dp[54],'n54_improvement':dp[54]-recs['n54']['R_phi'] if dp[54] else None},'wall':time.time()-t0}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('DONE wall',time.time()-t0);print('discrepancy Rphi json/w1',st9j['R_phi'],st9w['R_phi']);print('n48',recs['n48']['R_phi'],'n51',recs['n51']['R_phi'],'n54',recs['n54']['R_phi']);print('olddp',dp[48],dp[51],dp[54]);print('wrote',OUT)
