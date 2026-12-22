#!/usr/bin/env python3
"""Phase66/w4: independent construction/verification n18=n15new+L3 and additive audit."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_n18_verify.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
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
K15=np.array([[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]],dtype=np.int64)
L=np.array([1,2,3],dtype=np.int64)
# MITM D15
DL=np.array(list(itertools.product((0,1,6),repeat=7)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=8)),dtype=np.int8)
SL=(DL.astype(np.int16)@K15[:,:7].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K15[:,7:].T.astype(np.int16))%P
def codes(S):
    c=np.zeros(len(S),dtype=np.int32);m=1
    for j in range(5):c+=S[:,j].astype(np.int32)*m;m*=7
    return c
cL=codes(SL);cR=codes(SR);d={}
for i,c in enumerate(cL.tolist()):d.setdefault(c,[]).append(i)
li=[];ri=[]
for j,row in enumerate(SR):
    t=(-row)%P;c=0;m=1
    for x in t:c+=int(x)*m;m*=7
    arr=d.get(c)
    if arr:
        for i in arr:li.append(i);ri.append(j)
D15=np.concatenate([DL[np.array(li,dtype=np.int64)],DR[np.array(ri,dtype=np.int64)]],axis=1);w15=np.array([u**int(np.sum(d!=0)) for d in D15])
r15=statsD(D15,w15);print('D15',len(D15),'Rphi',r15['R_phi'],'R2',r15['R2'],'Z',r15['Z'],'Cfull',r15['C_full'],flush=True)
# D3 line
D3=np.array([d for d in itertools.product((0,1,6),repeat=3) if sum(int(L[i])*d[i] for i in range(3))%P==0],dtype=np.int8);w3=np.array([u**int(np.sum(d!=0)) for d in D3]);r3=statsD(D3,w3);print('D3',len(D3),'Rphi',r3['R_phi'],'Z',r3['Z'],'Cfull',r3['C_full'],flush=True)
# K18 full
K18=np.zeros((6,18),dtype=np.int64);K18[:5,:15]=K15;K18[5,15:]=L
# D18 cart
D18=np.concatenate([np.repeat(D15,len(D3),axis=0),np.tile(D3,(len(D15),1))],axis=1);w18=np.repeat(w15,len(D3))*np.tile(w3,len(D15));r18=statsD(D18,w18)
# hitting/rank
kco6=np.array([k for k in itertools.product(range(7),repeat=6) if k!=(0,)*6],dtype=np.int16);kk=(kco6@K18)%P;bad=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)));rank=int(np.linalg.matrix_rank(K18))
print('n18 D',len(D18),'rank',rank,'bad',bad,'Rphi',r18['R_phi'],'R2',r18['R2'],'RJ',r18['R_J'],'Rfull',r18['R_full'],'E',r18['E'],'target',r18['target'],'Cfull',r18['C_full'],flush=True)
# factor scans
K6c={'K6min':np.array([[0,2,0,6,4,0],[2,2,6,0,2,4]]),'K6bestR2':np.array([[1,0,5,5,1,4],[1,1,5,6,3,0]]),'Kstar':np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]])}
# factor metrics known from phase64 table read
p64=json.loads((ROOT.parents[2]/'phase64/pod_s_spectral/w4_independent_ratios/outputs/01_ratios.json').read_text());cr=p64['crystals']
# lines all same .1524906629536505
out={'K15':K15.tolist(),'K18':K18.tolist(),'factors':{'n15new':r15,'L3':r3},'n18':{'rank':rank,'hitting_nonzero':int(len(kco6)),'hitting_bad':bad,'D_size':len(D18),'metrics':r18},'comparisons':{
 'new_n15new_L3_Rphi':r18['R_phi'],'phase63_n12new_K6min_Rphi':0.8559356846309742,'old_n9phi2_Rphi':0.8593655822982615,'old_D141_K6min_Rphi':0.8661007125504785,'predicted_additive_Rphi':r15['R_phi']+r3['R_phi'],'new_improves_phase63_by':0.8559356846309742-r18['R_phi']},'additivity':{
 'predicted_R2':r15['R2']+r3['R2'],'predicted_RJ':r15['R_J']+r3['R_J'],'predicted_Rfull':r15['R_full']+r3['R_full'],'predicted_E':r15['E']+r3['E'],'predicted_target':r15['target']+r3['target'],'predicted_Z':r15['Z']*r3['Z'],'predicted_Cfull':r15['C_full']*r3['C_full']},'landscape_n15new_products':{
 'n15new+Rphi_line2_Rphi':r15['R_phi']+2*0.1524906629536505,'n15new+K6min_n21_Rphi':r15['R_phi']+0.29684740434135803,'n15new+n9bestRphi_n24_Rphi':r15['R_phi']+0.42968279114913077,'n15new+n12new_n27_Rphi':r15['R_phi']+0.5590882802896164,'n15new_x2_n30_Rphi':2*r15['R_phi'],'current_n21_best':0.9887710714387765 ,'current_n24_reference':1.118176561},
 'wall':time.time()-t0}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('comparisons',out['comparisons'],'wall',time.time()-t0);print('wrote',OUT)
