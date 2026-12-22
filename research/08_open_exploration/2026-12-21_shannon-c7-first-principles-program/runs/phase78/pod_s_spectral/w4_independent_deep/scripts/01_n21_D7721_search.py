#!/usr/bin/env python3
"""Phase74/w4: full-kernel n21 MITM order polish + small evolution from ordered D7317 record .967705039632162."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'01_n21_D7721_search.json';P=7;rng=np.random.default_rng(787878);t0=time.time()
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
def rref(K):
    A=np.array(K,dtype=np.int64)%P;m,n=A.shape;rows=0
    for col in range(n):
        piv=None
        for r in range(rows,m):
            if A[r,col]%P!=0:piv=r;break
        if piv is None:continue
        A[[rows,piv]]=A[[piv,rows]];inv=pow(int(A[rows,col]),-1,P);A[rows]=(A[rows]*inv)%P
        for r in range(m):
            if r!=rows and A[r,col]%P!=0:A[r]=(A[r]-A[r,col]*A[rows])%P
        rows+=1
        if rows==m:break
    return A[:rows]
Knew=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
p70=json.loads((ROOT.parents[2]/'phase70/pod_s_spectral/w4_product_audit/outputs/01_n21_n24_D2069.json').read_text());K6207=np.array(p70['K21'],dtype=np.int64)
p68=json.loads((ROOT.parents[2]/'phase68/pod_s_spectral/w4_product_audit/outputs/02_final_D563_verify.json').read_text());K6193=np.array(p68['K21'],dtype=np.int64)
p63=json.loads((ROOT.parents[2]/'phase63/pod_s_spectral/w4_independent_products/outputs/01_products.json').read_text());K6273=np.array(p63['products']['n21']['K'],dtype=np.int64)
# validate current
base=analyze(Knew);bad0=hit(Knew);print('ordered base D',base['D'],'Rphi',base['R_phi'],'R2',base['R2'],'hitbad',bad0,'rank',np.linalg.matrix_rank(Knew),'time',round(time.time()-t0,2),flush=True)
best=dict(base,perm=list(range(21)),K=Knew.tolist(),provenance='ordered_record');bestR2=dict(base,K=Knew.tolist());records=[];evals=0

# validate/compare other n21 seeds (full MITM)
extra={}
for nm,KK in [('orderedD7633_959',None),('D7633_base',None),('D7633_ordered960',None),('D6207',K6207),('D6193',K6193),('D6273',K6273)]:
    if KK is None:
        try:
            if nm=='orderedD7633_959':
                pth=ROOT.parents[2]/'phase77/pod_s_spectral/w4_independent_deep/outputs/01_n21_ordered959_search.json'
            elif nm=='D7633_ordered960':
                pth=ROOT.parents[2]/'phase76/pod_s_spectral/w4_independent_deep/outputs/01_n21_D7633_search.json'
            else:
                pth=ROOT.parents[2]/'phase76/pod_s_spectral/w4_independent_deep/outputs/01_n21_D7633_search.json'
            pprev=json.loads(pth.read_text());KK=np.array(pprev['best_Rphi']['K'],dtype=np.int64)
        except Exception:continue
    try:
        rr=analyze(KK);extra[nm]={'D':rr['D'],'R_phi':rr['R_phi'],'R2':rr['R2'],'hitbad':hit(KK)};print('extra seed',nm,extra[nm],flush=True)
    except Exception as e:print('extra seed fail',nm,e,flush=True)
# adjacent swaps all20
for i in range(20):
    perm=list(range(21));perm[i],perm[i+1]=perm[i+1],perm[i];r=analyze(Knew[:,perm]);evals+=1
    if r['R_phi']<best['R_phi']-1e-12:best=dict(r,perm=perm,K=Knew[:,perm].tolist(),provenance='adjacent_swap');print('adj improve',best['R_phi'],perm,'time',round(time.time()-t0,2),flush=True)
print('adjacent done evals',evals,'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
# random swap hillclimb 30 attempts around best order
perm=list(best['perm']);cur=best['R_phi'];Kbase=Knew
for it in range(30):
    j1,j2=rng.choice(21,2,replace=False);p2=perm.copy();p2[j1],p2[j2]=p2[j2],p2[j1];r=analyze(Kbase[:,p2]);evals+=1
    if r['R_phi']<cur-1e-12:cur=r['R_phi'];perm=p2;best=dict(r,perm=p2,K=Kbase[:,p2].tolist(),provenance='random_swap_hill');print('swap improve',best['R_phi'],perm,'time',round(time.time()-t0,2),flush=True)
print('swap hill done evals',evals,'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
# small subspace mutation attempts around best K (order fixed): 30 attempts, hitting filter
K=np.array(best['K'],dtype=np.int64);attempts=0;valid=0
for it in range(120):
    attempts+=1;K2=K.copy();typ=rng.random()
    if typ<0.55:
        i=int(rng.integers(0,7));j=int(rng.integers(0,21));v=int(rng.integers(0,7))
        if v==K2[i,j]:continue
        K2[i,j]=v
    elif typ<0.72:
        for _ in range(2):K2[int(rng.integers(0,7)),int(rng.integers(0,21))]=int(rng.integers(0,7))
    elif typ<0.89:
        i=int(rng.integers(0,7));K2[i]=rng.integers(0,7,size=21)
    else:
        other=Knew;K2[int(rng.integers(0,7))]=other[int(rng.integers(0,7))]
    K2=rref(K2)
    if len(K2)<7 or hit(K2)>0:continue
    valid+=1;r=analyze(K2);evals+=1
    if r['R_phi']<best['R_phi']-1e-12:best=dict(r,perm=list(range(21)),K=K2.tolist(),provenance='mutation');print('mut improve',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
    if r['R2']<bestR2['R2']:bestR2=dict(r,K=K2.tolist())
print('mut done attempts',attempts,'valid',valid,'evals',evals,'time',round(time.time()-t0,2),flush=True)
# validate best
Kb=np.array(best['K'],dtype=np.int64);best['rank']=int(np.linalg.matrix_rank(Kb));best['hitting_bad_823542']=hit(Kb);best['hitfull']=best['hitting_bad_823542']==0
out={'extra_seeds':extra,'baseline_ordered':base,'baseline_hit_bad':bad0,'baseline_rank':int(np.linalg.matrix_rank(Knew)),'best_Rphi':best,'best_R2':bestR2,'evals_full_mitm':evals,'mutation_attempts':attempts,'mutation_valid':valid,'genuine_below_baseline':best['R_phi']<0.967705039632162-1e-12,'Rphi_delta_vs_baseline':best['R_phi']-0.9468978101681191,'Rphi_le0':best['R_phi']<=0,'wall':time.time()-t0,'note':'full-kernel MITM split10+11 every eval; adjacent/random swap order polish + small hitting-filtered mutation search.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST',best['R_phi'],'R2',best['R2'],'D',best['D'],'perm',best['perm'],'rank',best['rank'],'hitbad',best['hitting_bad_823542'],'evals',evals,'wall',time.time()-t0);print('wrote',OUT)
