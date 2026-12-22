#!/usr/bin/env python3
"""Phase94/w4: baseline/order-gauge search + C++ full hitting around n30=n21D7721+n9KoptD47."""
import importlib.util,itertools,json,math,pathlib,subprocess,time,numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'01_n30_search.json';P=7;rng=np.random.default_rng(949494);t0=time.time()
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K9=np.array([[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]],dtype=np.int64)
K30=np.zeros((10,30),dtype=np.int64);K30[:7,:21]=K21;K30[7:,21:]=K9
def mitm(K,split):
    K=np.asarray(K,dtype=np.int64)%P;m=K.shape[0];nL,nR=split;DL=np.array(list(itertools.product((0,1,6),repeat=nL)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=nR)),dtype=np.int8);SL=(DL.astype(np.int16)@K[:,:nL].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,nL:].T.astype(np.int16))%P
    def codes(S):
        c=np.zeros(len(S),dtype=np.int32);mul=1
        for j in range(m):c+=S[:,j].astype(np.int32)*mul;mul*=7
        return c
    cL=codes(SL);cR=codes(((-SR)%P).astype(np.int16));uL,invL,cntL=np.unique(cL,return_inverse=True,return_counts=True);uR,invR,cntR=np.unique(cR,return_inverse=True,return_counts=True);common,iL,iR=np.intersect1d(uL,uR,return_indices=True);oL=np.argsort(invL,kind='stable');oR=np.argsort(invR,kind='stable');sL=np.concatenate([[0],np.cumsum(cntL)]);sR=np.concatenate([[0],np.cumsum(cntR)]);lip=[];rip=[]
    for k in range(len(common)):
        la=oL[sL[iL[k]]:sL[iL[k]+1]];ra=oR[sR[iR[k]]:sR[iR[k]+1]];lip.append(np.repeat(la,len(ra)));rip.append(np.tile(ra,len(la)))
    li=np.concatenate(lip);ri=np.concatenate(rip);D=np.concatenate([DL[li],DR[ri]],axis=1);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
D21,w21=mitm(K21,(10,11));D9,w9=mitm(K9,(4,5));print('D21',len(D21),'D9',len(D9),'time',round(time.time()-t0,2),flush=True)
D30=np.concatenate([np.repeat(D21,len(D9),axis=0),np.tile(D9,(len(D21),1))],axis=1);w30=np.repeat(w21,len(D9))*np.tile(w9,len(D21));st=fs.stats_fast(D30,w30,30)
base={'D':len(D30),'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'rank':int(np.linalg.matrix_rank(K30))};print('baseline',base,'time',round(time.time()-t0,2),flush=True)
# compile C++ hit checker
exe=ROOT/'outputs'/'hitcheck30';src=ROOT/'scripts'/'hitcheck30.cpp';subprocess.run(['g++','-O3','-std=c++17','-pthread','-o',str(exe),str(src)],check=True)
kfile=ROOT/'outputs'/'_Kbuf.bin'
def hitval(K,mode):
    K=np.asarray(K,dtype=np.uint8);f=open(kfile,'wb');f.write(K.tobytes());f.close();r=subprocess.run([str(exe),str(kfile),mode],capture_output=True,text=True,check=True);return int(r.stdout.strip().splitlines()[-1])
t1=time.time();badbase=hitval(K30,'full');print('baseline full hit bad',badbase,'time',time.time()-t1,flush=True)
best=dict(base,prov='baseline',K=K30.tolist());archive=[dict(R_phi=base['R_phi'],R2=base['R2'],prov='baseline')];counts={'order':0,'mutation_attempts':0,'accepted_hitting':0};checkpoints=[]
def save(partial=True):
    out={'partial':partial,'baseline':base,'baseline_hitbad_full':badbase,'best':best,'counts':counts,'archive_top10':sorted(archive,key=lambda x:x['R_phi'])[:10],'checkpoints':checkpoints,'wall':time.time()-t0,'note':'FULL product D30 materialized from full MITM factors; full hitting via compiled C++ 7^10-1; order/gauge stats fast; no D-slicing; Phase92 exact_dp bug not used.'};OUT.write_text(json.dumps(out,indent=1)+'\n')
save(True)
# order permutations around baseline: adjacent swaps29 + random swaps15? each stats_fast ~1s: do29 maybe; choose all29 adjacent +5 random =34; track
orders=[]
for i in range(29):
    p=list(range(30));p[i],p[i+1]=p[i+1],p[i];orders.append((f'adj{i}',p))
for tr in range(5):
    p=list(range(30));i,j=rng.choice(30,2,replace=False);p[i],p[j]=p[j],p[i];orders.append((f'rsw{tr}',p))
for nm,p in orders:
    s=fs.stats_fast(D30[:,p],w30,30);counts['order']+=1;archive.append({'R_phi':float(s['R_phi']),'R2':float(s['R2']),'prov':'order_'+nm})
    if s['R_phi']<best['R_phi']-1e-12:best=dict(base,R_phi=float(s['R_phi']),R2=float(s['R2']),R_J=float(s['R_J']),R_full=float(s['R_full']),E=float(s['E_a']),target=float(s['target']),C_full=float(s['C_full']),prov='order_'+nm,order=p);print('ORDER IMPROVE',best['R_phi'],nm,flush=True)
    if counts['order']%10==0:print('order',counts['order'],'Rphi',float(s['R_phi']),'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True);save(True)
print('orders done',counts['order'],'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True);save(True)
# structural attempts 12 with early C++ hit filter
for it in range(12):
    counts['mutation_attempts']+=1;K2=K30.copy();typ=rng.random()
    if typ<0.35:K2[int(rng.integers(0,10)),int(rng.integers(0,30))]=int(rng.integers(0,7))
    elif typ<0.55:
        for _ in range(2):K2[int(rng.integers(0,10)),int(rng.integers(0,30))]=int(rng.integers(0,7))
    elif typ<0.75:
        j=int(rng.integers(0,30));K2[:,j]=rng.integers(0,7,size=10)
    elif typ<0.9:K2[int(rng.integers(0,10))]=K30[int(rng.integers(0,10))]
    else:K2[:7,21:]=(K2[:7,21:]+rng.integers(0,7,size=(7,9)))%7
    if np.linalg.matrix_rank(K2)<10:continue
    b=hitval(K2,'early')
    if b>0:print('mut',it,'early bad reject',b,'time',round(time.time()-t0,2),flush=True);continue
    counts['accepted_hitting']+=1;bf=hitval(K2,'full');print('mut',it,'ACCEPTED hitting fullbad',bf,'time',round(time.time()-t0,2),flush=True);checkpoints.append({'it':it,'fullbad':bf,'wall':time.time()-t0,'note':'accepted hitting but full K30 MITM evaluator not completed in this run; no trusted improved metric'});save(True)
print('done counts',counts,'best',best['R_phi'],'wall',time.time()-t0,flush=True)
out={'partial':False,'stopped_at_wrap':True,'baseline':base,'baseline_hitbad_full':badbase,'best':best,'counts':counts,'genuine_below_baseline':best['R_phi']<1.365863097384830186889-1e-12,'delta_vs_lead_baseline':best['R_phi']-1.365863097384830186889,'Rphi_le0':best['R_phi']<=0,'archive_top10':sorted(archive,key=lambda x:x['R_phi'])[:10],'checkpoints':checkpoints,'wall':time.time()-t0,'note':'FULL product D30 materialized from full MITM factors; compiled C++ hitting full/early; order search only +12 early structural attempts; no trusted full arbitrary K30 MITM evaluator completed for accepted mutations.'}
OUT.write_text(json.dumps(out,indent=2)+'\n')
try: kfile.unlink(); exe.unlink()
except Exception: pass
print('wrote',OUT,'wall',time.time()-t0)
