#!/usr/bin/env python3
"""Phase85/w4: full-kernel MITM7+8 n15 random-gauge/order/structural mutation SA search from D563."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'02_n15_deep_sa.json';P=7;rng=np.random.default_rng(858586);t0=time.time()
K15=np.array([[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]],dtype=np.int64)
DL=np.array(list(itertools.product((0,1,6),repeat=7)),dtype=np.int8);DR=np.array(list(itertools.product((0,1,6),repeat=8)),dtype=np.int8);kco=np.array([k for k in itertools.product(range(7),repeat=5) if k!=(0,)*5],dtype=np.int16)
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
def hit(K):
    kk=(kco@np.asarray(K,dtype=np.int16))%P;return int(np.sum(~np.any((kk==3)|(kk==4),axis=1)))
def fullD(K):
    K=np.asarray(K,dtype=np.int64)%P;SL=(DL.astype(np.int16)@K[:,:7].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,7:].T.astype(np.int16))%P
    def codes(S):
        c=np.zeros(len(S),dtype=np.int32);m=1
        for j in range(5):c+=S[:,j].astype(np.int32)*m;m*=7
        return c
    cL=codes(SL);cR=codes(((-SR)%P).astype(np.int16));uL,invL,cntL=np.unique(cL,return_inverse=True,return_counts=True);uR,invR,cntR=np.unique(cR,return_inverse=True,return_counts=True);common,iL,iR=np.intersect1d(uL,uR,return_indices=True);oL=np.argsort(invL,kind='stable');oR=np.argsort(invR,kind='stable');sL=np.concatenate([[0],np.cumsum(cntL)]);sR=np.concatenate([[0],np.cumsum(cntR)]);lip=[];rip=[]
    for k in range(len(common)):
        la=oL[sL[iL[k]]:sL[iL[k]+1]];ra=oR[sR[iR[k]]:sR[iR[k]+1]];lip.append(np.repeat(la,len(ra)));rip.append(np.tile(ra,len(la)))
    li=np.concatenate(lip);ri=np.concatenate(rip);D=np.concatenate([DL[li],DR[ri]],axis=1);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
def analyze(K):
    D,w=fullD(K);st=fs.stats_fast(D,w,15);return {'D':len(D),'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'EC':st['EC']}
base=analyze(K15);badbase=hit(K15);rankbase=int(np.linalg.matrix_rank(K15));print('baseline D',base['D'],'Rphi',base['R_phi'],'R2',base['R2'],'hitbad',badbase,'rank',rankbase,'time',round(time.time()-t0,2),flush=True)
best=dict(base,perm=list(range(15)),prov='current_baseline');archive=[dict(R_phi=base['R_phi'],R2=base['R2'],K=K15.tolist(),prov='baseline')];checkpoints=[];evalorder=0;evalmut=0;attempts=0;accepted=0
def save():
    out={'partial':True,'baseline':base,'baseline_hitbad':badbase,'baseline_rank':rankbase,'best_Rphi':best,'best_K':best.get('K',K15[:,best['perm']]).tolist(),'eval_order':evalorder,'eval_mutations_accepted':evalmut,'mutation_attempts':attempts,'accepted':accepted,'archive_top10':sorted(archive,key=lambda x:x['R_phi'])[:10],'checkpoints':checkpoints,'wall':time.time()-t0,'note':'FULL-KERNEL MITM7+8 D/stats; full hitting16806; no D-slicing.'};OUT.write_text(json.dumps(out,indent=1)+'\n')
# order: adjacent swaps14 + random swaps30 (hit invariant, full MITM each)
orders=[]
for i in range(14):
    p=list(range(15));p[i],p[i+1]=p[i+1],p[i];orders.append(('adj'+str(i),p))
for tr in range(30):
    p=list(range(15));i,j=rng.choice(15,2,replace=False);p[i],p[j]=p[j],p[i];orders.append(('rswap'+str(tr),p))
for nm,p in orders:
    r=analyze(K15[:,p]);evalorder+=1;archive.append({'R_phi':r['R_phi'],'R2':r['R2'],'K':K15[:,p].tolist(),'prov':'order_'+nm})
    if r['R_phi']<best['R_phi']-1e-12:best=dict(r,prov='order_'+nm,perm=p);print('ORDER IMPROVE',best['R_phi'],nm,flush=True)
print('orders done',evalorder,'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True);save()
# gauge candidates 10 random col perm/sign + rowGL5
for tr in range(10):
    p=list(rng.permutation(15));sgn=rng.choice([1,6],size=15);K=K15[:,p]*sgn[None,:]%P
    if tr%2==0:
        R=np.eye(5,dtype=np.int64)
        for _ in range(3):
            i,j=rng.choice(5,2,replace=False);R[i]=(R[i]+int(rng.integers(1,7))*R[j])%P
        K=rref(R@K)
    r=analyze(K);evalorder+=1;archive.append({'R_phi':r['R_phi'],'R2':r['R2'],'K':K.tolist(),'prov':f'gauge_{tr}'})
    if r['R_phi']<best['R_phi']-1e-12:best=dict(r,prov=f'gauge_{tr}',K=K.tolist());print('GAUGE IMPROVE',best['R_phi'],tr,flush=True)
    if tr%5==0:print('gauge',tr,'Rphi',r['R_phi'],'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
save()
# structural SA/ILS attempts 260 with full hitting filter; accepted full MITM/stats
Kcur=K15.copy();cur=base['R_phi']
restart_count=0
for it in range(1600):
    attempts+=1;K2=Kcur.copy();typ=rng.random()
    if typ<0.30:
        i=int(rng.integers(0,5));j=int(rng.integers(0,15));K2[i,j]=int(rng.integers(0,7))
    elif typ<0.46:
        for _ in range(2):K2[int(rng.integers(0,5)),int(rng.integers(0,15))]=int(rng.integers(0,7))
    elif typ<0.62:
        j=int(rng.integers(0,15));K2[:,j]=rng.integers(0,7,size=5)
    elif typ<0.76:
        i=int(rng.integers(0,5));K2[i]=rng.integers(0,7,size=15)
    elif typ<0.86:
        K2[int(rng.integers(0,5))]=K15[int(rng.integers(0,5))]
    elif typ<0.93:
        j=int(rng.integers(0,15));K2[:,j]=(K2[:,j]+K2[:,int(rng.integers(0,15))])%P
    else:
        i,j=rng.choice(5,2,replace=False);K2[i]=(K2[i]+int(rng.integers(1,7))*K2[j])%P
    K2=rref(K2)
    if len(K2)<5:continue
    if hit(K2)>0:continue
    accepted+=1;r=analyze(K2);evalmut+=1;archive.append({'R_phi':r['R_phi'],'R2':r['R2'],'K':K2.tolist(),'prov':f'mut_{it}'})
    if r['R_phi']<best['R_phi']-1e-12:best=dict(r,prov=f'mut_{it}',K=K2.tolist());print('MUT IMPROVE',best['R_phi'],'it',it,'time',round(time.time()-t0,2),flush=True)
    T=0.0008*(1-(it%400)/400)+1e-5;delta=r['R_phi']-cur
    if delta<0 or rng.random()<math.exp(-delta/T):Kcur=K2;cur=r['R_phi']
    if accepted%50==0:
        checkpoints.append({'attempts':attempts,'accepted':accepted,'evalmut':evalmut,'wall':time.time()-t0,'best':best['R_phi']});save();print('mut attempts',attempts,'accepted',accepted,'Rphi',r['R_phi'],'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
print('search done attempts',attempts,'accepted',accepted,'evalmut',evalmut,'evalorder',evalorder,'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
# validate best K/baseline? best if K present else original ordered
if 'K' in best:
    Kb=np.array(best['K'],dtype=np.int64);badb=hit(Kb);rankb=int(np.linalg.matrix_rank(Kb))
elif 'perm' in best and best['perm']!=list(range(15)):
    Kb=K15[:,best['perm']];badb=badbase;rankb=int(np.linalg.matrix_rank(Kb))
else:
    Kb=K15;badb=badbase;rankb=rankbase
stb=fs.stats_fast(*fullD(Kb),15) if False else None
# recompute best full via analyze to be safe
rb=analyze(Kb);print('BEST final',rb['R_phi'],'R2',rb['R2'],'D',rb['D'],'rank',rankb,'hitbad',badb,'wall',time.time()-t0,flush=True)
out={'baseline':base,'baseline_hitbad':badbase,'baseline_rank':rankbase,'best':dict(rb,K=Kb.tolist(),rank=rankb,hitbad=badb,prov=best.get('prov','current_baseline')),'eval_order':evalorder,'gauge_evals':10,'mutation_attempts':attempts,'accepted_hitting':accepted,'eval_mutations_accepted':evalmut,'genuine_below_baseline':rb['R_phi']<0.6874849560509868-1e-12,'delta_vs_baseline':rb['R_phi']-0.6874849560509868,'Rphi_le0':rb['R_phi']<=0,'archive_top10':sorted(archive,key=lambda x:x['R_phi'])[:10],'checkpoints':checkpoints,'wall':time.time()-t0,'partial':False,'note':'FULL-KERNEL MITM7+8 D/stats; full hitting16806 on baseline+best; order/gauge/mutation fullD each accepted; no D-slicing.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('wrote',OUT)
