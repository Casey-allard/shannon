#!/usr/bin/env python3
"""Phase84/w4: full-kernel n18 all720 order search + random gauge/structural search from D2069."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
P52=ROOT.parents[2]/'phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py';spec=importlib.util.spec_from_file_location('fs',P52);fs=importlib.util.module_from_spec(spec);spec.loader.exec_module(fs);u=fs.U1
OUT=ROOT/'outputs'/'01_n18_gauge_order_search.json';P=7;rng=np.random.default_rng(848484);t0=time.time()
K18=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
DL=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int8);DR=DL;kco=np.array([k for k in itertools.product(range(7),repeat=6) if k!=(0,)*6],dtype=np.int16)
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
    Kf=np.asarray(K,dtype=np.int16);bad=0
    for st in range(0,len(kco),40000):
        kk=(kco[st:st+40000].astype(np.int16)@Kf)%P;bad+=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)))
    return bad
def fullD(K):
    K=np.asarray(K,dtype=np.int64)%P;SL=(DL.astype(np.int16)@K[:,:9].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,9:].T.astype(np.int16))%P
    def codes(S):
        c=np.zeros(len(S),dtype=np.int32);m=1
        for j in range(6):c+=S[:,j].astype(np.int32)*m;m*=7
        return c
    cL=codes(SL);cR=codes(((-SR)%P).astype(np.int16));uL,invL,cntL=np.unique(cL,return_inverse=True,return_counts=True);uR,invR,cntR=np.unique(cR,return_inverse=True,return_counts=True);common,iL,iR=np.intersect1d(uL,uR,return_indices=True);oL=np.argsort(invL,kind='stable');oR=np.argsort(invR,kind='stable');sL=np.concatenate([[0],np.cumsum(cntL)]);sR=np.concatenate([[0],np.cumsum(cntR)]);lip=[];rip=[]
    for k in range(len(common)):
        la=oL[sL[iL[k]]:sL[iL[k]+1]];ra=oR[sR[iR[k]]:sR[iR[k]+1]];lip.append(np.repeat(la,len(ra)));rip.append(np.tile(ra,len(la)))
    li=np.concatenate(lip);ri=np.concatenate(rip);D=np.concatenate([DL[li],DR[ri]],axis=1);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return D,wt
Dbase,wbase=fullD(K18);stbase=fs.stats_fast(Dbase,wbase,18);badbase=hit(K18);print('baseline D',len(Dbase),'Rphi',stbase['R_phi'],'R2',stbase['R2'],'hitbad',badbase,'rank',np.linalg.matrix_rank(K18),'time',round(time.time()-t0,2),flush=True)
best={'R_phi':float(stbase['R_phi']),'R2':float(stbase['R2']),'perm':list(range(18)),'prov':'baseline','D':len(Dbase)};archive=[dict(best)];checkpoints=[]
# all 720 order perms of fixed D
order_evals=0
for perm in itertools.permutations(range(18)):
    st=fs.stats_fast(Dbase[:,perm],wbase,18);order_evals+=1
    r={'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'perm':list(perm)}
    if r['R_phi']<best['R_phi']-1e-12:best=dict(r,prov='order_'+str(perm));print('ORDER IMPROVE',best['R_phi'],perm,'time',round(time.time()-t0,2),flush=True);archive.append(dict(best))
    if order_evals%180==0:
        checkpoints.append({'stage':'order','evals':order_evals,'wall':time.time()-t0,'best':best['R_phi']});
        OUT.write_text(json.dumps({'partial':True,'checkpoint':checkpoints[-1],'best':best,'order_evals':order_evals,'wall':time.time()-t0},indent=1)+'\n')
print('orders done',order_evals,'best',best['R_phi'],'perm',best['perm'],'time',round(time.time()-t0,2),flush=True)
# gauge/order random rowGL6 etc 10
gauge_evals=0
for tr in range(10):
    p=list(rng.permutation(18));sgn=rng.choice([1,6],size=18);K=K18[:,p]*sgn[None,:]%P
    if tr%2==0:
        R=np.eye(6,dtype=np.int64)
        for _ in range(3):
            i,j=rng.choice(6,2,replace=False);R[i]=(R[i]+int(rng.integers(1,7))*R[j])%P
        K=rref(R@K)
    D,w=fullD(K);st=fs.stats_fast(D,w,18);gauge_evals+=1;r={'R_phi':float(st['R_phi']),'R2':float(st['R2']),'prov':f'gauge_{tr}','D':len(D),'K':K.tolist()}
    if r['R_phi']<best['R_phi']-1e-12:best=dict(r);print('GAUGE IMPROVE',best['R_phi'],tr,flush=True);archive.append(dict(best))
    if tr%5==0:print('gauge',gauge_evals,'Rphi',r['R_phi'],'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
# structural mutations attempts 60 with full hit filter; accepted full MITM
attempts=0;accepted=0
for it in range(60):
    attempts+=1;K2=K18.copy();typ=rng.random()
    if typ<0.32:
        i=int(rng.integers(0,6));j=int(rng.integers(0,18));K2[i,j]=int(rng.integers(0,7))
    elif typ<0.50:
        for _ in range(2):K2[int(rng.integers(0,6)),int(rng.integers(0,18))]=int(rng.integers(0,7))
    elif typ<0.66:
        j=int(rng.integers(0,18));K2[:,j]=rng.integers(0,7,size=6)
    elif typ<0.80:
        i=int(rng.integers(0,6));K2[i]=rng.integers(0,7,size=18)
    elif typ<0.90:
        K2[int(rng.integers(0,6))]=K18[int(rng.integers(0,6))]
    else:
        K2[int(rng.integers(0,6)),int(rng.integers(0,18))]=(K2[int(rng.integers(0,6)),int(rng.integers(0,18))]+int(rng.integers(1,7)))%7
    K2=rref(K2)
    if len(K2)<6:continue
    if hit(K2)>0:continue
    accepted+=1;D,w=fullD(K2);st=fs.stats_fast(D,w,18);r={'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'K':K2.tolist(),'D':len(D),'prov':f'mut_{it}'}
    if r['R_phi']<best['R_phi']-1e-12:best=dict(r);print('MUT IMPROVE',best['R_phi'],'it',it,flush=True);archive.append(dict(best))
    print('mut accepted',it,'accepted',accepted,'Rphi',r['R_phi'],'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
    if accepted%5==0:
        checkpoints.append({'stage':'mutation','attempts':attempts,'accepted':accepted,'wall':time.time()-t0,'best':best['R_phi']});OUT.write_text(json.dumps({'partial':True,'checkpoint':checkpoints[-1],'best':best,'order_evals':order_evals,'gauge_evals':gauge_evals,'accepted_mut':accepted,'attempts':attempts,'wall':time.time()-t0},indent=1)+'\n')
    if accepted>=12:break
print('search done order',order_evals,'gauge',gauge_evals,'attempts',attempts,'accepted',accepted,'best',best['R_phi'],'time',round(time.time()-t0,2),flush=True)
# final validation best
if 'K' in best:
    Kb=np.array(best['K'],dtype=np.int64);Db,wb=fullD(Kb);badtop=hit(Kb)
elif 'order' in best:
    p=best['perm'];Kb=K18[:,p];Db=Dbase[:,p];wb=wbase;badtop=badbase
else:
    Kb=K18;Db=Dbase;wb=wbase;badtop=badbase
# ensure final own stats
stb=fs.stats_fast(Db,wb,18);rankb=int(np.linalg.matrix_rank(Kb));print('BEST final Rphi',stb['R_phi'],'R2',stb['R2'],'D',len(Db),'rank',rankb,'hitbad',badtop,'wall',time.time()-t0,flush=True)
out={'baseline':{'D':len(Dbase),'R_phi':float(stbase['R_phi']),'R2':float(stbase['R2']),'R_J':float(stbase['R_J']),'R_full':float(stbase['R_full']),'E':float(stbase['E_a']),'target':float(stbase['target']),'C_full':float(stbase['C_full']),'hitbad':badbase,'rank':int(np.linalg.matrix_rank(K18))},'best':dict(best,R_phi=float(stb['R_phi']),R2=float(stb['R2']),R_J=float(stb['R_J']),R_full=float(stb['R_full']),E=float(stb['E_a']),target=float(stb['target']),C_full=float(stb['C_full']),EC=stb['EC'],K=Kb.tolist(),rank=rankb,hitbad=badtop,D=len(Db)),'order_evals':order_evals,'gauge_evals':gauge_evals,'mutation_attempts':attempts,'mutation_accepted':accepted,'genuine_below_baseline':best['R_phi']<0.8201487036600299-1e-12,'delta_vs_baseline':best['R_phi']-0.8201487036600299,'Rphi_le0':best['R_phi']<=0,'archive_top10':sorted([dict(x) for x in archive],key=lambda z:z['R_phi'])[:10],'checkpoints':checkpoints,'wall':time.time()-t0,'partial':False,'note':'FULL-KERNEL MITM9+9 D rebuild; full hitting117648; all720 order perms on fixed materialized D; random gauge/structural mutations; no D-slicing.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('wrote',OUT)
