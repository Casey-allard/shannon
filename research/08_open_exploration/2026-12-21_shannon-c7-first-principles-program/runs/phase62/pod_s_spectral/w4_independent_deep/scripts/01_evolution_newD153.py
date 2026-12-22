#!/usr/bin/env python3
"""Phase60/w4: independent evolutionary local search n12 hitting subspaces for Rphi."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_evolution_newD153.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u);rng=np.random.default_rng(626262)
D12=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int8);a12=np.sum(D12!=0,axis=1);w12=(u**a12).astype(float)
kco4=np.array([k for k in itertools.product(range(7),repeat=4) if k!=(0,)*4],dtype=np.int16)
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
def rref(K):
    A=np.array(K,dtype=np.int64)%P;m,n=A.shape;rows=0;piv=[]
    for col in range(n):
        pivrow=None
        for r in range(rows,m):
            if A[r,col]%P!=0:pivrow=r;break
        if pivrow is None:continue
        A[[rows,pivrow]]=A[[pivrow,rows]];inv=pow(int(A[rows,col]),-1,P);A[rows]=(A[rows]*inv)%P
        for r in range(m):
            if r!=rows and A[r,col]%P!=0:A[r]=(A[r]-A[r,col]*A[rows])%P
        piv.append(col);rows+=1
        if rows==m:break
    return A[:rows]
def hit(K):
    K=np.asarray(K,dtype=np.int64);kk=(kco4@K)%P;return bool(np.all(np.any((kk==3)|(kk==4),axis=1)))
def analyze(K):
    K=np.array(K,dtype=np.int64)%P;mask=np.all((D12.astype(np.int16)@K.T.astype(np.int16))%P==0,axis=1);D=D12[mask];wt=w12[mask];Z=float(wt.sum());prob=wt/Z;E=float(np.sum(prob*np.sum(D!=0,axis=1)));target=E*LN;Cfull=float(np.sum(prob*prob));n=12;EC=np.zeros(n);El=np.zeros(n);Ep=np.zeros(n);dl=[tuple(int(x) for x in r) for r in D];pl=prob.tolist()
    def rec(ids,lev):
        if not ids:return
        by={}
        for ii in ids:
            sy=dl[ii][lev];by[sy]=by.get(sy,0.0)+pl[ii]
        ts=sum(by.values());C=sum((v/ts)**2 for v in by.values());EC[lev]+=ts*C;El[lev]+=ts*(-math.log(C));Ep[lev]+=ts*phi(C)
        if lev+1<n:
            for sy in by:rec([ii for ii in ids if dl[ii][lev]==sy],lev+1)
    rec(list(range(len(dl))),0)
    return {'D_size':len(dl),'R2':float(np.sum(El)-target),'R_phi':float(np.sum(Ep)-target),'R_J':float(-np.sum(np.log(EC))-target),'R_full':-math.log(Cfull)-target,'E':E,'target':target,'C_full':Cfull}
# seeds
p47=json.loads((ROOT.parents[2]/'phase47/pod_s_spectral/w4_Rphi_search/outputs/01_Rphi_perms.json').read_text())
Kbest=np.array(p47['n12_seeds']['best_Rphi_phase29']['best']['Kperm'],dtype=np.int64)
p44=json.loads((ROOT.parents[2]/'phase44/pod_s_spectral/w4_n18_n21_nonsemigroup/outputs/01_n18_twist.json').read_text()) # not needed
seeds={'NEW_D153_record':np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64),'OLD_D153_record':np.array([[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]],dtype=np.int64),'D141_Rphi_record':Kbest,'D149_witness':np.array([[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]]),'D171':np.array([[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]),'K6r_sq':np.array([[0,2,0,6,4,0,0,0,0,0,0,0],[2,2,6,0,2,4,0,0,0,0,0,0],[0,0,0,0,0,0,0,2,0,6,4,0],[0,0,0,0,0,0,2,2,6,0,2,4]],dtype=np.int64),'Kstar_sq':np.array([[0,2,3,1,1,0,0,0,0,0,0,0],[1,5,3,2,0,2,0,0,0,0,0,0],[0,0,0,0,0,0,0,2,3,1,1,0],[0,0,0,0,0,0,1,5,3,2,0,2]],dtype=np.int64)}
# add phase29 identity K
p29=json.loads((ROOT.parents[2]/'phase29/pod_s_spectral/w4_n12_opt/outputs/01_n12_search.json').read_text());seeds['n12_bestRphi_identity']=np.array(p29['best_R_phi']['K'],dtype=np.int64)
t0=time.time();records=[];tested=0;valid=0;unique=set();best=None;bestR2=None;seed_info={}
for sname,K0 in seeds.items():
    r0=analyze(K0);print('seed',sname,'D',r0['D_size'],'Rphi',r0['R_phi'],'R2',r0['R2'],'hit',hit(K0),flush=True);seed_info[sname]=r0
    for restart in range(2):
        K=rref(K0);cur=analyze(K);cur['K']=K.tolist();records.append(dict(cur,meta='seed',seed=sname));tested+=1;valid+=1;unique.add(tuple(K.flatten()))
        T0=0.004;steps=80
        for it in range(steps):
            K2=K.copy();typ=rng.random()
            if typ<0.52:
                i=int(rng.integers(0,4));j=int(rng.integers(0,12));val=int(rng.integers(0,7))
                if val==K2[i,j]:continue
                K2[i,j]=val
            elif typ<0.68:
                for _ in range(2):
                    i=int(rng.integers(0,4));j=int(rng.integers(0,12));K2[i,j]=int(rng.integers(0,7))
            elif typ<0.84:
                j1,j2=rng.choice(12,2,replace=False);K2[:,[j1,j2]]=K2[:,[j2,j1]]
            elif typ<0.89:
                j=int(rng.integers(0,12));K2[:,j]=(6*K2[:,j])%7
            elif typ<0.94:
                i=int(rng.integers(0,4));K2[i]=rng.integers(0,7,size=12)
            else:
                # crossover row from another seed/current
                other=seeds[rng.choice(list(seeds.keys()))];K2[rng.integers(0,4)]=other[rng.integers(0,4)]
            K2=rref(K2)
            if len(K2)<4:continue
            if not hit(K2):continue
            valid+=1;r=analyze(K2);tested+=1;key=tuple(K2.flatten())
            if key not in unique:
                unique.add(key);records.append(dict(r,K=K2.tolist(),meta='mutation',seed=sname))
            if best is None or r['R_phi']<best['R_phi']:best=dict(r,K=K2.tolist(),meta='best');print('IMPROVE Rphi',r['R_phi'],'R2',r['R2'],'D',r['D_size'],'seed',sname,'it',it,'wall',round(time.time()-t0,2),flush=True)
            if bestR2 is None or r['R2']<bestR2['R2']:bestR2=dict(r,K=K2.tolist())
            temp=T0*(1-it/steps)+1e-5;delta=r['R_phi']-cur['R_phi']
            if delta<0 or rng.random()<math.exp(-delta/temp):K=K2;cur=dict(r,K=K.tolist())
        print(' restart done',sname,'tested',tested,'valid',valid,'wall',round(time.time()-t0,2),flush=True)
# validate best
Kbest=np.array(best['K'],dtype=np.int64);kk=(kco4@Kbest)%P;bad=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)));rank=int(np.linalg.matrix_rank(Kbest));best['rank']=rank;best['hitting_bad_2400']=bad;best['hitfull']=bad==0
Kbr=np.array(bestR2['K'],dtype=np.int64);kkb=(kco4@Kbr)%P;bestR2['rank']=int(np.linalg.matrix_rank(Kbr));bestR2['hitting_bad_2400']=int(np.sum(~np.any((kkb==3)|(kkb==4),axis=1)));bestR2['hitfull']=bestR2['hitting_bad_2400']==0
out={'seeds':seed_info,'tested_total':tested,'valid_hitting_candidates':valid,'unique_subspaces_orders':len(unique),'best_Rphi':best,'best_R2':bestR2,'below_record_0.5590882802896164':best['R_phi']<0.5590882802896164-1e-12,'Rphi_delta_vs_new_record':best['R_phi']-0.5590882802896164,'Rphi_le0':best['R_phi']<=0,'wall':time.time()-t0,'note':'evolutionary local search: single-entry, column swaps, row replacement; RREF canonicalization; acceptance annealing; only hitting valid.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST Rphi',best['R_phi'],'R2',best['R2'],'D',best['D_size'],'rank',rank,'bad',bad,'unique',len(unique),'wall',time.time()-t0);print('wrote',OUT)
