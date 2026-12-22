#!/usr/bin/env python3
"""Phase71/w4: independent n18 size6 MITM evolution/order search from D2069 record."""
import itertools,json,math,os,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_n18_evolution_D2069.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u);rng=np.random.default_rng(717171)
DL=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int8);DR=DL
kco=np.array([k for k in itertools.product(range(7),repeat=6) if k!=(0,)*6],dtype=np.int16)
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
    return {'D_size':len(dl),'Z':Z,'E':E,'target':target,'C_full':Cfull,'R_full':-math.log(Cfull)-target,'R2':float(np.sum(El)-target),'R_phi':float(np.sum(Ep)-target),'R_J':float(-np.sum(np.log(EC))-target),'EC':EC.tolist()}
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
    kk=(kco@np.asarray(K,dtype=np.int16))%P;return bool(np.all(np.any((kk==3)|(kk==4),axis=1)))
def analyze(K):
    K=np.array(K,dtype=np.int64)%P
    SL=(DL.astype(np.int16)@K[:,:9].T.astype(np.int16))%P;SR=(DR.astype(np.int16)@K[:,9:].T.astype(np.int16))%P
    def codes(S):
        c=np.zeros(len(S),dtype=np.int32);m=1
        for j in range(6):c+=S[:,j].astype(np.int32)*m;m*=7
        return c
    d={}
    for i,c in enumerate(codes(SL).tolist()):d.setdefault(c,[]).append(i)
    li=[];ri=[]
    for j,row in enumerate(SR):
        t=(-row)%P;c=0;m=1
        for x in t:c+=int(x)*m;m*=7
        arr=d.get(c)
        if arr:
            for i in arr:li.append(i);ri.append(j)
    if not li:return None
    D=np.concatenate([DL[np.array(li,dtype=np.int64)],DR[np.array(ri,dtype=np.int64)]],axis=1);wt=np.array([u**int(np.sum(d!=0)) for d in D]);return statsD(D,wt)
# seeds
Knew=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
p69=json.loads((ROOT.parents[2]/'phase69/pod_s_spectral/w4_independent_deep/outputs/02_n18_final_verify_order.json').read_text());KD1689=np.array(p69['best_Rphi']['K'],dtype=np.int64)
p67=json.loads((ROOT.parents[2]/'phase67/pod_s_spectral/w4_independent_deep/outputs/03_verify_newcandidate.json').read_text());KD1617=np.array(p67['K18'],dtype=np.int64)
p63=json.loads((ROOT.parents[2]/'phase63/pod_s_spectral/w4_independent_products/outputs/01_products.json').read_text());
def diag(A,B):
    m=A.shape[0];n=A.shape[1];K=np.zeros((m+B.shape[0],n+B.shape[1]),dtype=np.int64);K[:m,:n]=A;K[m:,n:]=B;return K
K9c=np.array([[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64);K6mm=np.array([[0,2,0,6,4,0],[2,2,6,0,2,4]],dtype=np.int64);K6stars=np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]],dtype=np.int64)
KD1681=diag(K9c,K9c);KD1551=diag(np.array(p63['K12'],dtype=np.int64),K6mm);KD1331=diag(diag(K6mm,K6mm),K6mm)
seeds={'n18_NEW_D2069':Knew,'n18_D1689_n15finalL3':KD1689,'n18_D1617_n15prevL3':KD1617,'n18_D1681_n9phi2':KD1681,'n18_D1551_D141K6':KD1551,'n18_D1331_K6min3':KD1331}
t0=time.time();tested=0;valid=0;attempts=0;unique=set();best=None;bestR2=None;seed_info={};top=[]
for sname,K0 in seeds.items():
    r0=analyze(K0);print('seed',sname,'D',r0['D_size'],'Rphi',r0['R_phi'],'R2',r0['R2'],'hit',hit(K0),'time',round(time.time()-t0,2),flush=True);seed_info[sname]=r0
    for restart in range(2):
        K=rref(K0);cur=analyze(K);cur['K']=K.tolist();tested+=1;valid+=1;unique.add(tuple(K.flatten()));top.append({'R_phi':cur['R_phi'],'K':K.tolist()})
        T0=0.0025;steps=75
        for it in range(steps):
            attempts+=1;K2=K.copy();typ=rng.random()
            if typ<0.52:
                i=int(rng.integers(0,6));j=int(rng.integers(0,18));v=int(rng.integers(0,7))
                if v==K2[i,j]:continue
                K2[i,j]=v
            elif typ<0.67:
                for _ in range(2):
                    i=int(rng.integers(0,6));j=int(rng.integers(0,18));K2[i,j]=int(rng.integers(0,7))
            elif typ<0.83:
                j1,j2=rng.choice(18,2,replace=False);K2[:,[j1,j2]]=K2[:,[j2,j1]]
            elif typ<0.88:
                j=int(rng.integers(0,18));K2[:,j]=(6*K2[:,j])%7
            elif typ<0.94:
                i=int(rng.integers(0,6));K2[i]=rng.integers(0,7,size=18)
            else:
                other=seeds[rng.choice(list(seeds.keys()))];K2[rng.integers(0,6)]=other[rng.integers(0,6)]
            K2=rref(K2)
            if len(K2)<6:continue
            if not hit(K2):continue
            valid+=1;r=analyze(K2);tested+=1;key=tuple(K2.flatten())
            if key not in unique:
                unique.add(key);top.append({'R_phi':r['R_phi'],'K':K2.tolist()})
            if best is None or r['R_phi']<best['R_phi']-1e-12:best=dict(r,K=K2.tolist(),meta='best',seed=sname);print('IMPROVE Rphi',r['R_phi'],'R2',r['R2'],'D',r['D_size'],'it',it,'wall',round(time.time()-t0,2),flush=True)
            if bestR2 is None or r['R2']<bestR2['R2']:bestR2=dict(r,K=K2.tolist(),seed=sname)
            temp=T0*(1-it/steps)+1e-5;delta=r['R_phi']-cur['R_phi']
            if delta<0 or rng.random()<math.exp(-delta/temp):K=K2;cur=dict(r,K=K.tolist())
        print(' restart done',sname,'tested',tested,'valid',valid,'wall',round(time.time()-t0,2),flush=True)
# validate best & bestR2
for obj in (best,bestR2):
    K=np.array(obj['K'],dtype=np.int64);kk=(kco@K)%P;obj['rank']=int(np.linalg.matrix_rank(K));obj['hitting_bad_117648']=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)));obj['hitfull']=obj['hitting_bad_117648']==0
# order hillclimb around best via column swaps 400 steps (D fixed use analyze each? expensive ~0.03*400=12s; do150)
K=np.array(best['K'],dtype=np.int64);cur=best['R_phi'];perm=list(range(18));bestO={'R_phi':cur,'perm':perm}
for it in range(150):
    j1,j2=rng.choice(18,2,replace=False);p2=perm.copy();p2[j1],p2[j2]=p2[j2],p2[j1];r=analyze(K[:,p2])
    if r['R_phi']<cur-1e-12:cur=r['R_phi'];perm=p2;bestO={'R_phi':cur,'perm':p2,'R2':r['R2']}
if cur<best['R_phi']-1e-12:
    Ko=K[:,perm];rr=analyze(Ko);bestO.update(rr);bestO['K']=Ko.tolist();bestO['rank']=int(np.linalg.matrix_rank(Ko));kk=(kco@Ko)%P;bestO['hitting_bad_117648']=int(np.sum(~np.any((kk==3)|(kk==4),axis=1)));bestO['hitfull']=bestO['hitting_bad_117648']==0;best=bestO
out={'seeds':seed_info,'attempts':attempts,'tested_total':tested,'valid_hitting_candidates':valid,'unique_subspaces_orders':len(unique),'best_Rphi':best,'best_R2':bestR2,'below_baseline_0.8201487036600299':best['R_phi']<0.8201487036600299-1e-12,'Rphi_delta_vs_baseline':best['R_phi']-0.8201487036600299,'Rphi_le0':best['R_phi']<=0,'order_polish_best':bestO,'top_archive':sorted(top,key=lambda r:r['R_phi'])[:10],'wall':time.time()-t0,'note':'n18 MITM9+9 evolution; single/two-entry, column swaps, signs, row replacement, crossover; RREF; anneal; only hitting rank6 valid.'}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST Rphi',best['R_phi'],'R2',best['R2'],'D',best['D_size'],'rank',best['rank'],'bad',best['hitting_bad_117648'],'tested',tested,'valid',valid,'unique',len(unique),'wall',time.time()-t0);print('wrote',OUT)
