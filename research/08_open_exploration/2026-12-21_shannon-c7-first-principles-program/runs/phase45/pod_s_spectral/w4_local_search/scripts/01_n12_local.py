#!/usr/bin/env python3
"""Phase45/w4: local search around Phase44 n12 witness (D149)."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_n12_local.json';P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
D12=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int8);a12=np.sum(D12!=0,axis=1);w12=(u**a12).astype(float)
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
    n=12;Z=float(wt.sum());prob=wt/Z;aa=np.sum(D!=0,axis=1);E=float(np.sum(prob*aa));target=E*LN;Cfull=float(np.sum(prob*prob));EC=np.zeros(n);El=np.zeros(n);Ep=np.zeros(n);dl=[tuple(int(x) for x in r) for r in D];pl=prob.tolist()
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
    return {'D_size':len(dl),'R2':float(np.sum(El)-target),'R_J':float(-np.sum(np.log(EC))-target),'R_phi':float(np.sum(Ep)-target),'R_full':-math.log(Cfull)-target,'E':E,'target':target,'C_full':Cfull}
def analyze(K):
    K=np.asarray(K,dtype=np.int64)%P;syn=(D12.astype(np.int16)@K.T.astype(np.int16))%P;mask=np.all(syn==0,axis=1);D=D12[mask];wt=w12[mask]
    if len(D)==0:return None
    r=statsD(D,wt);r['K']=K.tolist();return r
K0=np.array([[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]],dtype=np.int64)
kco4=np.array([k for k in itertools.product(range(7),repeat=4) if k!=(0,)*4],dtype=np.int16)
kco3=np.array([k for k in itertools.product(range(7),repeat=3) if k!=(0,)*3],dtype=np.int16)
def hitfull(K):
    kk=(kco4@np.asarray(K))%7;return bool(np.all(np.any((kk==3)|(kk==4),axis=1)))
def hit9(K9):
    kk=(kco3@K9)%7;return bool(np.all(np.any((kk==3)|(kk==4),axis=1)))
t0=time.time();r0=analyze(K0);print('baseline',{k:r0[k] for k in ('D_size','R2','R_phi','R_J','R_full','E','target','C_full')},'hitfull',hitfull(K0),'hit9',hit9(K0[:3,:9]),'time',time.time()-t0,flush=True)
out={'baseline':r0,'permutations':{},'edits':{},'line_candidates':[],'hill':{},'wall':None}
# ---- permutations: use D0, weights fixed; permuting columns of K permutes D coordinates ----
D0=D12[np.all((D12.astype(np.int16)@K0.T.astype(np.int16))%P==0,axis=1)];wt0=w12[np.all((D12.astype(np.int16)@K0.T.astype(np.int16))%P==0,axis=1)]
assert len(D0)==r0['D_size']
rng=np.random.default_rng(454545)
def evalperm(perm):
    r=statsD(D0[:,perm],wt0);return r
bestR2={'R2':r0['R2'],'perm':list(range(12))};bestPhi={'R_phi':r0['R_phi'],'perm':list(range(12))}
for t in range(4000):
    perm=rng.permutation(12);r=evalperm(perm)
    if r['R2']<bestR2['R2']:bestR2=dict(r,perm=perm.tolist())
    if r['R_phi']<bestPhi['R_phi']:bestPhi=dict(r,perm=perm.tolist())
print('perm random',time.time()-t0,'bestR2',bestR2['R2'],'bestPhi',bestPhi['R_phi'],flush=True)
# swap hillclimb for R2 and Rphi
for target in ('R2','R_phi'):
    cur=bestR2.copy() if target=='R2' else bestPhi.copy();perm=list(cur['perm']);curval=cur[target]
    for it in range(3000):
        j1,j2=rng.choice(12,2,replace=False);p2=perm.copy();p2[j1],p2[j2]=p2[j2],p2[j1];r=evalperm(p2)
        if r[target]<curval-1e-12:
            curval=r[target];perm=p2;cur=dict(r,perm=p2)
            if target=='R2' and r['R2']<bestR2['R2']:bestR2=dict(r,perm=p2)
            if target=='R_phi' and r['R_phi']<bestPhi['R_phi']:bestPhi=dict(r,perm=p2)
    print('perm hill',target,curval,time.time()-t0,flush=True)
out['permutations']={'best_R2':bestR2,'best_R_phi':bestPhi}
# ---- free last3 block rows0..2 single-entry edits (54) ----
ed_last=[]
for i in range(3):
    for j in range(9,12):
        for v in range(7):
            if v==K0[i,j]:continue
            K=K0.copy();K[i,j]=v;r=analyze(K)
            if r is None:continue
            r['edit']=[i,j,int(v)];ed_last.append(r)
if ed_last:
    out['edits']['last3_single']={'tested':len(ed_last),'best_R2':min(ed_last,key=lambda r:r['R2']),'best_R_phi':min(ed_last,key=lambda r:r['R_phi'])};print('last3 single tested',len(ed_last),'bestR2',out['edits']['last3_single']['best_R2']['R2'],'bestPhi',out['edits']['last3_single']['best_R_phi']['R_phi'],flush=True)
# ---- row3 hitting line replacement ----
lines3=[]
for k in itertools.product(range(7),repeat=3):
    if k==(0,0,0):continue
    fn=next(x for x in k if x!=0);inv=pow(fn,-1,7);can=tuple((x*inv)%7 for x in k)
    if can in [x[0] for x in lines3]:continue
    if all(any((t*k[i])%7 in (3,4) for i in range(3)) for t in range(1,7)):lines3.append((k,can))
print('hitting lines n3',len(lines3),flush=True)
for k,can in lines3:
    K=K0.copy();K[3,9:]=k;r=analyze(K)
    if r is None:continue
    r['line']=list(k);r['hitfull']=hitfull(K);out['line_candidates'].append(r)
if out['line_candidates']:
    out['edits']['line_replace']={'tested':len(out['line_candidates']),'best_R2':min(out['line_candidates'],key=lambda r:r['R2']),'best_R_phi':min(out['line_candidates'],key=lambda r:r['R_phi'])};print('line replace tested',len(out['line_candidates']),'bestR2',out['edits']['line_replace']['best_R2']['R2'],'bestPhi',out['edits']['line_replace']['best_R_phi']['R_phi'],flush=True)
# ---- K9 single-entry edits preserving hitting342 + n12 eval ----
ed9=[];hitting_edits=[]
for i in range(3):
    for j in range(9):
        for v in range(7):
            if v==K0[i,j]:continue
            K9=K0[:3,:9].copy();K9[i,j]=v
            if not hit9(K9):continue
            hitting_edits.append([i,j,int(v)])
            K=K0.copy();K[i,j]=v;r=analyze(K)
            if r is not None:r['edit']=[i,j,int(v)];ed9.append(r)
out['edits']['K9_single']={'hitting_edit_count':len(hitting_edits),'evaluated':len(ed9),'best_R2':min(ed9,key=lambda r:r['R2']) if ed9 else None,'best_R_phi':min(ed9,key=lambda r:r['R_phi']) if ed9 else None}
print('K9 hit edits',len(hitting_edits),'eval',len(ed9),'bestR2',min(ed9,key=lambda r:r['R2'])['R2'] if ed9 else None,'bestPhi',min(ed9,key=lambda r:r['R_phi'])['R_phi'] if ed9 else None,'time',time.time()-t0,flush=True)
# ---- hillclimb mixed free-last3 + K9-preserving edits (target R2 and Rphi) ----
for target in ('R2','R_phi'):
    K=K0.copy();cur=analyze(K);curval=cur[target]
    for it in range(120):
        K2=K.copy()
        if rng.random()<0.5 or len(hitting_edits)==0:
            K2[rng.integers(0,3),rng.integers(9,12)]=rng.integers(0,7)
        else:
            i,j,v=hitting_edits[rng.integers(len(hitting_edits))];K2[i,j]=v
        r=analyze(K2)
        if r['R2']>=0 and r[target]<curval-1e-12:
            K=K2;cur=r;curval=r[target]
        if it%40==0:print('hill',target,it,curval,'wall',round(time.time()-t0,2),flush=True)
    out['hill'][target]={'R2':cur['R2'],'R_phi':cur['R_phi'],'K':K.tolist(),'hitfull':hitfull(K)};print('hilldone',target,cur['R2'],cur['R_phi'],flush=True)
# final hit verification for best candidates
for nm,cand in [('perm_bestR2',bestR2),('perm_bestPhi',bestPhi)]:
    Kp=K0[:,cand['perm']];cand['hitfull']=hitfull(Kp);cand['K']=Kp.tolist()
out['wall']=time.time()-t0;out['lower_R2_baseline']=bestR2['R2']<r0['R2'];out['lower_Phi_baseline']=bestPhi['R_phi']<r0['R_phi'];out['lower_Phi_global']=min([bestPhi['R_phi']]+[r['R_phi'] for r in out['line_candidates']]+[r['R_phi'] for r in ed9]+[out['hill']['R_phi']['R_phi']])<0.573899143626
OUT.write_text(json.dumps(out,indent=2)+'\n');print('wrote',OUT,'wall',time.time()-t0);print('best perm R2',bestR2['R2'],'best permPhi',bestPhi['R_phi'],'lowerR2',out['lower_R2_baseline'])
