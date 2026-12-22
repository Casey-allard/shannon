#!/usr/bin/env python3
"""Phase44/w4: n18 block-triangular twist K12bestR2 -> K6bestR2 search."""
import importlib.util,json,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location('n18',ROOT.parents[2]/'phase34/pod_s_spectral/w4_n18_search/scripts/01_n18_eval.py');n18=importlib.util.module_from_spec(spec);spec.loader.exec_module(n18)
OUT=ROOT/'outputs'/'01_n18_twist.json';rng=np.random.default_rng(444444)
K6star=np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]],dtype=np.int64)
order=[6,9,7,0,8,3,4,5,2,11,10,1]
K12=np.zeros((4,12),dtype=np.int64);K12[:2,:6]=K6star;K12[2:,6:]=K6star;K12=K12[:,order]
K6best=np.array([[1,0,5,5,1,4],[1,1,5,6,3,0]],dtype=np.int64)
def makeK(phi,K6=K6best):
    K=np.zeros((6,18),dtype=np.int64);K[:4,:12]=K12;K[:4,12:]=phi;K[4:,12:]=K6;return K
records=[];tested=0;t0=time.time()
def add(K,meta):
    global tested
    r=n18.analyze18(K)
    if r is None:return None
    tested+=1;r.update(meta);records.append(r);return r
base=add(makeK(np.zeros((4,6),dtype=np.int64)),{'meta':'baseline'})
print('baseline',{k:base[k] for k in ('R2','R_phi','R_J','R_full','A_size','E')},flush=True)
# random twists
for t in range(40):
    phi=rng.integers(0,7,size=(4,6));r=add(makeK(phi),{'meta':'random','phi':phi.tolist()});print('rand',t,round(time.time()-t0,2),'R2',None if r is None else round(r['R2'],6),'Rphi',None if r is None else round(r['R_phi'],6),flush=True) if t<3 else None
print('random done',time.time()-t0,'bestR2',min(r['R2'] for r in records),flush=True)
# hillclimb from best random / baseline
start=min(records,key=lambda r:r['R2']);K=np.array(start['K']);cur=start.copy()
for it in range(300):
    K2=K.copy();i=rng.integers(0,4);j=rng.integers(12,18);K2[i,j]=(K2[i,j]+rng.integers(1,7))%7
    r=n18.analyze18(K2);tested+=1
    if r is None:continue
    if r['R2']<cur['R2']-1e-12:
        cur=r.copy();K=K2.copy();cur.update({'meta':'hill'});records.append(cur.copy())
        # update best
        if r['R2']<min(records,key=lambda x:x['R2'])['R2']:pass
        print('hill improve',it,'R2',r['R2'],'Rphi',r['R_phi'],'wall',time.time()-t0,flush=True)
    if it%50==0:print('hill it',it,'cur',cur['R2'],'wall',round(time.time()-t0,2),flush=True)
best=min(records,key=lambda r:r['R2']);bestphi=min(records,key=lambda r:r['R_phi'])
# hitting verify best via all nonzero k
import itertools
kco=np.array([k for k in itertools.product(range(7),repeat=6) if k!=(0,)*6],dtype=np.int16)
for nm,b in [('best_R2',best),('best_R_phi',bestphi)]:
    kk=(kco@np.array(b['K']))%7;b['hitting_all_117648']=bool(np.all(np.any((kk==3)|(kk==4),axis=1)))
out={'tested':tested,'wall':time.time()-t0,'baseline':base,'best_R2':best,'best_R_phi':bestphi,'top_R2':sorted(records,key=lambda r:r['R2'])[:10],'lower_direct_n18':best['R2']<0.012581517534207887,'negative':best['R2']<=0}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST R2',best['R2'],'Rphi',best['R_phi'],'D',best['A_size'],'hit',best.get('hitting_all_117648'),'meta',best.get('meta'),'wall',time.time()-t0);print('wrote',OUT)
