#!/usr/bin/env python3
"""Phase 30 / w4: strong independent local/search around n9 R2 baseline .006290758767."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location('n9',ROOT.parents[2]/'phase28/pod_s_spectral/w4_n9_search_opt/scripts/01_shear_search.py')
n9=importlib.util.module_from_spec(spec);spec.loader.exec_module(n9)
analyze=n9.analyze;h3=np.array([1,2,3],dtype=np.int64)
OUT=ROOT/'outputs'/'01_strong_search.json'
rng=np.random.default_rng(303030)
baseline=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
def makeK(v1,v2,phi,line=h3):
    K=np.zeros((3,9),dtype=np.int64);K[0,:6]=v1;K[1,:6]=v2;K[0,6:]=phi[:,0];K[1,6:]=phi[:,1];K[2,6:]=line;return K
records=[];tested=0;t0=time.time();bestR2=None;bestPhi=None
def add(K,meta):
    global tested,bestR2,bestPhi
    r=analyze(K)
    if r is None:return None
    tested+=1;r.update(meta)
    if bestR2 is None or r['R2']<bestR2['R2']:bestR2=r.copy()
    if bestPhi is None or r['R_phi']<bestPhi['R_phi']:bestPhi=r.copy()
    records.append(r);return r
# validate baseline
rb=analyze(baseline)
val={'baseline':{'R2':rb['R2'],'R_phi':rb['R_phi'],'R_J':rb['R_J'],'R_full':rb['R_full'],'A_size':rb['A_size'],'E':rb['E'],'hitting':True}}
bestR2=rb.copy();bestR2['meta']='baseline';bestPhi=rb.copy();bestPhi['meta']='baseline';tested=1;records.append(bestR2.copy())
print('baseline',val,flush=True)
# ---------------- Phase 1: random coordinate permutations of baseline and candidates -----------------
perms_bestR2=bestR2.copy();perms_bestPhi=bestPhi.copy()
for t in range(6000):
    K=baseline[:,rng.permutation(9)]
    r=analyze(K)
    if r is None:continue
    tested+=1;r['meta']='perm_baseline';records.append(r)
    if r['R2']<bestR2['R2']:bestR2=r.copy();perms_bestR2=r.copy()
    if r['R_phi']<bestPhi['R_phi']:bestPhi=r.copy();perms_bestPhi=r.copy()
print('perms done',tested,'bestR2',bestR2['R2'],'bestPhi',bestPhi['R_phi'],'wall',time.time()-t0,flush=True)
# ---------------- Phase 2: shear optimization over n6 bases -----------------
scan=json.loads((ROOT.parents[2]/'phase27/pod_e_entropy/members/c7-e-w2/outputs/01_scan_hitting_planes.json').read_text())
planes=scan['planes'];bykey={}
for q in planes:bykey[tuple(q['v1']+q['v2'])]=q
# candidate bases: top by R2/Rphi + baseline base + random14
base_keys=[]
def addbase(q):
    k=tuple(q['v1']+q['v2'])
    if k not in base_keys:base_keys.append(k)
for q in sorted(bykey.values(),key=lambda q:q['R2'])[:25]:addbase(q)
for q in sorted(bykey.values(),key=lambda q:q['R_phi'])[:20]:addbase(q)
for i in range(15):addbase(list(bykey.values())[rng.integers(len(bykey))])
addbase(bykey[tuple(baseline[0,:6].tolist()+baseline[1,:6].tolist())])
print('n6 bases',len(base_keys),flush=True)
# random shear sample 40 per base
for bk in base_keys:
    q=bykey[bk];v1=np.array(q['v1']);v2=np.array(q['v2'])
    for t in range(40):
        ph=rng.integers(0,7,size=(3,2))
        r=add(makeK(v1,v2,ph),{'meta':'shear_random','base':list(bk),'phi':ph.tolist()})
print('shear random done',tested,'wall',time.time()-t0,'bestR2',bestR2['R2'],flush=True)
# greedy single-entry hillclimb on each base for R2 and some for Rphi from best phi/zero
def hill(base_key,phi0,target,maxsteps=30):
    global tested,bestR2,bestPhi
    q=bykey[base_key];v1=np.array(q['v1']);v2=np.array(q['v2']);phi=phi0.copy()
    r0=analyze(makeK(v1,v2,phi)); 
    if r0 is None:return None
    cur=r0[target];currec=r0.copy();currec.update({'meta':'hill_'+target,'base':list(base_key),'phi':phi.tolist()});tested+=1
    if target=='R2' and r0['R2']<bestR2['R2']:
        bestR2=r0.copy();bestR2.update(currec)
    if target=='R_phi' and r0['R_phi']<bestPhi['R_phi']:
        bestPhi=r0.copy();bestPhi.update(currec)
    for step in range(maxsteps):
        improved=False;bestval=cur;bestphi=phi.copy();bestrec=None
        for i in range(3):
            for j in range(2):
                for newv in range(7):
                    if newv==phi[i,j]:continue
                    ph=phi.copy();ph[i,j]=newv
                    r=analyze(makeK(v1,v2,ph));tested+=1
                    if r is None:continue
                    if r[target]<bestval-1e-12:
                        bestval=r[target];bestphi=ph.copy();bestrec=r.copy();bestrec.update({'meta':'hill_'+target,'base':list(base_key),'phi':ph.tolist()})
                        if target=='R2' and r['R2']<bestR2['R2']:
                            bestR2=r.copy();bestR2.update(bestrec)
                        if target=='R_phi' and r['R_phi']<bestPhi['R_phi']:
                            bestPhi=r.copy();bestPhi.update(bestrec)
        if bestrec is None:break
        phi=bestphi;cur=bestval;improved=True
        if not improved:break
    return bestrec
# choose top bases from random shear records: sort by best R2 seen per base
best_by_base={}
for r in records:
    if r.get('meta')=='shear_random':
        b=tuple(r['base']);best_by_base[b]=min(best_by_base.get(b,1e9),r['R2'])
topbases=sorted(best_by_base,key=lambda b:best_by_base[b])[:20]
for bk in topbases:hill(bk,np.zeros((3,2),dtype=np.int64),'R2',maxsteps=25)
# also Rphi hill on top 12 bases and baseline base
best_by_base_phi={}
for r in records:
    if r.get('meta')=='shear_random':
        b=tuple(r['base']);best_by_base_phi[b]=min(best_by_base_phi.get(b,1e9),r['R_phi'])
for bk in sorted(best_by_base_phi,key=lambda b:best_by_base_phi[b])[:12]:hill(bk,np.zeros((3,2),dtype=np.int64),'R_phi',maxsteps=25)
print('hill done',tested,'wall',time.time()-t0,'bestR2',bestR2['R2'],'bestPhi',bestPhi['R_phi'],flush=True)
# ---------------- Phase 3: full 3x9 entry mutation hillclimb around best R2 and bestPhi -----------------
def full_hill(start,target,steps=2000,sa=False):
    global tested,bestR2,bestPhi
    K=start.copy();r=analyze(K);cur=r[target];best=r.copy();best.update({'meta':'full_'+target});bestK=K.copy()
    for it in range(steps):
        K2=K.copy()
        typ=rng.integers(0,3)
        if typ==0: # single entry change any
            i=rng.integers(0,3);j=rng.integers(0,9);K2[i,j]=(K2[i,j]+rng.integers(1,7))%7
        elif typ==1: # coordinate swap
            j1,j2=rng.choice(9,2,replace=False);K2[:, [j1,j2]]=K2[:, [j2,j1]]
        else: # add random multiple of one row to another (GL3 row op; no subspace change but okay) or mutate two entries
            i1,i2=rng.choice(3,2,replace=False);K2[i1]=(K2[i1]+rng.integers(1,7)*K2[i2])%7
        rr=analyze(K2);tested+=1
        if rr is None:continue
        val=rr[target]
        if val<cur-1e-12 or (sa and rng.random()<0.002):
            K=K2;cur=val
        if rr[target]<best[target]:
            best=rr.copy();bestK=K2.copy();best.update({'meta':'full_'+target});
            if target=='R2' and rr['R2']<bestR2['R2']:
                bestR2=rr.copy();bestR2.update({'meta':'full_R2','K':K2.tolist()})
            if target=='R_phi' and rr['R_phi']<bestPhi['R_phi']:
                bestPhi=rr.copy();bestPhi.update({'meta':'full_R_phi','K':K2.tolist()})
    best['K']=bestK.tolist()
    return best
full_hill(np.array(bestR2['K']),'R2',steps=2500,sa=True)
full_hill(np.array(bestPhi['K']),'R_phi',steps=1500,sa=True)
print('full mutations done',tested,'wall',time.time()-t0,'bestR2',bestR2['R2'],'bestPhi',bestPhi['R_phi'],flush=True)
out={'u1':n9.u,'thresholds':{'baseline_R2':0.006290758767102833,'baseline_R_phi':0.516431574789006,'n6_R2':0.021955432225420513,'n6_R_phi':0.29684740434135826},
     'validation':val,'tested':tested,'wall':time.time()-t0,'best_R2':bestR2,'best_R_phi':bestPhi,
     'top_R2':sorted(records,key=lambda r:r['R2'])[:20],'top_R_phi':sorted(records,key=lambda r:r['R_phi'])[:15],
     'negative_R2_count':sum(r['R2']<=0 for r in records),'lower_than_baseline_R2_count':sum(r['R2']<0.006290758767102833-1e-12 for r in records),
     'note':'shear random/hillclimb, permutations, full entry/swaps/row-op SA; all evaluated with row-normalized n9 evaluator; no arbitrary early cap except bounded step counts recorded.'}
OUT.write_text(json.dumps(out,indent=2)+'\n')
print('final bestR2',{k:bestR2[k] for k in ('R2','R_phi','R_J','R_full','A_size')},bestR2.get('meta'))
print('final bestPhi',{k:bestPhi[k] for k in ('R2','R_phi','R_J','R_full','A_size')},bestPhi.get('meta'))
print('lower baseline count',out['lower_than_baseline_R2_count'],'neg',out['negative_R2_count']);print('wrote',OUT)
