#!/usr/bin/env python3
"""Phase36 / w4: search n21 shears s in F7^6 for low R2/Rphi."""
import importlib.util,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location('n21',ROOT/'scripts'/'01_n21_shear.py');n21=importlib.util.module_from_spec(spec);spec.loader.exec_module(n21)
OUT=ROOT/'outputs'/'02_search21.json';rng=np.random.default_rng(363636)
K9R2=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]])
K9Phi=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]])
K18a=np.zeros((6,18),dtype=np.int64);K18a[:3,:9]=K9R2;K18a[3:,9:]=K9R2
K18b=np.zeros((6,18),dtype=np.int64);K18b[:3,:9]=K9R2;K18b[3:,9:]=K9Phi
# other K18: n6best + n9Phi + line
K6best=np.array([[1,0,5,5,1,4],[1,1,5,6,3,0]])
K18c=np.zeros((6,18),dtype=np.int64);K18c[:2,:6]=K6best;K18c[2:5,6:15]=K9Phi;K18c[5,15:]=[1,2,3]
records=[];tested=0
def run_base(name,K18,samples=20,hillsteps=4):
    global tested
    base=n21.Base(K18);res=[]
    def ev(s,meta):
        global tested
        r=n21.analyze21(base,s)
        if r is None:return None
        tested+=1;r.update(meta);records.append(r);return r
    z=np.zeros(6,dtype=np.int64);r0=ev(z,{'base':name,'meta':'baseline'});bestR2=r0.copy();bestPhi=r0.copy()
    # random samples
    for t in range(samples):
        s=rng.integers(0,7,size=6);r=ev(s,{'base':name,'meta':'random'}); 
        if r is None:continue
        if r['R2']<bestR2['R2']:bestR2=r.copy()
        if r['R_phi']<bestPhi['R_phi']:bestPhi=r.copy()
    # greedy hillclimb R2 from zero/best
    for target in ('R2','R_phi'):
        cur=bestR2.copy() if target=='R2' else bestPhi.copy();s=np.array(cur['s'],dtype=np.int64)
        for step in range(hillsteps):
            bestval=cur[target];bestr=None;bests=None
            for i in range(6):
                for val in range(7):
                    if val==s[i]:continue
                    s2=s.copy();s2[i]=val;r=ev(s2,{'base':name,'meta':'hill_'+target})
                    if r is None:continue
                    if r[target]<bestval-1e-12:
                        bestval=r[target];bestr=r.copy();bests=s2.copy()
            if bestr is None:break
            cur=bestr;s=bests
            if target=='R2' and bestr['R2']<bestR2['R2']:bestR2=bestr.copy()
            if target=='R_phi' and bestr['R_phi']<bestPhi['R_phi']:bestPhi=bestr.copy()
        if target=='R2' and bestR2['R2']<bestr['R2'] if False else False:pass
        # update persisted bests separately
        if target=='R2':
            # recompute best from records filtered base by R2
            rr=[r for r in records if r.get('base')==name];bestR2=min(rr,key=lambda r:r['R2']).copy()
        if target=='R_phi':
            rr=[r for r in records if r.get('base')==name];bestPhi=min(rr,key=lambda r:r['R_phi']).copy()
    return {'base':name,'tested':sum(1 for r in records if r.get('base')==name),'baseline':r0,'best_R2':bestR2,'best_R_phi':bestPhi}

def main():
    t0=time.time();out={'u1':n21.u,'searches':{}}
    # test s=0 baseline for bases; K18a target R2 .093832729
    for name,K in [('K18_n9R2x2',K18a),('K18_n9R2_plus_n9Phi',K18b),('K18_n6best_plus_n9Phi_plus_line',K18c)]:
        r=run_base(name,K,samples=12,hillsteps=3)
        out['searches'][name]=r
        print(name,'tested',r['tested'],'base R2',r['baseline']['R2'],'bestR2',r['best_R2']['R2'],'bestRphi',r['best_R_phi']['R_phi'],'wall',time.time()-t0,flush=True)
    # direct sum known n12bestR2 order K* x2 ⊕ n9R2 gives R2 .050201623218; compute stats via known values (not n21 analyzer general)
    K6star=np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]])
    K12=np.zeros((4,12),dtype=np.int64);K12[:2,:6]=K6star;K12[2:,6:]=K6star
    order=[6,9,7,0,8,3,4,5,2,11,10,1];K12o=K12[:,order]
    out['known_direct_sum']={'n12_Kstar_order_plus_n9bestR2':{'R2':0.04391086445084014+0.006290758767102833,'expected':0.050201623218,'note':'additive R2; R_J sum .005354764-.02082257=-.015468; no n21 direct evaluator run'}}
    # final hitting verify for best overall R2 among s candidates with full 7x21 matrix (only if improve baseline?)
    bR2=min([r for r in records],key=lambda r:r['R2']);bPhi=min([r for r in records],key=lambda r:r['R_phi'])
    # verify hitting via all nonzero k F7^7? expensive 823542x21 ~ memory 138MB; do projective? do chunk loops
    def hitverify(K):
        from itertools import product
        # iterate all nonzero k in chunks to avoid giant mem? build chunks by first 3 coords maybe
        ok=True
        # kco all 823543, process chunks of 50000
        ks=list(product(range(7),repeat=7));ks=np.array(ks,dtype=np.int16);ks=ks[np.any(ks!=0,axis=1)]
        for start in range(0,len(ks),50000):
            kk=(ks[start:start+50000]@K)%7
            if not np.all(np.any((kk==3)|(kk==4),axis=1)):ok=False;break
        return bool(ok)
    # do not hit verify huge every time; pick best R2/Rphi only
    for nm,b in [('best_R2',bR2),('best_R_phi',bPhi)]:
        # find base K18 from name, construct K21
        K18={'K18_n9R2x2':K18a,'K18_n9R2_plus_n9Phi':K18b,'K18_n6best_plus_n9Phi_plus_line':K18c}[b['base']]
        K21=n21.makeK21(K18,np.array(b['s']));b['K']=K21.tolist()
    out.update({'tested':tested,'wall':time.time()-t0,'best_R2':bR2,'best_R_phi':bPhi,'top_R2':sorted(records,key=lambda r:r['R2'])[:10],'top_Rphi':sorted(records,key=lambda r:r['R_phi'])[:10],
                'lower_n9_count':sum(r['R2']<0.006290758767102833 for r in records),'negative_count':sum(r['R2']<=0 for r in records)})
    OUT.write_text(json.dumps(out,indent=2)+'\n');print('BEST R2',{k:bR2[k] for k in ('base','s','D_size','R2','R_phi','R_J','R_full')});print('BEST Phi',{k:bPhi[k] for k in ('base','s','D_size','R2','R_phi','R_J','R_full')});print('wrote',OUT)
if __name__=='__main__':main()
