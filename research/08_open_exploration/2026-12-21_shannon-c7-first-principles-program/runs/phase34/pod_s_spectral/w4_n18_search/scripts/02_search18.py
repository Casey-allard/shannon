#!/usr/bin/env python3
"""Phase34 / w4: n18 6D hitting-plane shear search minimizing R2/Rphi."""
import importlib.util,itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location('n18',ROOT/'scripts'/'01_n18_eval.py');n18=importlib.util.module_from_spec(spec);spec.loader.exec_module(n18)
analyze=n18.analyze18
OUT=ROOT/'outputs'/'02_search18.json'
rng=np.random.default_rng(343434)
# known blocks
K9R2=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
K9Phi=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
K6best=np.array([[1,0,5,5,1,4],[1,1,5,6,3,0]],dtype=np.int64)
K6star=np.array([[4,2,1,4,3,0],[4,3,1,1,0,2]],dtype=np.int64)
K6lead=np.array([[1,1,2,4,6,4],[5,3,2,1,5,6]],dtype=np.int64)
h3=np.array([1,2,3],dtype=np.int64)
records=[];tested=0;t0=time.time();bestR2=None;bestPhi=None
def add(K,meta):
    global tested,bestR2,bestPhi
    r=analyze(K)
    if r is None:return None
    tested+=1;r.update(meta);records.append(r)
    if bestR2 is None or r['R2']<bestR2['R2']:bestR2=r.copy()
    if bestPhi is None or r['R_phi']<bestPhi['R_phi']:bestPhi=r.copy()
    return r

def makeA(K9a,K9b,phi):
    K=np.zeros((6,18),dtype=np.int64);K[:3,:9]=K9a;K[:3,9:]=phi;K[3:,9:]=K9b;return K
def makeB(K6a,K9b,phi):
    # K15=K6a at0..5 +K9b at6..15; K18 rows first5 [K15|phi(5x3)], row6 h3 at15..18
    K=np.zeros((6,18),dtype=np.int64);K[:2,:6]=K6a;K[2:5,6:15]=K9b;K[:5,15:]=phi;K[5,15:]=h3;return K
def makeC(K6a,K6b,K6c,phi1,phi2):
    # phi1 2x12 for blockA to B,C; phi2 2x6 for B to C
    K=np.zeros((6,18),dtype=np.int64);K[:2,:6]=K6a;K[:2,6:]=phi1;K[2:4,6:12]=K6b;K[2:4,12:]=phi2;K[4:,12:]=K6c;return K

def main():
    global tested,bestR2,bestPhi,records
    # validate baselines and record
    for name,K in [('direct_n9R2_x2',makeA(K9R2,K9R2,np.zeros((3,9),dtype=np.int64))),('direct_n15best_plus_line',makeB(K6best,K9R2,np.zeros((5,3),dtype=np.int64))),('direct_K6best_x3',makeC(K6best,K6best,K6best,np.zeros((2,12),dtype=np.int64),np.zeros((2,6),dtype=np.int64))),('direct_K9R2_K9Phi',makeA(K9R2,K9Phi,np.zeros((3,9),dtype=np.int64)))]:
        r=add(K,{'meta':'baseline','name':name});print(name,{k:r[k] for k in ('A_size','R2','R_phi','R_J','R_full')},flush=True)
    # Family A shears
    pairs=[('R2_R2',K9R2,K9R2),('R2_Phi',K9R2,K9Phi),('Phi_R2',K9Phi,K9R2),('Phi_Phi',K9Phi,K9Phi)]
    for pname,a,b in pairs:
        for t in range(80):
            phi=rng.integers(0,7,size=(3,9));add(makeA(a,b,phi),{'meta':'shearA','pair':pname,'phi':phi.tolist()})
    print('after A',tested,'bestR2',bestR2['R2'],'wall',time.time()-t0,flush=True)
    # Family B K15+line shears
    basesB=[('K6best_K9R2',K6best,K9R2),('K6star_K9R2',K6star,K9R2),('K6lead_K9R2',K6lead,K9R2),('K6best_K9Phi',K6best,K9Phi)]
    for bname,k6,k9p in basesB:
        for t in range(80):
            phi=rng.integers(0,7,size=(5,3));add(makeB(k6,k9p,phi),{'meta':'shearB','base':bname,'phi':phi.tolist()})
    print('after B',tested,'bestR2',bestR2['R2'],'wall',time.time()-t0,flush=True)
    # Family C n6^3 upper shears
    blocks=[('best_best_best',K6best,K6best,K6best),('star_best_best',K6star,K6best,K6best),('best_best_star',K6best,K6best,K6star)]
    for bname,a,b,c in blocks:
        for t in range(60):
            p1=rng.integers(0,7,size=(2,12));p2=rng.integers(0,7,size=(2,6));add(makeC(a,b,c,p1,p2),{'meta':'shearC','base':bname,'phi1':p1.tolist(),'phi2':p2.tolist()})
    print('after C',tested,'bestR2',bestR2['R2'],'wall',time.time()-t0,flush=True)
    # local hillclimb shear A/B/C around best candidates by random parameter mutations
    def optimize_from(best,family,nsteps=500):
        global tested,bestR2,bestPhi
        K=np.array(best['K']);cur=best.copy()
        for it in range(nsteps):
            K2=K.copy()
            if family=='A':
                # mutate one row entry in last9 cols of rows0..2
                i=rng.integers(0,3);j=rng.integers(9,18);K2[i,j]=(K2[i,j]+rng.integers(1,7))%7
            elif family=='B':
                i=rng.integers(0,5);j=rng.integers(15,18);K2[i,j]=(K2[i,j]+rng.integers(1,7))%7
            elif family=='C':
                # mutate phi1 block (rows0..1 cols6..17) or phi2 (rows2..3 cols12..17)
                if rng.random()<0.67:
                    i=rng.integers(0,2);j=rng.integers(6,18);K2[i,j]=(K2[i,j]+rng.integers(1,7))%7
                else:
                    i=rng.integers(2,4);j=rng.integers(12,18);K2[i,j]=(K2[i,j]+rng.integers(1,7))%7
            elif family=='perm':
                j1,j2=rng.choice(18,2,replace=False);K2[:,[j1,j2]]=K2[:,[j2,j1]]
            r=analyze(K2);tested+=1
            if r is None:continue
            if r['R2']<cur['R2']-1e-12:
                cur=r.copy();K=K2.copy();records.append(r.copy()) if False else None
                if r['R2']<bestR2['R2']:
                    bestR2=r.copy();bestR2.update({'meta':'optimize_'+family});K=K2.copy()
            if r['R_phi']<bestPhi['R_phi']:
                bestPhi=r.copy();bestPhi.update({'meta':'optimize_'+family})
    # run optimization from best found of each family (approx starts)
    for fam in ('A','B','C'):
        cands=[r for r in records if r['meta']=='shear'+fam]
        if not cands:continue
        start=min(cands,key=lambda r:r['R2'])
        print('optimize',fam,'start',start['R2'],flush=True);optimize_from(start,fam,500)
    # coordinate permutation hillclimb around best R2 and bestPhi
    for target in ('R2','R_phi'):
        cur=bestR2 if target=='R2' else bestPhi
        K=np.array(cur['K']);curval=cur[target]
        for it in range(500):
            K2=K.copy();j1,j2=rng.choice(18,2,replace=False);K2[:,[j1,j2]]=K2[:,[j2,j1]]
            r=analyze(K2);tested+=1
            if r is None:continue
            if r[target]<curval-1e-12:
                curval=r[target];K=K2.copy()
                if target=='R2' and r['R2']<bestR2['R2']:
                    bestR2=r.copy();bestR2.update({'meta':'perm_hill_R2'})
                if target=='R_phi' and r['R_phi']<bestPhi['R_phi']:
                    bestPhi=r.copy();bestPhi.update({'meta':'perm_hill_Rphi'})
    print('after optim',tested,'bestR2',bestR2['R2'],'bestPhi',bestPhi['R_phi'],'wall',time.time()-t0,flush=True)
    # verify hitting for best
    kco6=np.array([k for k in itertools.product(range(7),repeat=6) if k!=(0,)*6],dtype=np.int16)
    for nm,bb in [('best_R2',bestR2),('best_R_phi',bestPhi)]:
        K=np.array(bb['K']);kk=(kco6@K)%7;bb['hitting_all_117648']=bool(np.all(np.any((kk==3)|(kk==4),axis=1)))
    out={'tested':tested,'wall':time.time()-t0,'best_R2':bestR2,'best_R_phi':bestPhi,
         'baseline_directs':[r for r in records if r['meta']=='baseline'],
         'top_R2':sorted(records,key=lambda r:r['R2'])[:15],
         'top_Rphi':sorted(records,key=lambda r:r['R_phi'])[:10],
         'negative_R2_count':sum(r['R2']<=0 for r in records),'lower_than_n9_count':sum(r['R2']<0.006290758767102833-1e-12 for r in records),
         'note':'triangular hitting-preserving shears A/B/C + local mutations + coordinate permutations.'}
    OUT.write_text(json.dumps(out,indent=2)+'\n')
    print('BEST R2',{k:bestR2[k] for k in ('R2','R_phi','R_J','R_full','A_size','E','C_full','hitting_all_117648')},bestR2.get('meta'))
    print('BEST Phi',{k:bestPhi[k] for k in ('R2','R_phi','R_J','R_full','A_size','E','C_full','hitting_all_117648')},bestPhi.get('meta'))
    print('lower n9',out['lower_than_n9_count'],'neg',out['negative_R2_count']);print('wrote',OUT)
if __name__=='__main__':main()
