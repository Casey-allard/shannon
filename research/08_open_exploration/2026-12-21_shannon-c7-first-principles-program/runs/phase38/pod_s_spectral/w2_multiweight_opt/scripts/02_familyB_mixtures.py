#!/usr/bin/env python3
r"""Phase38 Family B: mixtures of m common-base shear crystals via w1 evaluator."""
import itertools,json,math,sys,time,importlib.util
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
w1path=HERE.parents[3]/'phase37/pod_s_spectral/w1_mixture_eval/scripts/01_mixture_curves.py'
spec=importlib.util.spec_from_file_location('w1mix',w1path); W=importlib.util.module_from_spec(spec); spec.loader.exec_module(W)
P=7
def Krows(s0,s1): return [[4,5,0,2,5,1,s0,0,0],[5,3,4,5,5,6,s1,0,0],[0,0,0,0,0,0,1,2,3]]
rng=np.random.default_rng(20261238)
# select subsets: random; ensure include C0 actual s=(1,6), Rphi best s=(1,2), C4 s=(0,0) for m>=5
allpairs=[(a,b) for a in range(7) for b in range(7)]
must=[(1,6),(1,2),(0,0)]
rest=[p for p in allpairs if p not in must]
sets={}
for m in [5,10,20]:
    if m==5: sets[m]=must+rng.choice(len(rest),m-len(must),replace=False).tolist(); sets[m]=must+[rest[i] for i in sets[m][len(must):]] if False else sets[m]
# fix selection cleanly
sets={}
for m in [5,10,20]:
    idx=rng.choice(len(rest),m-len(must),replace=False)
    sets[m]=must+[rest[int(i)] for i in idx]
out={'construction':'K_s rows (v1|(s0,0,0)),(v2|(s1,0,0)),L; any mixture in P9; evaluator w1 general prepare/eval over common intersection.','sets':{},'note':'C0 actual s=(1,6); C4 s=(0,0); s=(1,2) Rphi-best single .477095; assignment C0 s=(1,0) is NOT C0 (R2 .309521).'}
for m in [5,10,20]:
    t0=time.time(); pairs=sets[m]; infos=[]; ok=True
    for (s0,s1) in pairs:
        try: infos.append(W.crystal_info(np.array(Krows(s0,s1),dtype=int)))
        except Exception as e: print('crystal_info err',e); ok=False; break
    print('m',m,'pairs',pairs,'infos built',round(time.time()-t0,1),flush=True)
    if not ok: continue
    try: prep=W.prepare(infos)
    except Exception as e: print('prepare failed',m,repr(e),flush=True); break
    r=W.eval_prepared(prep,[1.0/m]*m); ne=round(time.time()-t0,1)
    print('m',m,'reps',prep['reps'],'equal R2',r['R2'],'Rphi',r['R_phi'],'R_J',r['R_J'],'Rfull',r['R_full'],'sec',ne,flush=True)
    best={'R2':(r['R2'],[1.0/m]*m),'R_phi':(r['R_phi'],[1.0/m]*m),'R_J':(r['R_J'],[1.0/m]*m),'R_full':(r['R_full'],[1.0/m]*m)}
    def consider(rr,wt):
        for key in ['R2','R_phi','R_J','R_full']:
            if rr[key]<best[key][0]: best[key]=(rr[key],wt)
    # random Dirichlet
    nsamp={5:20,10:12,20:4}.get(m,5)
    for _ in range(nsamp):
        wt=rng.dirichlet(np.ones(m)); rr=W.eval_prepared(prep,wt); consider(rr,wt.tolist())
    ne=round(time.time()-t0,1); print('m',m,'after random',nsamp,'bestR2',best['R2'],'bestPhi',best['R_phi'],'sec',ne,flush=True)
    # coordinate transfer from best R2 and best Rphi (limited steps)
    for obj in ['R2','R_phi']:
        wt=np.array(best['R2'][1] if obj=='R2' else best['R_phi'][1],float); cur=best['R2'][0] if obj=='R2' else best['R_phi'][0]; maxit={5:8,10:4,20:1}.get(m,2)
        for it in range(maxit):
            improved=False; candbest=(cur,wt)
            for i,j in itertools.combinations(range(m),2):
                for delta in [0.02,0.05,0.1]:
                    w2=wt.copy(); d=min(delta,w2[i]*.5); w2[i]-=d; w2[j]+=d
                    rr=W.eval_prepared(prep,w2.tolist()); consider(rr,w2.tolist())
                    if rr[obj]<candbest[0]-1e-12: candbest=(rr[obj],w2)
            if candbest[0]<cur-1e-12: cur=candbest[0]; wt=candbest[1]; improved=True
            if not improved: break
        if obj=='R2': best['R2']=(cur,wt.tolist())
        else: best['R_phi']=(cur,wt.tolist())
    ne=round(time.time()-t0,1); print('m',m,'after descent bestR2',best['R2'],'bestPhi',best['R_phi'],'sec',ne,flush=True)
    rec={'pairs':[list(p) for p in pairs],'reps':prep['reps'],'H_dim':prep['H_dim'],'equal':{k:r[k] for k in ['R2','R_phi','R_J','R_full']},'best':{'R2':{'value':best['R2'][0],'weights':best['R2'][1]},'R_phi':{'value':best['R_phi'][0],'weights':best['R_phi'][1]},'R_J':{'value':best['R_J'][0],'weights':best['R_J'][1]},'R_full':{'value':best['R_full'][0],'weights':best['R_full'][1]}},'seconds':ne}
    out['sets'][str(m)]=rec
    with open(OUT/'02_familyB_mixtures.json','w') as f: json.dump(out,f,indent=2)
print('DONE',flush=True)
