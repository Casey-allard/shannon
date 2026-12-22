#!/usr/bin/env python3
r"""Phase42 P4/P5 random-objective HiGHS vertices + fixed arbitrary-p evaluator.
Fixes w1 pn_lib bug: digits_n mutates supp via asarray; use supp.copy()."""
import json,math,sys,time,itertools
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase42/pod_s_spectral/w1_P4P5_setup/scripts')); import pn_lib as L
P=7; U1=L.U1; TH=L.TH; LN=L.LN
def eval_fixed(p,n,thresh=1e-13):
 p=np.asarray(p,float); M=TH**(-n); D,WT,WD,PW=L.offsets(n); supp=np.where(p>thresh)[0]; xd=L.digits_n(supp.copy(),n)
 rows_y=[]; rows_q=[]; maxrowres=0.0; Ea=0.0; Cfull=0.0
 for si,xidx in enumerate(supp):
  yd=(xd[si][None,:]+D)%7; yidx=(yd*PW).sum(axis=1); py=p[yidx]; msk=py>1e-300
  if not np.any(msk): rows_y.append(None); rows_q.append(None); continue
  q=py[msk]*WD[msk]/M; tot=float(q.sum()); maxrowres=max(maxrowres,abs(tot-1.0)); q/=tot
  rows_y.append(yidx[msk]); rows_q.append(q); Ea+=p[xidx]*float(np.sum(q*WT[msk])); Cfull+=p[xidx]*float(np.sum(q*q))
 EC=np.zeros(n); Eneg=np.zeros(n); Ephi=np.zeros(n)
 for si,xidx in enumerate(supp):
  if rows_y[si] is None: continue
  ysel=rows_y[si]; q=rows_q[si]; ydig=L.digits_n(ysel.copy(),n)
  for i in range(n):
   groups={}
   for j,pv in enumerate(q):
    pref=tuple(ydig[j,:i].tolist()); sym=int(ydig[j,i]); gg=groups.setdefault(pref,{})
    gg[sym]=gg.get(sym,0.0)+float(pv)
   ec=en=ep=0.0
   for mp in groups.values():
    probs=np.array(list(mp.values())); t=float(probs.sum()); C=float(np.sum((probs/t)**2))
    ec+=t*C; en+=t*(-math.log(C)); ep+=t*L.phi7(C)
   EC[i]+=p[xidx]*ec; Eneg[i]+=p[xidx]*en; Ephi[i]+=p[xidx]*ep
 target=Ea*LN; R2=float(np.sum(Eneg)-target); RJ=float(-np.sum(np.log(EC))-target); Rphi=float(np.sum(Ephi)-target); Rfull=float(-math.log(Cfull)-target)
 return {'support':int(len(supp)),'maxrowres':float(maxrowres),'E_a':float(Ea),'target':float(target),'C_full':float(Cfull),'EC':EC.tolist(),'R_J':RJ,'R2':R2,'R_phi':Rphi,'R_full':Rfull}
out={'fix':'digits_n mutates supp; use supp.copy(); evaluator fixed','n4':{},'n5':{}}
# validate saved w1 vertices
for nm in ['vertex_n4_0_gaussian','vertex_n4_1_sparse']:
 p=np.load(root/'phase42/pod_s_spectral/w1_P4P5_setup/outputs'/f'{nm}.npy'); A=L.build_A(4); b=(TH**(-4))*np.ones(625); r=eval_fixed(p,4); print('saved',nm,'support',r['support'],'R2',r['R2'],'Rphi',r['R_phi'],'RJ',r['R_J'],'Rfull',r['R_full'],'res',np.max(np.abs(A@p-b)),flush=True)
 out['n4'].setdefault('saved_vertices',{})[nm]={'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'R_full':r['R_full'],'support':r['support'],'A_resid':float(np.max(np.abs(A@p-b)))}
# known line crystal n4,n5 feasibility/values
for n in [4,5]:
 A=L.build_A(n); b=(TH**(-n))*np.ones(5**n); Lline=[1,2,3]+[0]*(n-3); p=L.hitting_line_p(Lline); r=eval_fixed(p,n)
 out[f'n{n}']['known_line']={'L':Lline,'support':r['support'],'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'R_full':r['R_full'],'A_resid':float(np.max(np.abs(A@p-b))),'sum':float(p.sum())}; print('known line n',n,out[f'n{n}']['known_line'],flush=True)
rng=np.random.default_rng(20261242)
# P4 many solves
n=4; A=L.build_A(n); b=(TH**(-n))*np.ones(A.shape[0]); t0=time.time(); attempts=[]
for k in range(24):
    kind=['gaussian_min','gaussian_max','sparse_min','sparse_max'][k%4]; N=A.shape[1]
    if kind.startswith('gaussian'): c=rng.standard_normal(N)
    else:
        c=np.zeros(N); idx=rng.choice(N,80,replace=False); c[idx]=rng.standard_normal(80)
    if kind.endswith('max'): c=-c
    ts=time.time(); res=linprog(c,A_eq=A,b_eq=b,bounds=(0,None),method='highs',options={'presolve':True,'time_limit':15}); dt=round(time.time()-ts,2)
    rec={'trial':k,'kind':kind,'status':int(res.status),'success':bool(res.success),'seconds':dt,'nit':getattr(res,'nit',None)}
    if res.success and res.x is not None:
        p=np.maximum(res.x,0); supp=p>1e-13; rr=eval_fixed(p,n); rec.update({'fun':float(res.fun),'support':int(supp.sum()),'sum':float(p.sum()),'A_resid':float(np.max(np.abs(A@p-b))),'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full'],'E_a':rr['E_a'],'support_indices':[int(i) for i in np.where(supp)[0][:200]]})
        # save best witnesses as npy later
        attempts.append(rec); print('P4',k,kind,'ok supp',rec['support'],'R2',rec['R2'],'Rphi',rec['R_phi'],'sec',dt,flush=True)
    else:
        attempts.append(rec); print('P4',k,kind,'FAIL status',rec['status'],'sec',dt,'msg',str(res.message)[:80],flush=True)
    out['n4']['attempts']=attempts; out['n4']['attempts_seconds']=round(time.time()-t0,1)
    json.dump(out,open(OUT/'01_lp_vertices.json','w'),indent=2)
    if time.time()-t0>70: print('P4 time budget reached',flush=True); break
# P5 few solves
n=5; A=L.build_A(n); b=(TH**(-n))*np.ones(A.shape[0]); t0=time.time(); attempts5=[]
for k in range(6):
    kind=['gaussian_min','gaussian_max','sparse_min','sparse_max'][k%4]; N=A.shape[1]
    if kind.startswith('gaussian'): c=rng.standard_normal(N)
    else:
        c=np.zeros(N); idx=rng.choice(N,400,replace=False); c[idx]=rng.standard_normal(400)
    if kind.endswith('max'): c=-c
    ts=time.time(); res=linprog(c,A_eq=A,b_eq=b,bounds=(0,None),method='highs',options={'presolve':True,'time_limit':25}); dt=round(time.time()-ts,2)
    rec={'trial':k,'kind':kind,'status':int(res.status),'success':bool(res.success),'seconds':dt,'nit':getattr(res,'nit',None)}
    if res.success and res.x is not None:
        p=np.maximum(res.x,0); supp=p>1e-13; rr=eval_fixed(p,n); rec.update({'fun':float(res.fun),'support':int(supp.sum()),'sum':float(p.sum()),'A_resid':float(np.max(np.abs(A@p-b))),'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full'],'E_a':rr['E_a'],'support_indices':[int(i) for i in np.where(supp)[0][:200]]}); np.save(OUT/f'n5_vertex_{k}.npy',p)
        print('P5',k,kind,'ok supp',rec['support'],'R2',rec['R2'],'Rphi',rec['R_phi'],'sec',dt,flush=True)
    else:
        print('P5',k,kind,'FAIL status',rec['status'],'sec',dt,'msg',str(res.message)[:80],flush=True)
    attempts5.append(rec); out['n5']['attempts']=attempts5; out['n5']['attempts_seconds']=round(time.time()-t0,1)
    json.dump(out,open(OUT/'01_lp_vertices.json','w'),indent=2)
    if time.time()-t0>75: print('P5 time budget reached',flush=True); break
json.dump(out,open(OUT/'01_lp_vertices.json','w'),indent=2); print('DONE',flush=True)
