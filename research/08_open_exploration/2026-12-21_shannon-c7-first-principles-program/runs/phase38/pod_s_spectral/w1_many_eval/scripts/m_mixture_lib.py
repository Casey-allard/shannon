"""General m-crystal affine-coset mixture evaluator on P9, reusing Phase37 D9/weights."""
import importlib.util,itertools,math,os,time
import numpy as np
P37='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase37/pod_s_spectral/w1_mixture_eval/scripts/01_mixture_curves.py'
spec=importlib.util.spec_from_file_location('p37',P37); p=importlib.util.module_from_spec(spec); spec.loader.exec_module(p)
D9=p.D9; WT=p.WT; WD=p.WD; U1=p.U1; m=p.m; M=p.M; LN=p.LN; P=7
comps_raw=p.comps_raw
def crystal_info(K,c=None): return p.crystal_info(K,c)
def prepare_m(infos):
 t0=time.time(); mcomp=len(infos)
 # H = intersection of K_a^perp = nullspace(stack K)
 H=p.rref_null(np.vstack([ci['K'] for ci in infos])); Hr,piv=p.rref_rows(H); hdim=int(H.shape[0]); r=6-hdim
 reps=set()
 for ci in infos:
  Kp=ci['Kperp']; c=ci['c']
  red=np.array([p.canon_mod_H(row,Hr,piv) for row in Kp],dtype=int)
  Q,_=p.rref_rows(red)
  for coefs in itertools.product(range(7),repeat=len(Q)):
   x=(c+np.array(coefs,dtype=int)@Q)%7 if len(Q) else c.copy()
   reps.add(p.canon_mod_H(x,Hr,piv))
 reps=sorted(reps)
 # precompute syndrome code arrays per comp
 syn_codes=[]; req_consts=[]
 for ci in infos:
  K=ci['K']; s=ci['s']; syn=(D9.astype(np.int16)@K.T)%7; syn_codes.append((syn[:,0].astype(int)*49+syn[:,1].astype(int)*7+syn[:,2].astype(int))); req_consts.append(s)
 rows=[]
 for x in reps:
  xa=np.array(x,dtype=int); mem=0; reqcodes=[]
  for k,ci in enumerate(infos):
   if np.all((ci['K']@xa)%7==ci['s']): mem|=1<<k
   rq=(ci['s']-ci['K']@xa)%7; reqcodes.append(int(rq[0])*49+int(rq[1])*7+int(rq[2]))
  cand={}
  for k,ci in enumerate(infos):
   rq=tuple(int(v) for v in (ci['s']-ci['K']@xa)%7)
   for di in ci['synd'].get(rq,[]): cand[di]=True
  ent=[]
  for di in cand:
   bits=0
   for k in range(mcomp):
    if syn_codes[k][di]==reqcodes[k]: bits|=1<<k
   if bits: ent.append((int(di),bits))
  rows.append({'x':list(x),'mem':mem,'cand':ent})
 return {'H_dim':hdim,'H_size':7**hdim,'reps':len(reps),'m':mcomp,'rows':rows,'prep_seconds':round(time.time()-t0,2)}
def eval_m(prep,w,phi_cache=None):
 w=np.asarray(w,float); Hsize=prep['H_size']; M=7**6; n=9
 EC=np.zeros(n); Eneg=np.zeros(n); Ephi=np.zeros(n); Ea=0.0; Cfull=0.0; rowlens=[]; row_support_weighted=0.0; weight_sum=0.0
 for rr in prep['rows']:
  mem=rr['mem']; px=0.0
  for k in range(len(w)):
   if mem>>k&1: px+=w[k]
  px/=M
  if px<=0: continue
  pxw=Hsize*px; weight_sum+=pxw
  wd={}
  for di,bits in rr['cand']:
   py=0.0
   for k in range(len(w)):
    if bits>>k&1: py+=w[k]
   if py>1e-300: wd[di]=WD[di]*py
  if not wd: continue
  tot=float(sum(wd.values())); q={di:v/tot for di,v in wd.items()}
  rowlens.append(len(q)); row_support_weighted+=pxw*len(q)
  ys={di:tuple(int(v) for v in ((np.array(rr['x'],dtype=int)+D9[di])%7)) for di in q}
  # adjacency / collision
  Ea+=pxw*sum(q[di]*float(WT[di]) for di in q); Cfull+=pxw*sum(v*v for v in q.values())
  for i in range(n):
   groups={}
   for di,pv in q.items():
    y=ys[di]; pref=y[:i]; sym=y[i]; gg=groups.setdefault(pref,{})
    gg[sym]=gg.get(sym,0.0)+pv
   ec=en=ep=0.0
   for mp in groups.values():
    probs=np.array(list(mp.values())); t=float(probs.sum()); C=float(np.sum((probs/t)**2))
    ec+=t*C; en+=t*(-math.log(C)); ep+=t*p.phi7(C)
   EC[i]+=pxw*ec; Eneg[i]+=pxw*en; Ephi[i]+=pxw*ep
 target=Ea*LN
 return {'E_a':float(Ea),'target':float(target),'C_full':float(Cfull),'R_full':float(-math.log(Cfull)-target),'R_J':float(-np.sum(np.log(EC))-target),'R2':float(np.sum(Eneg)-target),'R_phi':float(np.sum(Ephi)-target),'EC':EC.tolist(),'row_count_reps':len(rowlens),'row_support_min':int(min(rowlens)) if rowlens else 0,'row_support_max':int(max(rowlens)) if rowlens else 0,'row_support_avg_weighted':float(row_support_weighted),'weight_sum':float(weight_sum)}
