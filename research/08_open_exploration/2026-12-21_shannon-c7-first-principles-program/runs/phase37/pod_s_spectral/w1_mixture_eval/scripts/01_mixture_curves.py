"""01_mixture_curves.py -- general P9 mixture evaluator for uniform hitting
crystals (cosets) and weight curves; validates singles C0..C4, pairs, coset tests.
"""
import itertools,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P=7; U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); LN=math.log(1/U1); m=TH**(-9); M=7**6
comps_raw={
'C0':[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],
'C1':[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],
'C2':[[1,1,2,4,6,4,0,0,0],[5,3,2,1,5,6,0,0,0],[0,0,0,0,0,0,1,2,3]],
'C3':[[0,2,3,1,1,0,0,0,0],[1,5,3,2,0,2,0,0,0],[0,0,0,0,0,0,1,2,3]],
'C4':[[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]],
}
# D9 all offsets {0,±1}^9
D9=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int8); WT=np.sum(D9!=0,axis=1); WD=np.array([U1**int(w) for w in WT])
def rref_null(M):
 M=M.copy()%P; rows,cols=M.shape; piv=[]; r=0
 for c in range(cols):
  find=None
  for i in range(r,rows):
   if M[i,c]%P!=0: find=i; break
  if find is None: continue
  M[[r,find]]=M[[find,r]]; inv=pow(int(M[r,c]),-1,P); M[r]=(M[r]*inv)%P
  for i in range(rows):
   if i!=r and M[i,c]%P!=0:
    fac=M[i,c]%P; M[i]=(M[i]-fac*M[r])%P
  piv.append(c); r+=1
  if r==rows: break
 free=[c for c in range(cols) if c not in piv]; basis=[]
 for f in free:
  v=np.zeros(cols,dtype=int); v[f]=1
  for i,pc in enumerate(piv): v[pc]=(-M[i,f])%P
  basis.append(v)
 return np.array(basis,dtype=int)
def rref_rows(M):
 M=M.copy()%P; rows,cols=M.shape; piv=[]; r=0
 for c in range(cols):
  find=None
  for i in range(r,rows):
   if M[i,c]%P!=0: find=i; break
  if find is None: continue
  M[[r,find]]=M[[find,r]]; inv=pow(int(M[r,c]),-1,P); M[r]=(M[r]*inv)%P
  for i in range(rows):
   if i!=r and M[i,c]%P!=0:
    fac=M[i,c]%P; M[i]=(M[i]-fac*M[r])%P
  piv.append(c); r+=1
  if r==rows: break
 return M[:r].copy(),piv
def phi7(C):
 C=min(1.0,max(1.0/7.0,float(C))); best=float('inf')
 for mm in range(1,8):
  if abs(C-1.0/mm)<1e-12: best=min(best,math.log(mm))
  if mm==1: continue
  for k in range(1,mm):
   pp=k/mm; var=C/mm-1/(mm*mm)
   if var<-1e-14: continue
   var=max(0.0,var); d=math.sqrt(var/(pp*(1-pp))); b=1/mm+(1-pp)*d; a=1/mm-pp*d
   if a<-1e-12 or b<-1e-12: continue
   a=max(a,0.0); b=max(b,0.0); H=-(k*b*math.log(b) if b>0 else 0.0)
   if a>0: H-=(mm-k)*a*math.log(a)
   best=min(best,H)
 return best
def entropy(d):
 d=np.asarray(d); d=d[d>1e-300]; return float(-np.sum(d*np.log(d)))
def verify_hitting(K):
 co=np.array(list(itertools.product(range(7),repeat=3)),dtype=np.int8); Kv=(co.astype(np.int16)@K)%7; zero=np.all(Kv==0,axis=1); bad=np.sum((~zero)&(~np.any((Kv==3)|(Kv==4),axis=1))); return {'size':len(Kv),'nonzero':int(np.sum(~zero)),'hitting_bad':int(bad)}
# cache crystal info
def crystal_info(K,c=None):
 K=np.asarray(K,dtype=int); Kp=rref_null(K); c=np.zeros(9,dtype=int) if c is None else np.asarray(c,dtype=int)%7; s=(K@c)%7
 syn=(D9.astype(np.int16)@K.T)%7; groups={}
 for idx,row in enumerate(syn):
  key=tuple(int(x) for x in row); groups.setdefault(key,[]).append(idx)
 return {'K':K,'Kperp':Kp,'c':c,'s':s,'synd':groups}
def canon_mod_H(x,Hrows,pivs):
 x=np.asarray(x,dtype=int)%7
 for row,pc in zip(Hrows,pivs):
  cf=int(x[pc])%7
  if cf: x=(x-cf*row)%7
 return tuple(int(v) for v in x)
def prepare(comp_infos):
 # comp_infos list of crystal_info, weights nonzero handled outside; H intersection of their K⊥
 active=comp_infos
 if len(active)==1:
  H=rref_null(active[0]['K'])
 else:
  H=rref_null(np.vstack([z['K'] for z in active]))
 Hr,piv=rref_rows(H)
 reps=set()
 for ci in active:
  Kp=ci['Kperp']; c=ci['c']; blen=len(Kp)
  for coefs in itertools.product(range(7),repeat=blen):
   x=(c+np.array(coefs,dtype=int)@Kp)%7; reps.add(canon_mod_H(x,Hr,piv))
 reps=sorted(reps)
 # precompute row tables
 rows=[]
 for x in reps:
  xa=np.array(x,dtype=int); mem=[tuple(int(v) for v in ((ci['K']@xa-ci['s'])%7))==(0,0,0) for ci in active]
  cand={}
  for ci,ci_mem in zip(active,mem):
   r=tuple(int(v) for v in (ci['s']-ci['K']@xa)%7); ids=ci['synd'].get(r,[])
   for di in ids:
    if di not in cand: cand[di]=True
  # store each candidate: d index, member bits at y
  ent=[]
  for di in cand:
   y=(xa+D9[di])%7; yb=tuple(int(v) for v in ((active[0]['K']@y-active[0]['s'])%7))==(0,0,0) if False else None
   mbits=tuple(bool(np.all((ci['K']@y-ci['s'])%7==0)) for ci in active)
   ent.append((int(di),mbits))
  rows.append({'x':list(x),'mem':tuple(mem),'cand':ent})
 return {'H_rows':H.tolist(),'H_dim':int(H.shape[0]),'H_size':7**int(H.shape[0]),'reps':len(reps),'rows':rows,'ncomp':len(active)}
def eval_prepared(prep,weights):
 n=9; w=np.asarray(weights,float); Hsize=prep['H_size']; M=7**6
 EC=np.zeros(n); Eneg=np.zeros(n); Ephi=np.zeros(n); Ea=0.0; Cfull=0.0; rowlens=[]; cross_rows=0; row_support_weighted=0.0
 for rr in prep['rows']:
  mem=rr['mem']; px=sum(w[k] for k in range(len(w)) if mem[k])/M
  if px<=0: continue
  pxw=Hsize*px
  # unnormalized weights by delta
  wd={}; memy={}
  for di,mbits in rr['cand']:
   py=sum(w[k] for k in range(len(w)) if mbits[k])
   if py<=1e-300: continue
   wd[di]=WD[di]*py; memy[di]=mbits
  if not wd: continue
  tot=float(sum(wd.values())); q={di:v/tot for di,v in wd.items()}; ys={di:tuple(int(v) for v in ((np.array(rr['x'],dtype=int)+D9[di])%7)) for di in q}
  rowlens.append(len(q)); row_support_weighted+=pxw*len(q)
  ne=sum(q.values()); assert abs(ne-1)<1e-12
  # row adjacency expectation and collision
  Ea+=pxw*sum(q[di]*float(WT[di]) for di in q); Cfull+=pxw*sum(v*v for v in q.values())
  # sequential prefix stats
  for i in range(n):
   groups={}
   for di,pv in q.items():
    y=ys[di]; pref=y[:i]; sym=y[i]; gg=groups.setdefault(pref,{})
    gg[sym]=gg.get(sym,0.0)+pv
   ec=en=ep=0.0
   for mp in groups.values():
    probs=np.array(list(mp.values())); t=float(probs.sum()); C=float(np.sum((probs/t)**2))
    ec+=t*C; en+=t*(-math.log(C)); ep+=t*phi7(C)
   EC[i]+=pxw*ec; Eneg[i]+=pxw*en; Ephi[i]+=pxw*ep
 target=Ea*LN; R2=float(np.sum(Eneg)-target); RJ=float(-np.sum(np.log(EC))-target); Rphi=float(np.sum(Ephi)-target); Rfull=float(-math.log(Cfull)-target)
 return {'E_a':Ea,'target':target,'C_full':Cfull,'R_full':Rfull,'R_J':RJ,'R2':R2,'R_phi':Rphi,'EC':EC.tolist(),'row_count_reps':len(rowlens),'row_support_min':int(min(rowlens)) if rowlens else 0,'row_support_max':int(max(rowlens)) if rowlens else 0,'row_support_avg_weighted':float(row_support_weighted),'weight_sum':float(sum(Hsize*(sum(w[k] for k in range(len(w)) if rr['mem'][k])/M) for rr in prep['rows']))}
def main():
 t0=time.time(); infos={k:crystal_info(np.array(v,dtype=int)) for k,v in comps_raw.items()}
 out={'components':{k:{'basis':v,'K_hitting':verify_hitting(np.array(v,dtype=int)),'D_size':int(sum(len(vv) for vv in [comps_raw[k]])) } for k,v in comps_raw.items()},'singles':{},'pairs':{},'cosets':{}}
 # D size per component correctly = Kperp∩D9 = K synth=0 count
 for k,v in comps_raw.items():
  K=np.array(v,dtype=int); out['components'][k]['D_size']=int(sum(len(infos[k]['synd'].get((0,0,0),[])) for _ in [0]))
 print('Preparing singles',flush=True)
 for k in comps_raw:
  prep=prepare([infos[k]]); st=eval_prepared(prep,[1.0]); out['singles'][k]={'prep':{'H_dim':prep['H_dim'],'H_size':prep['H_size'],'reps':prep['reps']},'stats':st}; print('SINGLE',k,'D',out['components'][k]['D_size'],'R2',st['R2'],'Rphi',st['R_phi'],'RJ',st['R_J'],'Rfull',st['R_full'],'EC',[round(x,6) for x in st['EC']],flush=True)
 names=list(comps_raw); weights=[0,.01,.05,.1,.25,.5,.75,.9,.95,.99,1]
 for ia in range(len(names)):
  for ib in range(ia+1,len(names)):
   na,nb=names[ia],names[ib]; key=na+'_'+nb; tp=time.time(); prep=prepare([infos[na],infos[nb]]); curve=[]
   for t in weights:
    st=eval_prepared(prep,[t,1-t]); curve.append({'t':t,'R2':st['R2'],'R_phi':st['R_phi'],'R_J':st['R_J'],'R_full':st['R_full'],'E_a':st['E_a'],'C_full':st['C_full'],'row_avg_support':st['row_support_avg_weighted']})
   out['pairs'][key]={'prep':{'H_dim':prep['H_dim'],'H_size':prep['H_size'],'reps':prep['reps']},'curve':curve,'seconds':round(time.time()-tp,2)}
   bestR2=min(curve,key=lambda x:x['R2']); bestRphi=min(curve,key=lambda x:x['R_phi']); print('PAIR',key,'reps',prep['reps'],'sec',round(time.time()-tp,1),'minR2',bestR2['R2'],'@',bestR2['t'],'minRphi',bestRphi['R_phi'],'@',bestRphi['t'],flush=True)
 out['seconds']=round(time.time()-t0,2)
 with open(os.path.join(OUT,'01_mixture_curves.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote',out['seconds'])
if __name__=='__main__': main()
