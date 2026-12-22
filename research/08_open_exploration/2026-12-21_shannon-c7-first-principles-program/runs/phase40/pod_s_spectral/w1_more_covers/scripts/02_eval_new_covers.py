"""02_eval_new_covers.py -- verify all hitting covers saved in 01_multi_greedy.json,
MITM D21, and evaluate D-trie metrics; saves per-cover full G and stats."""
import importlib.util,itertools,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36); U1=p36.U1
DL=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); DR=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8)
coef=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int8)
def eval_G(G,t0):
 t=time.time(); K=(coef.astype(np.int16)@G)%7; zero=np.all(K==0,axis=1); bad=int(np.sum((~zero)&(~np.any((K==3)|(K==4),axis=1)))); rank=int(np.linalg.matrix_rank(G.astype(float)))
 SL=(DL.astype(np.int16)@G[:,:10].T)%7; SR=(DR.astype(np.int16)@G[:,10:].T)%7; SD={}
 for i,row in enumerate(SL): SD.setdefault(tuple(int(x) for x in row),[]).append(i)
 pairs=[]
 for j,row in enumerate(SR):
  need=tuple(int(x) for x in ((-row)%7))
  if need in SD:
   for i in SD[need]: pairs.append((i,j))
 D=np.empty((len(pairs),21),dtype=np.int8)
 for q,(i,j) in enumerate(pairs): D[q,:10]=DL[i]; D[q,10:]=DR[j]
 res=int(np.max(np.abs(((G@D.T)%7).astype(int)))) if len(D) else None
 wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); Z=float(w.sum()); st=p36.stats(D,w,range(21),21)
 return {'hitting_bad':bad,'rank':rank,'D_size':int(len(D)),'max_GDt':res,'Z':Z,'weight_hist':{str(int(k)):int(v) for k,v in zip(*np.unique(wt,return_counts=True))},'stats':st,'D':D,'seconds':round(time.time()-t,2)}
def main():
 t0=time.time(); dat=json.load(open(os.path.join(OUT,'01_multi_greedy.json'))); out={'covers':{},'H_minus_L21':2.058242447593166}
 for tr in dat['trials']:
  if not tr['hit']: continue
  name=tr['name']; chosen=np.array(tr['chosen_columns'],dtype=int); G=np.zeros((7,21),dtype=int); G[:,:7]=np.eye(7,dtype=int); G[:,7:]=chosen.T%7
  r=eval_G(G,t0); D=r.pop('D'); fn=f'D_{name}.npz'; np.savez_compressed(os.path.join(OUT,fn),D=D)
  out['covers'][name]={'G':G.tolist(),'extra_columns':chosen.tolist(),'D_npz':fn,'residual_counts':tr['residual_counts'],'greedy_seconds':tr['seconds'],'eval':r}
  print(name,'bad',r['hitting_bad'],'rank',r['rank'],'D',r['D_size'],'R2',r['stats']['R2'],'Rphi',r['stats']['R_phi'],'RJ',r['stats']['R_J'],'Rfull',r['stats']['R_full'],'Ea',r['stats']['E_a'],'sec',r['seconds'],flush=True)
  json.dump(out,open(os.path.join(OUT,'02_eval_new_covers.json'),'w'),indent=1)
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'02_eval_new_covers.json'),'w'),indent=1); print('wrote',out['seconds'])
if __name__=='__main__': main()
