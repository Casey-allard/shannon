"""01_screen_bases.py -- screen many n9 hitting bases (known + random common-base shears)
by n9 Rphi/R2; save top candidates for all343 n12 shear scan."""
import importlib.util,itertools,json,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36); U1=p36.U1
D9=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int8); WT9=np.sum(D9!=0,axis=1); WD9=np.array([U1**int(w) for w in WT9])
known={
'n9bestR2':[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],
'n9bestRphi':[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],
'n9orbit6split':[[1,1,2,4,6,4,0,0,0],[5,3,2,1,5,6,0,0,0],[0,0,0,0,0,0,1,2,3]],
'n9orbit5split':[[0,2,3,1,1,0,0,0,0],[1,5,3,2,0,2,0,0,0],[0,0,0,0,0,0,1,2,3]],
'n9bestgap':[[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]],
}
K6s={'lead':[[1,1,2,4,6,4],[5,3,2,1,5,6]],'Kstar':[[0,2,3,1,1,0],[1,5,3,2,0,2]],'R2min':[[0,1,0,1,2,3],[1,2,2,0,5,3]],'Rphi_min':[[0,0,0,1,2,3],[3,1,2,0,0,1]]}
L=np.array([1,2,3],dtype=int); rng=np.random.default_rng(20261250)
def eval_base(K):
 K=np.array(K,dtype=int); mask=np.all((D9.astype(np.int16)@K.T)%7==0,axis=1); D=D9[mask]; w=WD9[mask]; st=p36.stats(D,w,range(9),9); return st,len(D)
def main():
 t0=time.time(); rows=[]
 for nm,K in known.items():
  st,Ds=eval_base(K); rows.append({'name':nm,'source':'known','K':K,'R2':st['R2'],'R_phi':st['R_phi'],'R_J':st['R_J'],'D9':Ds}); print('KNOWN',nm,'R2',st['R2'],'Rphi',st['R_phi'],flush=True)
 # random common-base shears across 4 K6 bases
 for kn,K6 in K6s.items():
  v1,v2=np.array(K6[0],dtype=int),np.array(K6[1],dtype=int); n=0; t=time.time()
  for _ in range(600):
   ph=rng.integers(0,7,size=(3,2)); K=np.zeros((3,9),dtype=int); K[0,:6]=v1; K[1,:6]=v2; K[0,6:]=ph[:,0]; K[1,6:]=ph[:,1]; K[2,6:]=L
   st,Ds=eval_base(K); rows.append({'name':f'{kn}_r{n}','source':'random_phi_'+kn,'phi':ph.tolist(),'K':K.tolist(),'R2':st['R2'],'R_phi':st['R_phi'],'R_J':st['R_J'],'D9':Ds}); n+=1
  print('RANDOM',kn,'n',n,'sec',round(time.time()-t,2),'lowest so far',min(rows,key=lambda x:x['R_phi'])['R_phi'],flush=True)
 rows_sorted=sorted(rows,key=lambda x:x['R_phi'])
 # dedupe by K rows tuple
 seen=set(); uniq=[]
 for r in rows_sorted:
  key=tuple(map(tuple,r['K']))
  if key in seen: continue
  seen.add(key); uniq.append(r)
 out={'screened':len(rows),'unique_bases':len(uniq),'seconds':round(time.time()-t0,2),'top40_Rphi':uniq[:40],'known':[{k:r[k] for k in ['name','K','R2','R_phi','R_J','D9']} for r in rows if r['source']=='known']}
 json.dump(out,open(os.path.join(OUT,'01_screen_bases.json'),'w'),indent=1); print('TOP',[(r['name'],round(r['R_phi'],6),round(r['R2'],6),r['D9']) for r in uniq[:15]],'screened',len(rows),'sec',out['seconds'],flush=True)
if __name__=='__main__': main()
