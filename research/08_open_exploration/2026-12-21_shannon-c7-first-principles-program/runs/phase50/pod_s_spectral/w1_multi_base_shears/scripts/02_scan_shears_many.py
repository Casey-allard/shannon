"""02_scan_shears_many.py -- all343 rank-1 shears for several screened n9 hitting bases;
evaluate Rphi/R2/RJ/Rfull; incremental save."""
import importlib.util,itertools,json,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36); U1=p36.U1
D9all=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int8); WT9=np.sum(D9all!=0,axis=1); WD9=np.array([U1**int(w) for w in WT9]); V=np.array([1,1,6],dtype=int); wtV=3
def rank_mod(M):
 M=np.array(M,dtype=int)%7; rows,cols=M.shape; r=0
 for c in range(cols):
  piv=next((i for i in range(r,rows) if M[i,c]%7),None)
  if piv is None: continue
  M[[r,piv]]=M[[piv,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=M[r]*inv%7
  for i in range(4):
   if i!=r and i<rows and M[i,c]%7:
    f=M[i,c]%7; M[i]=(M[i]-f*M[r])%7
  r+=1
 return r
def verify_hitting(K,rankexp):
 co=np.array(list(itertools.product(range(7),repeat=3 if rankexp==3 else 4)),dtype=np.int8); Kv=(co.astype(np.int16)@K)%7; zero=np.all(Kv==0,axis=1); bad=int(np.sum((~zero)&(~np.any((Kv==3)|(Kv==4),axis=1)))); return bad,int(np.sum(~zero))
def scan_base(K9,name):
 t0=time.time(); K9=np.array(K9,dtype=int); bad,nz=verify_hitting(K9,3); syn=(D9all.astype(np.int16)@K9.T)%7; by={}
 for idx,row in enumerate(syn): by.setdefault(tuple(int(x) for x in row),[]).append(idx)
 idx0=np.array(by.get((0,0,0),[]),dtype=int); rows=[]; best={k:(9,None,None) for k in ['R_phi','R2','R_J','R_full']}
 for s in itertools.product(range(7),repeat=3):
  dneg=np.array(by.get(tuple((-x)%7 for x in s),[]),dtype=int); dpos=np.array(by.get(s,[]),dtype=int)
  parts=[np.hstack([D9all[idx0],np.zeros((len(idx0),3),dtype=np.int8)]),np.hstack([D9all[dneg],np.tile(V,(len(dneg),1)).astype(np.int8)]),np.hstack([D9all[dpos],np.tile((-V)%7,(len(dpos),1)).astype(np.int8)])]
  D=np.vstack(parts); wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); st=p36.stats(D,w,range(12),12)
  rec={'s':list(s),'D':int(len(D)),'R_phi':st['R_phi'],'R2':st['R2'],'R_J':st['R_J'],'R_full':st['R_full'],'E_a':st['E_a'],'target':st['target'],'C_full':st['C_full']}; rows.append(rec)
  for k in best:
   if st[k]<best[k][0]: best[k]=(st[k],list(s),st,len(D))
 dt=round(time.time()-t0,2); print('BASESCAN',name,'K9bad',bad,'D9',len(idx0),'D12range',min(x['D'] for x in rows),max(x['D'] for x in rows),'minRphi',best['R_phi'][0],'s',best['R_phi'][1],'minR2',best['R2'][0],'s',best['R2'][1],'sec',dt,flush=True)
 return {'name':name,'K9':K9.tolist(),'K9_hitting_bad':bad,'K9_nonzero':nz,'K9_rank':rank_mod(K9),'D9_size':int(len(idx0)),'D12_min':min(x['D'] for x in rows),'D12_max':max(x['D'] for x in rows),'seconds':dt,'min_Rphi':{'value':best['R_phi'][0],'s':best['R_phi'][1],**{k:best['R_phi'][2][k] for k in ['R2','R_J','R_full','E_a','target','C_full']},'D':best['R_phi'][3]},'min_R2':{'value':best['R2'][0],'s':best['R2'][1],'R_phi':best['R2'][2]['R_phi']},'min_RJ':{'value':best['R_J'][0],'s':best['R_J'][1]},'rows':rows}
def main():
 scr=json.load(open(os.path.join(OUT,'01_screen_bases.json'))); out={'scan_seconds':None,'bases':{},'known_phase44_reference':{'min_Rphi_by_base':{'n9bestR2':0.6167566463601095,'n9bestRphi':0.5821734541027817,'n9orbit6split':0.6256674549006442,'n9orbit5split':0.6250419828141256,'n9bestgap':0.6090599090370326}}}
 # selection: rescan known C1 validation, plus top10 random unique bases
 sel=[('known_C1_n9bestRphi',next(r['K'] for r in scr['known'] if r['name']=='n9bestRphi'))]
 cnt=0
 for r in scr['top40_Rphi']:
  if r['source']=='known': continue
  sel.append((r['name'],r['K'])); cnt+=1
  if cnt>=10: break
 print('SELECTED',[(n,len(K),len(K[0])) for n,K in sel],flush=True)
 t0=time.time()
 for name,K in sel:
  res=scan_base(K,name); out['bases'][name]=res; out['scan_seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'02_scan_shears_many.json'),'w'),indent=1)
 out['best_Rphi']=min([v['min_Rphi'] | {'base':k} for k,v in out['bases'].items()],key=lambda x:x['value'])
 out['best_R2']=min([v['min_R2'] | {'base':k} for k,v in out['bases'].items()],key=lambda x:x['value'])
 out['evals']=sum(len(v['rows']) for v in out['bases'].values()); out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'02_scan_shears_many.json'),'w'),indent=1)
 print('BEST_Rphi',out['best_Rphi'],'BEST_R2',out['best_R2'],'evals',out['evals'],'sec',out['seconds'],flush=True)
if __name__=='__main__': main()
