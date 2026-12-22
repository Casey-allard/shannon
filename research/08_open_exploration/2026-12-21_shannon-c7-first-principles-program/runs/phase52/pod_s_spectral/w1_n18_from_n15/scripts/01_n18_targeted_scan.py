"""01_n18_targeted_scan.py -- targeted n18 shear evaluation from n15 D141⊕H3 record.
Builds D15 preimage map once; evaluates s=0, coordinate directions, w3 neighbor, random."""
import importlib.util,itertools,json,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('fs',os.path.join(HERE,'fast_stats.py')); fs=importlib.util.module_from_spec(spec); spec.loader.exec_module(fs); U1=fs.U1
K12=np.array([[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,1,2,2,1,2,4,0,3,6]],dtype=int)
K15=np.vstack([np.hstack([K12,np.zeros((4,3),dtype=int)]),np.array([[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]])]); V=np.array([1,1,6],dtype=int)
def main():
 t0=time.time(); D15=np.array(list(itertools.product([0,1,6],repeat=15)),dtype=np.int8); syn=(D15.astype(np.int16)@K15.T)%7; codes=(syn.astype(np.int32)*(7**np.arange(5,dtype=np.int32))).sum(axis=1); order=np.argsort(codes,kind='stable'); counts=np.bincount(codes,minlength=16807); starts=np.concatenate([[0],np.cumsum(counts)]); idx0=order[:counts[0]]
 print('precomp sec',round(time.time()-t0,2),'D15 kernel',len(idx0),'preimage minmax',counts.min(),counts.max(),flush=True)
 def eval_s(s):
  cn=sum(((-int(s[i]))%7)*7**i for i in range(5)); cp=sum(int(s[i])*7**i for i in range(5)); dn=D15[order[starts[cn]:starts[cn+1]]]; dp=D15[order[starts[cp]:starts[cp+1]]]
  D=np.vstack([np.hstack([D15[idx0],np.zeros((len(idx0),3),dtype=np.int8)]),np.hstack([dn,np.tile(V,(len(dn),1)).astype(np.int8)]),np.hstack([dp,np.tile((-V)%7,(len(dp),1)).astype(np.int8)])]); wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); st=fs.stats_fast(D,w,18); return D,wt,st
 out={'setup':{'D15_kernel':int(len(idx0)),'D18_Dmin':None,'D18_Dmax':None,'precomp_seconds':round(time.time()-t0,2)},'evals':[],'note':'targeted subset only; full16807 not completed at lead wrap'}
 candidates=[('s0',(0,0,0,0,0)),('w3_neighbor',(0,0,0,0,2))]
 for i in range(5):
  for c in range(1,7):
   s=[0]*5; s[i]=c; candidates.append((f'dir{i}_val{c}',tuple(s)))
 rng=np.random.default_rng(20261252)
 for k in range(8): candidates.append((f'random{k}',tuple(int(x) for x in rng.integers(0,7,size=5))))
 seen=set()
 for nm,s in candidates:
  if s in seen: continue
  seen.add(s); D,wt,st=eval_s(s); rec={'name':nm,'s':list(s),'D':int(len(D)),'R2':st['R2'],'R_phi':st['R_phi'],'R_J':st['R_J'],'R_full':st['R_full'],'E_a':st['E_a'],'target':st['target'],'C_full':st['C_full']}; out['evals'].append(rec)
  if len(out['evals'])==1: print('EVAL0',nm,s,'D',len(D),'R2',st['R2'],'Rphi',st['R_phi'],flush=True)
 out['D_min']=min(x['D'] for x in out['evals']); out['D_max']=max(x['D'] for x in out['evals']); out['best_Rphi']=min(out['evals'],key=lambda x:x['R_phi']); out['best_R2']=min(out['evals'],key=lambda x:x['R2']); out['evals_count']=len(out['evals']); out['seconds']=round(time.time()-t0,2)
 json.dump(out,open(os.path.join(OUT,'01_n18_targeted_scan.json'),'w'),indent=1); print('BEST',out['best_Rphi'],'BESTR2',out['best_R2'],'evals',out['evals_count'],'sec',out['seconds'],flush=True)
if __name__=='__main__': main()
