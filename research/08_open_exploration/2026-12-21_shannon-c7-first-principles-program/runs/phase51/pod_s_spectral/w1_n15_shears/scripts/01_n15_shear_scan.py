"""01_n15_shear_scan.py -- all2401 s in F7^4 rank-1 shears of D141 ordered n12 record
to n15; evaluate D15,Rphi,R2,RJ,Rfull,Ea,target,Cfull; incremental save."""
import importlib.util,itertools,json,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36); U1=p36.U1
K12=np.array([[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,1,2,2,1,2,4,0,3,6]],dtype=int)
D12all=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); WT12=np.sum(D12all!=0,axis=1); V=np.array([1,1,6],dtype=int); wtV=3
def main():
 t0=time.time(); syn=(D12all.astype(np.int16)@K12.T)%7; by={}
 for idx,row in enumerate(syn): by.setdefault(tuple(int(x) for x in row),[]).append(idx)
 idx0=np.array(by.get((0,0,0,0),[]),dtype=int); print('D12 kernel',len(idx0),'by groups',len(by),'preimage count minmax',min(len(v) for v in by.values()),max(len(v) for v in by.values()),flush=True)
 # validate K12 baseline
 Db=D12all[idx0]; wb=np.array([U1**int(x) for x in WT12[idx0]]); stb=p36.stats(Db,wb,range(12),12); out={'K12':K12.tolist(),'K12_validation':{'D':len(idx0),'R2':stb['R2'],'R_phi':stb['R_phi'],'R_J':stb['R_J'],'R_full':stb['R_full'],'E_a':stb['E_a'],'target':stb['target'],'C_full':stb['C_full']},'rows':[]}
 print('K12 VALID D',len(idx0),'R2',stb['R2'],'Rphi',stb['R_phi'],'Rfull',stb['R_full'],flush=True)
 best={k:(9,None,None) for k in ['R_phi','R2','R_J','R_full']}; idx0list=idx0.tolist(); rows=[]
 for si,s in enumerate(itertools.product(range(7),repeat=4)):
  neg=tuple((-x)%7 for x in s); dneg=np.array(by.get(neg,[]),dtype=int); dpos=np.array(by.get(s,[]),dtype=int)
  parts=[np.hstack([D12all[idx0],np.zeros((len(idx0),3),dtype=np.int8)]),np.hstack([D12all[dneg],np.tile(V,(len(dneg),1)).astype(np.int8)]),np.hstack([D12all[dpos],np.tile((-V)%7,(len(dpos),1)).astype(np.int8)])]
  D=np.vstack(parts); wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); st=p36.stats(D,w,range(15),15)
  rec={'s':list(s),'D':int(len(D)),'R_phi':st['R_phi'],'R2':st['R2'],'R_J':st['R_J'],'R_full':st['R_full'],'E_a':st['E_a'],'target':st['target'],'C_full':st['C_full']}; rows.append(rec)
  for k in best:
   if st[k]<best[k][0]: best[k]=(st[k],list(s),st,len(D))
  if (si+1)%200==0: print('scan',si+1,'sec',round(time.time()-t0,1),'minRphi',best['R_phi'][0],'s',best['R_phi'][1],'D',len(D),flush=True); out['rows']=rows; out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'01_n15_shear_scan.json'),'w'),indent=1)
 out['rows']=rows; out['min_Rphi']={'value':best['R_phi'][0],'s':best['R_phi'][1],'D':best['R_phi'][3],**{k:best['R_phi'][2][k] for k in ['R2','R_J','R_full','E_a','target','C_full','EC']}}; out['min_R2']={'value':best['R2'][0],'s':best['R2'][1],'R_phi':best['R2'][2]['R_phi'],'D':best['R2'][3]}; out['min_RJ']={'value':best['R_J'][0],'s':best['R_J'][1]}; out['min_Rfull']={'value':best['R_full'][0],'s':best['R_full'][1]}; out['D_min']=min(x['D'] for x in rows); out['D_max']=max(x['D'] for x in rows); out['s0_record']=[x for x in rows if x['s']==[0,0,0,0]][0]; out['seconds']=round(time.time()-t0,2); out['evals']=len(rows); json.dump(out,open(os.path.join(OUT,'01_n15_shear_scan.json'),'w'),indent=1); print('BEST_Rphi',out['min_Rphi'],'BEST_R2',out['min_R2'],'D range',out['D_min'],out['D_max'],'sec',out['seconds'],flush=True)
if __name__=='__main__': main()
