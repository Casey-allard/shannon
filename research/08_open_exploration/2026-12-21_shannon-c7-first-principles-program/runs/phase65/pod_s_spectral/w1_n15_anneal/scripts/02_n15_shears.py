"""02_n15_shears.py -- all2401 rank-1 shears from new n12 D153 record to n15, exact D/stats."""
import itertools,json,math,os,time,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('fs',os.path.join(HERE,'fast_stats_m3.py')); fs=importlib.util.module_from_spec(spec); spec.loader.exec_module(fs); U1=fs.U1
K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=int); V=np.array([1,1,6],dtype=np.int8)
D12all=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); WT12=np.sum(D12all!=0,axis=1)
def main():
 t0=time.time(); syn=(D12all.astype(np.int16)@K12.T)%7; codes=(syn.astype(np.int32)*(7**np.arange(4,dtype=np.int32))).sum(axis=1); order=np.argsort(codes,kind='stable'); counts=np.bincount(codes,minlength=2401); starts=np.concatenate([[0],np.cumsum(counts)]); idx0=order[:counts[0]]; print('D12 kernel',len(idx0),'counts range',counts.min(),counts.max(),flush=True)
 best=None; rows=[]
 for s in itertools.product(range(7),repeat=4):
  neg=tuple((-x)%7 for x in s); cn=sum(int(neg[i])*7**i for i in range(4)); cp=sum(int(s[i])*7**i for i in range(4)); negi=order[starts[cn]:starts[cn+1]]; posi=order[starts[cp]:starts[cp+1]]
  D=np.vstack([np.hstack([D12all[idx0],np.zeros((len(idx0),3),dtype=np.int8)]),np.hstack([D12all[negi],np.tile(V,(len(negi),1)).astype(np.int8)]),np.hstack([D12all[posi],np.tile((-V)%7,(len(posi),1)).astype(np.int8)])])
  wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); st=fs.stats_fast(D,w,15); rec={'s':list(s),'D':int(len(D)),'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E_a':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full'])}; rows.append(rec)
  if best is None or rec['R_phi']<best['R_phi']: best=rec
 rows_sorted=sorted(rows,key=lambda x:x['R_phi']); out={'K12':K12.tolist(),'evals':len(rows),'seconds':round(time.time()-t0,2),'D_min':min(x['D'] for x in rows),'D_max':max(x['D'] for x in rows),'best_Rphi':rows_sorted[0],'best_R2':min(rows,key=lambda x:x['R2']),'top20_Rphi':rows_sorted[:20],'s0':next(x for x in rows if x['s']==[0,0,0,0]),'rows':rows}; json.dump(out,open(os.path.join(OUT,'02_n15_shears.json'),'w'),indent=1); print('BEST',out['best_Rphi'],'s0',out['s0'],'D range',out['D_min'],out['D_max'],'sec',out['seconds'],flush=True)
if __name__=='__main__': main()
