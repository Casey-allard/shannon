"""01_n21_broad_scan.py -- broad structured+random parallel scan of n21 rank-1 shears
from n18 n9phi^2. Factored preimages: K18 block diag of n9bestRphi; D21 size=1681+2*c(sA)c(sB)."""
import importlib.util,itertools,json,os,time,multiprocessing as mp
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P52='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase52/pod_s_spectral/w1_n18_from_n15/scripts/fast_stats.py'
spec=importlib.util.spec_from_file_location('fs',P52); fs=importlib.util.module_from_spec(spec); spec.loader.exec_module(fs); U1=fs.U1
K9=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=int); V=np.array([1,1,6],dtype=np.int8)
D9all=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int8); syn=(D9all.astype(np.int16)@K9.T)%7; codes=(syn.astype(np.int32)*(7**np.arange(3,dtype=np.int32))).sum(axis=1); order=np.argsort(codes,kind='stable'); counts=np.bincount(codes,minlength=343); starts=np.concatenate([[0],np.cumsum(counts)]); D0=D9all[order[:counts[0]]]; pre={i:D9all[order[starts[i]:starts[i+1]]] for i in range(343)}
def code3(v): return int(v[0])+7*int(v[1])+49*int(v[2])
def D21(sA,sB):
 nA=code3(tuple((-x)%7 for x in sA)); nB=code3(tuple((-x)%7 for x in sB)); pA=code3(sA); pB=code3(sB); A1=pre[nA];B1=pre[nB];A2=pre[pA];B2=pre[pB]; parts=[]
 for A,B,last in [(D0,D0,np.zeros(3,dtype=np.int8)),(A1,B1,V),(A2,B2,((-V)%7).astype(np.int8))]:
  n=len(A)*len(B); parts.append(np.hstack([np.repeat(A,len(B),axis=0),np.tile(B,(len(A),1)),np.tile(last,(n,1))]))
 return np.vstack(parts)
def work(s):
 sA=tuple(s[:3]); sB=tuple(s[3:]); D=D21(sA,sB); wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); st=fs.stats_fast(D,w,21)
 return (list(s),int(len(D)),float(st['R_phi']),float(st['R2']),float(st['R_J']),float(st['R_full']),float(st['E_a']),float(st['target']),float(st['C_full']))
def main():
 t0=time.time(); cand=set()
 cand.add((0,0,0,0,0,0))
 for i in range(6):
  for c in range(1,7):
   s=[0]*6; s[i]=c; cand.add(tuple(s))
 # all 0,±1 vectors
 for s in itertools.product([0,1,6],repeat=6): cand.add(s)
 # block-diagonal families: vary A only, B only, sA=sB, sA=-sB
 for a in range(343):
  sA=(a%7,(a//7)%7,(a//49)%7); cand.add(sA+(0,0,0)); cand.add((0,0,0)+sA); cand.add(sA+sA); cand.add(sA+tuple((-x)%7 for x in sA))
 rng=np.random.default_rng(20261253)
 for _ in range(1100): cand.add(tuple(int(x) for x in rng.integers(0,7,size=6)))
 for _ in range(500):
  s=np.zeros(6,dtype=int); k=int(rng.integers(1,5)); idx=rng.choice(6,size=k,replace=False); s[idx]=rng.integers(1,7,size=k); cand.add(tuple(int(x) for x in s))
 cand=sorted(cand); print('candidates',len(cand),'cpu',os.cpu_count(),flush=True)
 # parallel fork map with chunksize
 ctx=mp.get_context('fork'); nw=min(8,os.cpu_count() or 1); t=time.time()
 with ctx.Pool(nw) as pool: res=pool.map(work,cand,chunksize=max(1,len(cand)//(nw*8)))
 rows=[{'s':r[0],'D':r[1],'R_phi':r[2],'R2':r[3],'R_J':r[4],'R_full':r[5],'E_a':r[6],'target':r[7],'C_full':r[8]} for r in res]
 rows_sorted=sorted(rows,key=lambda x:x['R_phi']); best=rows_sorted[0]; bestR2=min(rows,key=lambda x:x['R2']); print('done',len(rows),'sec',round(time.time()-t,2),'bestRphi',best,'bestR2',bestR2,flush=True)
 out={'n18_basis':'n9bestRphi^2','K18_rank':6,'D18_size':1681,'D9_counts_range':[int(counts.min()),int(counts.max())],'candidates':len(cand),'evals':len(rows),'seconds':round(time.time()-t0,2),'best_Rphi':best,'best_R2':bestR2,'top20_Rphi':rows_sorted[:20],'rows':rows,'thresholds':{'n18_best_Rphi':0.859365582278,'n18_direct_D141_K6min':0.8661007125431222,'n12_record':0.5692533082091198}}
 json.dump(out,open(os.path.join(OUT,'01_n21_broad_scan.json'),'w'),indent=1); print('wrote',out['seconds'])
if __name__=='__main__': main()
