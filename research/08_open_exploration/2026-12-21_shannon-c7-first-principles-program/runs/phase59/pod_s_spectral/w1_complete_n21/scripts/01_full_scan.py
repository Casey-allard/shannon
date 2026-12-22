"""01_full_scan.py -- all117649 n21 rank-1 shears from n18 n9bestRphi^2, m<=3 optimized
vectorized stats, 8-way fork parallel, low-D-first order, incremental JSONL/checkpoint saves."""
import importlib.util,itertools,json,os,time,multiprocessing as mp
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); CP=os.path.join(OUT,'checkpoints'); os.makedirs(CP,exist_ok=True)
spec=importlib.util.spec_from_file_location('fs',os.path.join(HERE,'fast_stats_m3.py')); fs=importlib.util.module_from_spec(spec); spec.loader.exec_module(fs); U1=fs.U1
K9=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=int); V=np.array([1,1,6],dtype=np.int8)
D9all=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int8); syn=(D9all.astype(np.int16)@K9.T)%7; codes=(syn.astype(np.int32)*(7**np.arange(3,dtype=np.int32))).sum(axis=1); order=np.argsort(codes,kind='stable'); counts=np.bincount(codes,minlength=343); starts=np.concatenate([[0],np.cumsum(counts)]); D0=D9all[order[:counts[0]]]; pre={i:D9all[order[starts[i]:starts[i+1]]] for i in range(343)}
def code3(v): return int(v[0])+7*int(v[1])+49*int(v[2])
def decode3(i): return (i%7,(i//7)%7,(i//49)%7)
def D21(sA,sB):
 nA=code3(tuple((-x)%7 for x in sA)); nB=code3(tuple((-x)%7 for x in sB)); pA=code3(sA); pB=code3(sB); A1=pre[nA];B1=pre[nB];A2=pre[pA];B2=pre[pB]; parts=[]
 for A,B,last in [(D0,D0,np.zeros(3,dtype=np.int8)),(A1,B1,V),(A2,B2,((-V)%7).astype(np.int8))]:
  n=len(A)*len(B); parts.append(np.hstack([np.repeat(A,len(B),axis=0),np.tile(B,(len(A),1)),np.tile(last,(n,1))]))
 return np.vstack(parts)
def work(s):
 sA=tuple(s[:3]); sB=tuple(s[3:]); D=D21(sA,sB); wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); st=fs.stats_fast(D,w,21)
 return (list(s),int(len(D)),float(st['R_phi']),float(st['R2']),float(st['R_J']),float(st['R_full']),float(st['E_a']),float(st['target']),float(st['C_full']))
def main():
 t0=time.time(); # all s pairs sorted by D=1681+2 cA cB ascending; ensure s0 first among its D ties
 cand=[]
 for a in range(343):
  sA=decode3(a); ca=int(counts[a])
  for b in range(343):
   sB=decode3(b); cb=int(counts[b]); d=1681+2*ca*cb; cand.append((d, sA+sB))
 cand.sort(key=lambda x:(x[0],x[1][:3],x[1][3:])); cand=[s for d,s in cand]
 print('candidates',len(cand),'Dmin/max',min(x[0] for x in []) if False else (cand[0] is not None),'first',cand[0],'D0',len(D0),'counts0',counts[0],flush=True)
 frows=open(os.path.join(CP,'rows.jsonl'),'a',buffering=1)
 rows=[]; best=None; bestR2=None; neg=0; done=0; lastcp=0; nw=min(8,os.cpu_count() or 1)
 ctx=mp.get_context('fork')
 with ctx.Pool(nw) as pool:
  for res in pool.imap_unordered(work,cand,chunksize=1):
   row={'s':res[0],'D':res[1],'R_phi':res[2],'R2':res[3],'R_J':res[4],'R_full':res[5],'E_a':res[6],'target':res[7],'C_full':res[8]}; done+=1
   if row['R_phi']!=row['R_phi']: continue
   frows.write(json.dumps(row)+'\n'); rows.append(row)
   if best is None or row['R_phi']<best['R_phi']: best=row; print('NEWBEST',done,round(time.time()-t0,1),best,flush=True)
   if bestR2 is None or row['R2']<bestR2['R2']: bestR2=row
   if row['R_phi']<=0: neg+=1
   if done%2000==0:
    top=sorted(rows,key=lambda x:x['R_phi'])[:30]; cp={'evals':done,'total':len(cand),'seconds':round(time.time()-t0,2),'best_Rphi':best,'best_R2':bestR2,'negative_count':neg,'top30_Rphi':top,'completed':done>=len(cand)}
    json.dump(cp,open(os.path.join(CP,'checkpoint.json'),'w'),indent=1); print('CP',done,'sec',round(time.time()-t0,1),'best',best['R_phi'],'best_s',best['s'],'bestR2',bestR2['R2'],flush=True)
 frows.close(); rows_sorted=sorted(rows,key=lambda x:x['R_phi']); out={'n18_basis':'n9bestRphi^2','evals':len(rows),'total':len(cand),'complete':len(rows)==len(cand),'seconds':round(time.time()-t0,2),'D_range':[min(x['D'] for x in rows),max(x['D'] for x in rows)],'best_Rphi':rows_sorted[0] if rows_sorted else None,'best_R2':min(rows,key=lambda x:x['R2']) if rows else None,'top50_Rphi':rows_sorted[:50],'rows':rows_sorted,'negative_count':neg,'thresholds':{'previous_s0_Rphi':1.011856245252067,'known_n21_best':0.9989360993582488,'n18_best':0.859365582278,'n12_record':0.5692533082091198}}
 json.dump(out,open(os.path.join(OUT,'02_full_scan.json'),'w'),indent=1); cp={'evals':len(rows),'total':len(cand),'seconds':out['seconds'],'best_Rphi':out['best_Rphi'],'best_R2':out['best_R2'],'top30_Rphi':rows_sorted[:30],'completed':out['complete']}; json.dump(cp,open(os.path.join(CP,'checkpoint.json'),'w'),indent=1); print('FINAL',len(rows),out['complete'],'best',out['best_Rphi'],'sec',out['seconds'],flush=True)
if __name__=='__main__': main()
