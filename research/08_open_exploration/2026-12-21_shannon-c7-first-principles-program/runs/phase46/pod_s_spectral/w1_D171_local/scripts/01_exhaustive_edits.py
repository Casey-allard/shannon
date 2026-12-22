"""01_exhaustive_edits.py -- validate n12 D171 record; exhaustive single-entry edits,
structured shift moves, coordinate swaps, sign flips, GL4 row invariance."""
import importlib.util,itertools,json,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36); U1=p36.U1; P=7
K0=np.array([[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]],dtype=int)
D12=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int16)
HCOEF=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int16); HCOEF=HCOEF[np.any(HCOEF!=0,axis=1)]
def rank_mod(M):
 M=np.array(M,dtype=int)%7; rows,cols=M.shape; r=0
 for c in range(cols):
  piv=None
  for i in range(r,rows):
   if M[i,c]%7: piv=i; break
  if piv is None: continue
  M[[r,piv]]=M[[piv,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=M[r]*inv%7
  for i in range(rows):
   if i!=r and M[i,c]%7:
    f=M[i,c]%7; M[i]=(M[i]-f*M[r])%7
  r+=1
 return r
def evalK(K,compute_ec=False):
 rank=rank_mod(K)
 if rank!=4: return {'valid':False,'rank':rank,'reason':'rank'}
 Kv=(HCOEF@K)%7; bad=int(np.sum(~np.any((Kv==3)|(Kv==4),axis=1)))
 if bad>0: return {'valid':False,'rank':rank,'hitting_bad':bad,'reason':'hitting'}
 mask=np.all((D12@K.T)%7==0,axis=1); D=D12[mask]; wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); st=p36.stats(D,w,range(12),12)
 return {'valid':True,'rank':rank,'hitting_bad':0,'D':int(len(D)),'Z':float(w.sum()),'R2':st['R2'],'R_phi':st['R_phi'],'R_J':st['R_J'],'R_full':st['R_full'],'E_a':st['E_a'],'target':st['target'],'C_full':st['C_full'],'EC':st['EC'] if compute_ec else None}
def main():
 t0=time.time(); out={'K0':K0.tolist(),'baseline':evalK(K0,True)}; b=out['baseline']; print('BASE',{k:b[k] for k in ['rank','hitting_bad','D','R2','R_phi','R_J','R_full','E_a','target','C_full']},'sec',round(time.time()-t0,2),flush=True)
 # exhaustive single-entry edits
 t1=time.time(); edits=[]; valid_edits=[]; tested=0
 for r in range(4):
  for c in range(12):
   for val in range(7):
    if val==K0[r,c]: continue
    K=K0.copy(); K[r,c]=val; tested+=1; ev=evalK(K,False)
    if ev['valid']:
     rec={'edit':[r,c],'from':int(K0[r,c]),'to':int(val),**ev}; rec.pop('EC',None); valid_edits.append(rec); edits.append(rec)
 out['single_entry_edits']={'tested':tested,'valid_hitting_rank4':len(valid_edits),'seconds':round(time.time()-t1,2),'best_R2':min(valid_edits,key=lambda x:x['R2']) if valid_edits else None,'best_Rphi':min(valid_edits,key=lambda x:x['R_phi']) if valid_edits else None,'best_RJ':min(valid_edits,key=lambda x:x['R_J']) if valid_edits else None,'rows':valid_edits}
 print('SINGLE EDITS tested',tested,'valid',len(valid_edits),'sec',round(time.time()-t1,2),'bestR2',out['single_entry_edits']['best_R2'],'bestRphi',out['single_entry_edits']['best_Rphi'],flush=True)
 json.dump(out,open(os.path.join(OUT,'01_exhaustive_edits.json'),'w'),indent=1)
 # structured shift moves: row4 first9 single 5 moved from coord6 to pos j 0..8 values1..6
 t1=time.time(); shifts=[]
 for j in range(9):
  for val in range(1,7):
   K=K0.copy(); K[3,6]=0; K[3,j]=val
   if np.array_equal(K,K0): continue
   ev=evalK(K,False)
   if ev['valid']: rec={'move_row4':[j,val],'from_pos':6,**ev}; shifts.append(rec)
 out['row4_shift_moves']={'count':len(shifts),'seconds':round(time.time()-t1,2),'best_R2':min(shifts,key=lambda x:x['R2']) if shifts else None,'best_Rphi':min(shifts,key=lambda x:x['R_phi']) if shifts else None,'rows':shifts}
 print('ROW4 SHIFTS valid',len(shifts),'sec',round(time.time()-t1,2),'bestR2',out['row4_shift_moves']['best_R2'],flush=True)
 json.dump(out,open(os.path.join(OUT,'01_exhaustive_edits.json'),'w'),indent=1)
 # row3 last3 single-nonzero moves
 t1=time.time(); r3m=[]
 for j in range(9,12):
  for val in range(1,7):
   K=K0.copy(); K[2,9:12]=[0,0,0]; K[2,j]=val
   ev=evalK(K,False)
   if ev['valid']: rec={'move_row3_last':[j,val],**ev}; r3m.append(rec)
 out['row3_last_moves']={'count':len(r3m),'seconds':round(time.time()-t1,2),'best_R2':min(r3m,key=lambda x:x['R2']) if r3m else None,'rows':r3m}
 print('ROW3 moves valid',len(r3m),'sec',round(time.time()-t1,2),'bestR2',out['row3_last_moves']['best_R2'],flush=True)
 # coordinate swaps: use D baseline permutation stats
 D0=D12[np.all((D12@K0.T)%7==0,axis=1)]; wt0=np.sum(D0!=0,axis=1); w0=np.array([U1**int(x) for x in wt0]); swaps=[]; t1=time.time()
 t1=time.time()
 for i in range(12):
  for j in range(i+1,12):
   o=list(range(12)); o[i],o[j]=o[j],o[i]; st=p36.stats(D0,w0,o,12); swaps.append({'swap':[i,j],'R2':st['R2'],'R_phi':st['R_phi'],'R_J':st['R_J'],'R_full':st['R_full']})
 out['coordinate_swaps']={'count':len(swaps),'seconds':round(time.time()-t1,2),'best_R2':min(swaps,key=lambda x:x['R2']),'best_Rphi':min(swaps,key=lambda x:x['R_phi']),'rows':swaps}
 print('SWAPS bestR2',out['coordinate_swaps']['best_R2'],'bestRphi',out['coordinate_swaps']['best_Rphi'],flush=True)
 # sign flips
 t1=time.time(); signs=[]
 for i in range(12):
  Ds=D0.copy(); Ds[:,i]=(Ds[:,i]*6)%7; st=p36.stats(Ds,w0,range(12),12); signs.append({'flip':i,'R2':st['R2'],'R_phi':st['R_phi'],'R_J':st['R_J']})
 mx=max(max(abs(x[k]-b[k]) for k in ['R2','R_phi','R_J']) for x in signs)
 out['sign_flips']={'count':12,'max_abs_diff':float(mx),'invariant':bool(mx<1e-9),'rows':signs}
 # GL4 random row combinations invariance
 rng=np.random.default_rng(20261246); gl=[]
 for _ in range(5):
  while True:
   M=rng.integers(0,7,size=(4,4)); 
   if rank_mod(M)==4: break
  K=(M@K0)%7; ev=evalK(K,False); gl.append({'M':M.tolist(),'D':ev['D'],'R2':ev['R2'],'R_phi':ev['R_phi'],'R_J':ev['R_J'],'same_as_baseline':bool(abs(ev['R2']-b['R2'])<1e-13 and abs(ev['R_phi']-b['R_phi'])<1e-13)})
 out['GL4_invariance']={'tests':gl,'all_same':all(x['same_as_baseline'] for x in gl)}
 out['best']={'R2':min(valid_edits+shifts+r3m,key=lambda x:x['R2']) if (valid_edits or shifts or r3m) else None,'Rphi':min(valid_edits+shifts+r3m,key=lambda x:x['R_phi']) if (valid_edits or shifts or r3m) else None}
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'01_exhaustive_edits.json'),'w'),indent=1); print('wrote',out['seconds'],'GL4same',out['GL4_invariance']['all_same'],flush=True)
if __name__=='__main__': main()
