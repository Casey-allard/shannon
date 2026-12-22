"""03_local_hillclimb.py -- limited hillclimb on D171 witness: order swaps/random and
K single-entry edits, tracking R2/Rphi bests."""
import importlib.util,itertools,json,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36); U1=p36.U1
K0=np.array([[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]],dtype=int)
D12=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int16); HCOEF=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int16); HCOEF=HCOEF[np.any(HCOEF!=0,axis=1)]
def rank_mod(M):
 M=np.array(M,dtype=int)%7; rows,cols=M.shape; r=0
 for c in range(cols):
  piv=next((i for i in range(r,rows) if M[i,c]%7),None)
  if piv is None: continue
  M[[r,piv]]=M[[piv,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=M[r]*inv%7
  for i in range(rows):
   if i!=r and M[i,c]%7:
    f=M[i,c]%7; M[i]=(M[i]-f*M[r])%7
  r+=1
 return r
def evalK(K):
 if rank_mod(K)!=4: return None
 Kv=(HCOEF@K)%7
 if np.any(~np.any((Kv==3)|(Kv==4),axis=1)): return None
 D=D12[np.all((D12@K.T)%7==0,axis=1)]; wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); st=p36.stats(D,w,range(12),12)
 return D,w,st
def main():
 t0=time.time(); out={}
 # order scan on D171
 D,w,st=evalK(K0); base=st
 rng=np.random.default_rng(20261246); bestR2=(st['R2'],list(range(12)),st); bestRphi=(st['R_phi'],list(range(12)),st); bestRJ=(st['R_J'],list(range(12)),st); rnd=[]; t=time.time()
 for _ in range(160):
  o=rng.permutation(12).tolist(); s=p36.stats(D,w,o,12); rnd.append({'order':o,'R2':s['R2'],'R_phi':s['R_phi'],'R_J':s['R_J']})
  for key,val,stv in [('R2',s['R2'],s),('R_phi',s['R_phi'],s),('R_J',s['R_J'],s)]:
   if val<{'R2':bestR2,'R_phi':bestRphi,'R_J':bestRJ}[key][0]: {'R2':bestR2,'R_phi':bestRphi,'R_J':bestRJ}[key]=(val,o,stv)
 print('random160',round(time.time()-t,2),'best', {k:(v[0],v[1]) for k,v in [('R2',bestR2),('Rphi',bestRphi),('RJ',bestRJ)]},flush=True)
 hills={}
 for key in ['R2','R_phi']:
  starts=[('identity',list(range(12))),('best_rand',min(rnd,key=lambda x:x[key])['order'])]
  runs=[]
  for sn,o0 in starts:
   cur=list(o0); s=p36.stats(D,w,cur,12); val=s[key]; it=0
   while it<4:
    it+=1; imp=False; bv=val; bo=None; bs=None
    for i in range(12):
     for j in range(i+1,12):
      o=cur.copy(); o[i],o[j]=o[j],o[i]; ss=p36.stats(D,w,o,12)
      if ss[key]<bv-1e-13: bv=ss[key]; bo=o; bs=ss; imp=True
    if not imp: break
    cur=bo; val=bv; s=bs
   runs.append({'start':sn,'value':val,'order':cur,'R2':s['R2'],'R_phi':s['R_phi'],'R_J':s['R_J'],'iters':it})
  hills[key]=runs
 out['order_hillclimb']={'random_count':160,'random_best_R2':min(rnd,key=lambda x:x['R2']),'random_best_Rphi':min(rnd,key=lambda x:x['R_phi']),'random_best_RJ':min(rnd,key=lambda x:x['R_J']),'runs':hills,'seconds':round(time.time()-t,2)}
 print('order hills', {k:[(r['start'],r['value'],r['order']) for r in runs] for k,runs in hills.items()},flush=True)
 # K single-entry hillclimb
 def neigh(K):
  out=[]
  for r in range(4):
   for c in range(12):
    for val in range(7):
     if val==K[r,c]: continue
     K2=K.copy(); K2[r,c]=val; ev=evalK(K2)
     if ev is not None:
      D2,w2,st2=ev; out.append((st2,K2,[[r,c],int(val)]))
  return out
 kh={}; t=time.time()
 st0=evalK(K0)[2]; runsK={}
 for key in ['R2','R_phi']:
  cur=K0.copy(); cur_st=st0; cur_val=cur_st[key]; traj=[]
  for it in range(2):
   nb=neigh(cur); best=None
   for st2,K2,ed in nb:
    if st2[key]<cur_val-1e-13 and (best is None or st2[key]<best[0]): best=(st2[key],K2,st2,ed)
   if best is None: break
   cur_val,K2,cur_st,ed=best; traj.append({'it':it+1,'edit':ed,'value':cur_val,'D':len(evalK(K2)[0]),'R2':cur_st['R2'],'R_phi':cur_st['R_phi'],'R_J':cur_st['R_J'],'R_full':cur_st['R_full']}); cur=K2
  runsK[key]={'traj':traj,'final_K':cur.tolist(),'final_stats':{k:cur_st[k] for k in ['R2','R_phi','R_J','R_full','E_a','target','C_full','EC']}}
 kh['K_hillclimb']={'runs':runsK,'seconds':round(time.time()-t,2)}; print('K hills', {k:(v['final_stats']['R2'],v['final_stats']['R_phi'],v['final_K']) for k,v in runsK.items()},'sec',round(time.time()-t,2),flush=True)
 out['K_hillclimb']=kh; out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'03_local_hillclimb.json'),'w'),indent=1); print('wrote',out['seconds'])
if __name__=='__main__': main()
