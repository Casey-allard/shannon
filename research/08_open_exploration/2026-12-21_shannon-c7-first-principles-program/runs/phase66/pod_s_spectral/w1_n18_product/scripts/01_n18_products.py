"""01_n18_products.py -- verify n18=n15new⊕L3 product independently; additive tables."""
import itertools,json,math,os,time,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
sp=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(sp); sp.loader.exec_module(p36); U1=p36.U1
spec=importlib.util.spec_from_file_location('n15',os.path.join(HERE,'n15_lib.py')); n15=importlib.util.module_from_spec(spec); spec.loader.exec_module(n15)
GRID={n:np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int8) for n in [3,6,9,12]}
def statsK(K):
 K=np.array(K,dtype=int)%7; n=K.shape[1]; G=GRID[n]; mask=np.all((G.astype(np.int16)@K.T)%7==0,axis=1); D=G[mask]; wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); st=p36.stats(D,w,range(n),n)
 # rank
 M=K.copy(); r=0
 for c in range(n):
  piv=next((i for i in range(r,K.shape[0]) if M[i,c]%7),None)
  if piv is None: continue
  M[[r,piv]]=M[[piv,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=M[r]*inv%7
  for i in range(K.shape[0]):
   if i!=r and M[i,c]%7: M[i]=(M[i]-int(M[i,c])*M[r])%7
  r+=1
 return {'K':K.tolist(),'n':n,'rank':r,'D':int(len(D)),'Z':float(w.sum()),'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E_a':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'EC':st['EC']}
def blockdiag(mats):
 tr=sum(M.shape[0] for M in mats); tc=sum(M.shape[1] for M in mats); K=np.zeros((tr,tc),dtype=int); r=c=0
 for M in mats: K[r:r+M.shape[0],c:c+M.shape[1]]=M; r+=M.shape[0]; c+=M.shape[1]
 return K
def hitting_stats(K):
 r=K.shape[0]; co=np.array(list(itertools.product(range(7),repeat=r)),dtype=np.int8); co=co[np.any(co!=0,axis=1)]; Kv=(co.astype(np.int16)@K)%7; ok=np.any((Kv==3)|(Kv==4),axis=1); return {'rank':int(n15.rref(K).shape[0]) if n15.rref(K) is not None else -1,'coeff_count':int(len(co)),'hitting_bad':int(np.sum(~ok)),'hitting_good':int(np.sum(ok))}
def main():
 t0=time.time()
 K15=np.array([[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]],dtype=int)
 K3=np.array([[1,2,3]],dtype=int); K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=int)
 K9=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=int)
 K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=int)
 # compute n15new factor via split D builder (not direct3^15 grid)
 D15,wt15=n15.buildD(K15); w15=np.array([U1**int(x) for x in wt15]); st15=p36.stats(D15,w15,range(15),15)
 f15={'K':K15.tolist(),'n':15,'rank':5,'D':int(len(D15)),'Z':float(w15.sum()),'R_phi':float(st15['R_phi']),'R2':float(st15['R2']),'R_J':float(st15['R_J']),'R_full':float(st15['R_full']),'E_a':float(st15['E_a']),'target':float(st15['target']),'C_full':float(st15['C_full']),'EC':st15['EC'],'hitting':hitting_stats(K15)}
 print('N15NEW',f15['D'],f15['rank'],f15['hitting'],f15['Z'],f15['R_phi'],f15['R2'],f15['R_J'],f15['R_full'],f15['E_a'],f15['target'],f15['C_full'],flush=True)
 L3=statsK(K3); K6s=statsK(K6); K9s=statsK(K9); K12s=statsK(K12)
 for nm,f in [('L3',L3),('n6_Rphi_min',K6s),('n9bestRphi',K9s),('n12new',K12s)]: print('FACTOR',nm,'n',f['n'],'rank',f['rank'],'D',f['D'],'Z',f['Z'],'Rphi',f['R_phi'],'R2',f['R2'],'target',f['target'],flush=True)
 # n18 product
 K18=blockdiag([K15,K3]); hs=hitting_stats(K18)
 # direct D cartesian
 D3=GRID[3][np.all((GRID[3].astype(np.int16)@K3.T)%7==0,axis=1)]; D18=np.hstack([np.repeat(D15,len(D3),axis=0),np.tile(D3,(len(D15),1))]); W18=np.repeat(wt15,len(D3))+np.tile(np.sum(D3!=0,axis=1),len(D15)); w18=np.array([U1**int(x) for x in W18]); st18=p36.stats(D18,w18,range(18),18)
 exp={k:f15[k]+L3[k] for k in ['R_phi','R2','R_J','R_full','E_a','target']}; exp['C_full']=f15['C_full']*L3['C_full']; exp['D']=f15['D']*L3['D']; exp['Z']=f15['Z']*L3['Z']
 n18={'K18_rows':K18.tolist(),'factors':['n15new','L3'],'n':18,'rank_hitting':hs,'D_direct_cartesian':int(len(D18)),'D_expected':exp['D'],'D_match':len(D18)==exp['D'],'Z':float(w18.sum()),'Z_expected':exp['Z'],'R_phi':float(st18['R_phi']),'R2':float(st18['R2']),'R_J':float(st18['R_J']),'R_full':float(st18['R_full']),'E_a':float(st18['E_a']),'target':float(st18['target']),'C_full':float(st18['C_full']),'EC':st18['EC'],'additive_expected':exp,'differences':{k:float(st18[k]-exp[k]) for k in ['R_phi','R2','R_J','R_full','E_a','target']}}
 print('N18NEW rank',hs,'D',len(D18),'Z',n18['Z'],'Rphi',n18['R_phi'],'R2',n18['R2'],'RJ',n18['R_J'],'Rfull',n18['R_full'],'Ea',n18['E_a'],'target',n18['target'],'Cfull',n18['C_full'],'diff',n18['differences'],flush=True)
 # old n18 record references (from Phase63 product validation / earlier)
 old={'Phase63_n18_n12new+n6min':0.8559356846309791,'Phase53_n18_n9bestRphi^2':0.8593655822778619,'Phase53_n18_D141+n6min':0.8661007125431222}
 # additive candidates from n15new & other factors
 def add(*fs):
  out={}; keys=['R_phi','R2','R_J','R_full','E_a','target']; 
  for k in keys: out[k]=sum(f[k] for f in fs)
  out['C_full']=math.prod(f['C_full'] for f in fs); out['D']=math.prod(f['D'] for f in fs); out['Z']=math.prod(f['Z'] for f in fs); out['n']=sum(f['n'] for f in fs)
  return out
 candidates={'n18_n15new+L3':add(f15,L3),'n21_n15new+n6min':add(f15,K6s),'n21_n15new+2L3':add(f15,L3,L3),'n24_n15new+n9bestRphi':add(f15,K9s),'n27_n15new+n12new':add(f15,K12s),'n30_n15new_sq':add(f15,f15),'n30_n12new_sq+n6min':add(K12s,K12s,K6s),'n27_n15new+n12new_alt?':add(K12s,f15),'n21_old_n12new+n9best':add(K12s,K9s),'n24_old_n12new_sq':add(K12s,K12s)}
 refs={'n18_current_best_before':0.8559356846309791,'n21_current_best':0.9887710714387667,'n24_current_best_Phase63':1.1181765605792329}
 # print candidate summaries
 for nm,c in candidates.items(): print('CAND',nm,'n',c['n'],'D',c['D'],'Rphi',c['R_phi'],'R2',c['R2'],'RJ',c['R_J'],'Rfull',c['R_full'],'Ea',c['E_a'],'target',c['target'],'Cfull',c['C_full'],flush=True)
 out={'factors':{'n15new':f15,'L3':L3,'n6_Rphi_min':K6s,'n9bestRphi':K9s,'n12new':K12s},'n18_new':n18,'old_n18_records':old,'n18_improvement_vs_phase63':old['Phase63_n18_n12new+n6min']-n18['R_phi'],'candidates':candidates,'reference_records':refs,'seconds':round(time.time()-t0,2)}
 json.dump(out,open(os.path.join(OUT,'01_n18_products.json'),'w'),indent=1); print('DONE',out['seconds'],flush=True)
if __name__=='__main__': main()
