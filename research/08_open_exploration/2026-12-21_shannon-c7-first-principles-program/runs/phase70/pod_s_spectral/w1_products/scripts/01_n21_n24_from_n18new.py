"""01_n21_n24_from_n18new.py -- independently construct/verify n21,n24 from n18new D2069; additive tables."""
import itertools,json,math,os,time,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
sp=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(sp); sp.loader.exec_module(p36); U1=p36.U1
GRID={n:np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int8) for n in [3,6,9,12]}
def buildD18(K18):
 K=np.array(K18,dtype=int)%7; D9=GRID[9]; P6=(7**np.arange(6,dtype=np.int32)); synL=(D9.astype(np.int16)@K[:,:9].T)%7; synR=(D9.astype(np.int16)@K[:,9:].T)%7; cL=(synL.astype(np.int32)*P6).sum(axis=1); cR=(((-synR)%7).astype(np.int32)*P6).sum(axis=1); oL=np.argsort(cL,kind='stable'); oR=np.argsort(cR,kind='stable'); cl=cL[oL]; cr=cR[oR]; i=j=0; parts=[]; W9=np.sum(D9!=0,axis=1)
 while i<len(cl) and j<len(cr):
  if cl[i]<cr[j]: i+=1; continue
  if cl[i]>cr[j]: j+=1; continue
  v=cl[i]; ii=i
  while i<len(cl) and cl[i]==v: i+=1
  jj=j
  while j<len(cr) and cr[j]==v: j+=1
  iL=oL[ii:i]; iR=oR[jj:j]; A=D9[iL];B=D9[iR]; nb=len(B); parts.append((np.hstack([np.repeat(A,nb,axis=0),np.tile(B,(len(A),1))]),np.repeat(W9[iL],nb)+np.tile(W9[iR],len(A))))
 if not parts: return np.zeros((0,18),dtype=np.int8),np.zeros(0,dtype=int)
 return np.vstack([p[0] for p in parts]),np.concatenate([p[1] for p in parts])
def statsK(K):
 K=np.array(K,dtype=int)%7; n=K.shape[1]; G=GRID[n]; mask=np.all((G.astype(np.int16)@K.T)%7==0,axis=1); D=G[mask]; wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); st=p36.stats(D,w,range(n),n)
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
def hit_flags(K):
 r=K.shape[0]; co=np.array(list(itertools.product(range(7),repeat=r)),dtype=np.int8); Kv=(co.astype(np.int16)@K)%7; return np.any((Kv==3)|(Kv==4),axis=1)
def product_hitting(Ks,flags=None):
 if flags is None: flags=[hit_flags(K) for K in Ks]
 arr=flags[0][:,None] | flags[1][None,:]
 for f in flags[2:]: arr=arr[:,:,None] | f[None,None,:]
 total=int(arr.size); good=int(np.sum(arr)); bad=total-good
 return {'rank':int(sum(K.shape[0] for K in Ks)),'total_coeff_tuples':total,'nonzero_coeffs':total-1,'good_all':good,'bad_all_incl_zero':bad,'bad_nonzero':bad-1,'all_nonzero_hit':bool(bad-1==0)}
def main():
 t0=time.time()
 K18=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=int)
 K3=np.array([[1,2,3]],dtype=int); K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=int); K9=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=int); K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=int)
 D18,wt18=buildD18(K18); w18=np.array([U1**int(x) for x in wt18]); st18=p36.stats(D18,w18,range(18),18)
 f18={'K':K18.tolist(),'n':18,'rank':6,'D':int(len(D18)),'Z':float(w18.sum()),'R_phi':float(st18['R_phi']),'R2':float(st18['R2']),'R_J':float(st18['R_J']),'R_full':float(st18['R_full']),'E_a':float(st18['E_a']),'target':float(st18['target']),'C_full':float(st18['C_full']),'EC':st18['EC']}
 flag18=hit_flags(K18); print('FACTOR n18new',f18['n'],f18['rank'],'D',f18['D'],'Z',f18['Z'],'Rphi',f18['R_phi'],'R2',f18['R2'],'RJ',f18['R_J'],'Rfull',f18['R_full'],'Ea',f18['E_a'],'target',f18['target'],'Cfull',f18['C_full'],'hitgood',int(np.sum(flag18)),'total',len(flag18),flush=True)
 L3=statsK(K3); K6s=statsK(K6); K9s=statsK(K9); K12s=statsK(K12)
 for nm,f in [('K6min',K6s),('n9C1',K9s),('L3',L3),('n12new',K12s)]: print('FACTOR',nm,'n',f['n'],'rank',f['rank'],'D',f['D'],'Z',f['Z'],'Rphi',f['R_phi'],'R2',f['R2'],'target',f['target'],flush=True)
 def build_product(name,Kother,othername,otherf):
  K=blockdiag([K18,Kother]); hs=product_hitting([K18,Kother],[flag18,hit_flags(Kother)])
  G=GRID[Kother.shape[1]]; Dor=G[np.all((G.astype(np.int16)@Kother.T)%7==0,axis=1)]; Dp=np.hstack([np.repeat(D18,len(Dor),axis=0),np.tile(Dor,(len(D18),1))]); Wp=np.repeat(wt18,len(Dor))+np.tile(np.sum(Dor!=0,axis=1),len(D18)); wp=np.array([U1**int(x) for x in Wp]); n=K.shape[1]; st=p36.stats(Dp,wp,range(n),n)
  exp={k:f18[k]+otherf[k] for k in ['R_phi','R2','R_J','R_full','E_a','target']}; exp['C_full']=f18['C_full']*otherf['C_full']; exp['D']=f18['D']*otherf['D']; exp['Z']=f18['Z']*otherf['Z']
  rec={'name':name,'K_rows':K.tolist(),'factors':['n18newD2069',othername],'n':n,'rank_hitting':hs,'D_direct_cartesian':int(len(Dp)),'D_expected':exp['D'],'D_match':int(len(Dp))==exp['D'],'Z':float(wp.sum()),'Z_expected':exp['Z'],'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E_a':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'EC':st['EC'],'additive_expected':exp,'differences':{k:float(st[k]-exp[k]) for k in ['R_phi','R2','R_J','R_full','E_a','target']}}
  print('PRODUCT',name,'rank',hs['rank'],'bad',hs['bad_nonzero'],'D',len(Dp),'Z',rec['Z'],'Rphi',rec['R_phi'],'R2',rec['R2'],'RJ',rec['R_J'],'Rfull',rec['R_full'],'Ea',rec['E_a'],'target',rec['target'],'Cfull',rec['C_full'],'diff',rec['differences'],flush=True); return rec
 n21=build_product('n21_n18new+K6? no L3',K3,'L3',L3) if False else build_product('n21_n18new+L3',K3,'L3',L3)
 n24=build_product('n24_n18new+K6min',K6,'K6min',K6s)
 def add(*fs):
  out={}; keys=['R_phi','R2','R_J','R_full','E_a','target']
  for k in keys: out[k]=sum(f[k] for f in fs)
  out['C_full']=math.prod(f['C_full'] for f in fs); out['D']=math.prod(f['D'] for f in fs); out['Z']=math.prod(f['Z'] for f in fs); out['n']=sum(f['n'] for f in fs); return out
 cands={'n21_n18newD2069+L3':add(f18,L3),'n24_n18newD2069+K6min':add(f18,K6s),'n27_n18newD2069+n9C1':add(f18,K9s),'n30_n18newD2069+n12new':add(f18,K12s),'n30_n18newD2069+2K6min':add(f18,K6s,K6s),'n21_n18newD2069+2L3':add(f18,L3,L3),'n24_n15finalD563+n9C1_prev_record':add({'n':15,'D':563,'Z':4.349988393135243,'R_phi':0.6874849560509868,'R2':0.425035448063415,'R_J':0.30796384157477,'R_full':-0.27497497505775,'E_a':5.228641366336081,'target':3.078951379573974,'C_full':0.0605687373390242},K9s),'n21_n15finalD563+K6min_prev_record':add({'n':15,'D':563,'Z':4.349988393135243,'R_phi':0.6874849560509868,'R2':0.425035448063415,'R_J':0.30796384157477,'R_full':-0.27497497505775,'E_a':5.228641366336081,'target':3.078951379573974,'C_full':0.0605687373390242},K6s),'n27_current_best_n15final+n12new':add({'n':15,'D':563,'Z':4.349988393135243,'R_phi':0.6874849560509868,'R2':0.425035448063415,'R_J':0.30796384157477,'R_full':-0.27497497505775,'E_a':5.228641366336081,'target':3.078951379573974,'C_full':0.0605687373390242},K12s),'n30_current_best_n15final_sq':add({'n':15,'D':563,'Z':4.349988393135243,'R_phi':0.6874849560509868,'R2':0.425035448063415,'R_J':0.30796384157477,'R_full':-0.27497497505775,'E_a':5.228641366336081,'target':3.078951379573974,'C_full':0.0605687373390242},{'n':15,'D':563,'Z':4.349988393135243,'R_phi':0.6874849560509868,'R2':0.425035448063415,'R_J':0.30796384157477,'R_full':-0.27497497505775,'E_a':5.228641366336081,'target':3.078951379573974,'C_full':0.0605687373390242})}
 refs={'n21_current_best':0.9843323603923553,'n24_current_best':1.1171677472001136,'n27_current_best':1.246573236340605,'n30_current_best':1.3749699121019772}
 lines=[]
 for L in [(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]:
  f=statsK(np.array([L],dtype=int)); lines.append({'L':L,'D':f['D'],'R_phi':f['R_phi'],'rank':f['rank'],'Z':f['Z']})
 out={'factors':{'n18newD2069':f18,'L3':L3,'K6min':K6s,'n9C1':K9s,'n12new':K12s},'n21_new':n21,'n24_new':n24,'additive_candidates':cands,'reference_records':refs,'all8_hitting_lines':lines,'seconds':round(time.time()-t0,2)}
 json.dump(out,open(os.path.join(OUT,'01_n21_n24_from_n18new.json'),'w'),indent=1); print('DONE',out['seconds'],flush=True)
if __name__=='__main__': main()
