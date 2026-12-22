"""01_n21_n24_products.py -- independently construct/verify n21,n24 from n15new D451; additive table."""
import itertools,json,math,os,time,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
sp=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(sp); sp.loader.exec_module(p36); U1=p36.U1
spec=importlib.util.spec_from_file_location('n15',os.path.join(HERE,'n15_lib.py')); n15=importlib.util.module_from_spec(spec); spec.loader.exec_module(n15)
GRID={n:np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int8) for n in [3,6,9,12]}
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
def factor_hit_arrays(K):
 r=K.shape[0]; co=np.array(list(itertools.product(range(7),repeat=r)),dtype=np.int8); Kv=(co.astype(np.int16)@K)%7; hit=np.any((Kv==3)|(Kv==4),axis=1); return co,hit
def product_hitting(Ks):
 # exact hit badges for all nonzero coefficient tuples via factor hit flags outer AND
 flags=[factor_hit_arrays(K)[1] for K in Ks]; total_bad_all=int(np.prod([len(f) for f in flags])); bad=0; good=0; total=0
 # iterate product counts without materializing huge array if needed
 # build boolean outer recursively via numpy for small products (<=6M)
 arr=flags[0][:,None] | flags[1][None,:]
 for f in flags[2:]: arr=arr[:,:,None] | f[None,None,:]
 good=int(np.sum(arr)); total=int(arr.size); bad=total-good
 # zero coefficient is always bad (all-zero codeword); nonzero bad = bad-1 (assuming exactly one all-zero coeff tuple)
 return {'rank':int(sum(np.array(K).shape[0] for K in Ks)),'total_coeff_tuples':total,'nonzero_coeffs':total-1,'good_all':good,'bad_all_incl_zero':bad,'bad_nonzero':bad-1,'all_nonzero_hit':bool(bad-1==0)}
def main():
 t0=time.time(); K15=np.array([[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]],dtype=int)
 K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=int); K9=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=int); K3=np.array([[1,2,3]],dtype=int); K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=int)
 D15,wt15=n15.buildD(K15); w15=np.array([U1**int(x) for x in wt15]); st15=p36.stats(D15,w15,range(15),15); f15={'K':K15.tolist(),'n':15,'rank':5,'D':int(len(D15)),'Z':float(w15.sum()),'R_phi':float(st15['R_phi']),'R2':float(st15['R2']),'R_J':float(st15['R_J']),'R_full':float(st15['R_full']),'E_a':float(st15['E_a']),'target':float(st15['target']),'C_full':float(st15['C_full']),'EC':st15['EC']}
 L3=statsK(K3); K6s=statsK(K6); K9s=statsK(K9); K12s=statsK(K12)
 for nm,f in [('n15finalD563',f15),('K6min',K6s),('n9C1',K9s),('L3',L3),('n12new',K12s)]: print('FACTOR',nm,'n',f['n'],'rank',f['rank'],'D',f['D'],'Z',f['Z'],'Rphi',f['R_phi'],'R2',f['R2'],'target',f['target'],flush=True)
 def build_product(name,K15,Kother,othername):
  K=blockdiag([K15,Kother]); hs=product_hitting([K15,Kother]); D15f=D15; Dother=statsK(Kother); # need D rows for other
  G=GRID[Kother.shape[1]]; Dother_rows=G[np.all((G.astype(np.int16)@Kother.T)%7==0,axis=1)]; wother_rows=np.array([U1**int(x) for x in np.sum(Dother_rows!=0,axis=1)])
  Dp=np.hstack([np.repeat(D15f,len(Dother_rows),axis=0),np.tile(Dother_rows,(len(D15f),1))]); Wp=np.repeat(wt15,len(Dother_rows))+np.tile(np.sum(Dother_rows!=0,axis=1),len(D15f)); wp=np.array([U1**int(x) for x in Wp]); n=K.shape[1]; st=p36.stats(Dp,wp,range(n),n)
  exp={k:f15[k]+Dother[k] for k in ['R_phi','R2','R_J','R_full','E_a','target']}; exp['C_full']=f15['C_full']*Dother['C_full']; exp['D']=f15['D']*Dother['D']; exp['Z']=f15['Z']*Dother['Z']; exp['n']=f15['n']+Dother['n']
  rec={'name':name,'K_rows':K.tolist(),'factors':['n15finalD563',othername],'n':n,'rank_hitting':hs,'D_direct_cartesian':int(len(Dp)),'D_expected':exp['D'],'D_match':int(len(Dp))==exp['D'],'Z':float(wp.sum()),'Z_expected':exp['Z'],'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E_a':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'EC':st['EC'],'additive_expected':exp,'differences':{k:float(st[k]-exp[k]) for k in ['R_phi','R2','R_J','R_full','E_a','target']}}
  print('PRODUCT',name,'rank',hs['rank'],'bad',hs['bad_nonzero'],'D',len(Dp),'Z',rec['Z'],'Rphi',rec['R_phi'],'R2',rec['R2'],'RJ',rec['R_J'],'Rfull',rec['R_full'],'Ea',rec['E_a'],'target',rec['target'],'Cfull',rec['C_full'],'diff',rec['differences'],flush=True)
  return rec
 n21=build_product('n21_n15finalD563+K6min',K15,K6,'K6min'); n24=build_product('n24_n15finalD563+n9C1',K15,K9,'n9C1')
 # n18 propagation also independently build for additive record check
 n18=build_product('n18_n15finalD563+L3',K15,K3,'L3')
 # additive candidates table
 def add(*fs):
  out={}; keys=['R_phi','R2','R_J','R_full','E_a','target']
  for k in keys: out[k]=sum(f[k] for f in fs)
  out['C_full']=math.prod(f['C_full'] for f in fs); out['D']=math.prod(f['D'] for f in fs); out['Z']=math.prod(f['Z'] for f in fs); out['n']=sum(f['n'] for f in fs); return out
 cands={'n18_n15finalD563+L3':add(f15,L3),'n21_n15finalD563+K6min':add(f15,K6s),'n21_n15finalD563+2L3':add(f15,L3,L3),'n24_n15finalD563+n9C1':add(f15,K9s),'n27_n15finalD563+n12new':add(f15,K12s),'n30_n15finalD563_sq':add(f15,f15),'n30_n12new_sq+K6min':add(K12s,K12s,K6s),'n21_current_n12new+n9':add(K12s,K9s),'n24_current_n12new_sq':add(K12s,K12s),'n27_old_n15old+n12new?':None}
 cands={k:v for k,v in cands.items() if v is not None}
 refs={'n18_before':0.852497934170271,'n21_current_best':0.9887710714387665,'n24_current_best_Phase63':1.1181765605792329,'n27_previous_phase66_n15old+n12new':1.2610344531933033,'n30_previous_phase66_n15old_sq':1.4038923458073738}
 # all8 hitting lines Rphi check
 line_vals=[]
 for L in [(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]:
  f=statsK(np.array([L],dtype=int)); line_vals.append({'L':L,'D':f['D'],'R_phi':f['R_phi'],'rank':f['rank'],'Z':f['Z']})
 out={'factors':{'n15finalD563':f15,'K6min':K6s,'n9C1':K9s,'L3':L3,'n12new':K12s},'n18_propagation':n18,'n21_new':n21,'n24_new':n24,'additive_candidates':cands,'reference_records':refs,'all8_hitting_lines':line_vals,'seconds':round(time.time()-t0,2)}
 json.dump(out,open(os.path.join(OUT,'02_final_n15D563_products.json'),'w'),indent=1); print('DONE',out['seconds'],flush=True)
if __name__=='__main__': main()
