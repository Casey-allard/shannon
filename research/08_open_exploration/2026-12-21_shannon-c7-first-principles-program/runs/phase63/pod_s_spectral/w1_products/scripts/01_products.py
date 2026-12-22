"""01_products.py -- construct/validate n12new products with L3, n6Rphimin, n9bestRphi;
factor stats, direct product D stats, additive comparisons, rank/hitting, line alternatives."""
import itertools,json,math,os,time
import numpy as np
import importlib.util
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36); U1=p36.U1
GRID={n:np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int8) for n in [3,6,9,12]}
def statsK(K):
 n=K.shape[1]; G=GRID[n]; mask=np.all((G.astype(np.int16)@K.T)%7==0,axis=1); D=G[mask]; wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); st=p36.stats(D,w,range(n),n); return D,wt,w,st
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
def hitting_stats(K):
 rank=rank_mod(K); r=K.shape[0]; co=np.array(list(itertools.product(range(7),repeat=r)),dtype=np.int8); co=co[np.any(co!=0,axis=1)]; Kv=(co.astype(np.int16)@K)%7; ok=np.any((Kv==3)|(Kv==4),axis=1); return {'rank_mod7':rank,'coeff_count':int(len(co)),'hitting_bad':int(np.sum(~ok)),'hitting_good':int(np.sum(ok))}
def main():
 t0=time.time()
 K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=int)
 K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=int)
 K9=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=int)
 K3=np.array([[1,2,3]],dtype=int)
 factors={'n12new':K12,'n6_Rphi_min':K6,'n9bestRphi':K9,'L3':K3}; fres={}
 for nm,K in factors.items():
  D,wt,w,st=statsK(K); fres[nm]={'K':K.tolist(),'D':len(D),'weight_hist':{str(int(k)):int(v) for k,v in zip(*np.unique(wt,return_counts=True))},'R_phi':st['R_phi'],'R2':st['R2'],'R_J':st['R_J'],'R_full':st['R_full'],'E_a':st['E_a'],'target':st['target'],'C_full':st['C_full'],'EC':st['EC'],'rank':rank_mod(K),'hitting':hitting_stats(K)}; print('FACTOR',nm,'D',len(D),'Rphi',st['R_phi'],'R2',st['R2'],'RJ',st['R_J'],'Rfull',st['R_full'],'Ea',st['E_a'],'target',st['target'],'Cfull',st['C_full'],flush=True)
 # alternative L lines (normalized rank1 rows in F7^3)
 lines=[]; line_hits=[]
 for L in itertools.product(range(7),repeat=3):
  if all(x==0 for x in L): continue
  first=next(x for x in L if x!=0); inv=pow(int(first),-1,7); Ln=tuple((int(x)*inv)%7 for x in L)
  if Ln in [tuple(x) for x in line_hits]: continue
  line_hits.append(Ln)
  K=np.array([Ln],dtype=int); D,wt,w,st=statsK(K); hs=hitting_stats(K)
  lines.append({'L':list(Ln),'D':len(D),'R_phi':st['R_phi'],'R2':st['R2'],'R_J':st['R_J'],'R_full':st['R_full'],'hitting_bad':hs['hitting_bad']})
 hit_lines=[x for x in lines if x['hitting_bad']==0]; print('HITTING LINES',[(x['L'],x['D'],round(x['R_phi'],12)) for x in hit_lines],flush=True)
 # build products
 products={}
 def blockdiag(mats):
  tot=sum(M.shape[1] for M in mats); totr=sum(M.shape[0] for M in mats); K=np.zeros((totr,tot),dtype=int); r=0;c=0
  for M in mats: K[r:r+M.shape[0],c:c+M.shape[1]]=M; r+=M.shape[0]; c+=M.shape[1]
  return K
 specs={'n15_n12new_plus_L3':[K12,K3],'n18_n12new_plus_n6min':[K12,K6],'n21_n12new_plus_n9bestRphi':[K12,K9]}
 prev={'n15':0.7217439711627707,'n18':0.8593655822778619,'n21':0.9989360993582488}
 for nm,mats in specs.items():
  K=blockdiag(mats); names={'n15_n12new_plus_L3':['n12new','L3'],'n18_n12new_plus_n6min':['n12new','n6_Rphi_min'],'n21_n12new_plus_n9bestRphi':['n12new','n9bestRphi']}[nm]; n=K.shape[1]; hs=hitting_stats(K)
  # direct product D rows/stats on product of factor D rows (reconstruct D sets)
  parts=[]; wprod=[]
  for f in names:
   Df=statsK(factors[f])[0]; parts.append(Df)
  # cartesian product via repeat/tile
  Dp=parts[0]; Wp=np.sum(Dp!=0,axis=1); 
  for pi,Di in enumerate(parts[1:],1):
   oldD=len(Dp); DiW=np.sum(Di!=0,axis=1)
   Dp=np.hstack([np.repeat(Dp,len(Di),axis=0),np.tile(Di,(oldD,1))]); Wp=np.repeat(Wp,len(Di))+np.tile(DiW,oldD)
  wp=np.array([U1**int(x) for x in Wp]); stp=p36.stats(Dp,wp,range(n),n)
  exp={k:sum(fres[f][k] for f in names) for k in ['R_phi','R2','R_J','R_full','E_a','target']}; exp['C_full']=math.prod(fres[f]['C_full'] for f in names); exp['D']=math.prod(fres[f]['D'] for f in names)
  products[nm]={'K_rows':K.tolist(),'factors':names,'n':n,'rank_hitting':hs,'D_direct_cartesian':int(len(Dp)),'D_expected':exp['D'],'D_match':int(len(Dp))==exp['D'],'R_phi':stp['R_phi'],'R2':stp['R2'],'R_J':stp['R_J'],'R_full':stp['R_full'],'E_a':stp['E_a'],'target':stp['target'],'C_full':stp['C_full'],'EC':stp['EC'],'additive_expected':exp,'differences':{k:stp[k]-exp[k] for k in ['R_phi','R2','R_J','R_full','E_a','target','C_full']},'previous_record':prev.get(nm.split('_')[0]),'improvement_vs_previous':(prev.get(nm.split('_')[0])-stp['R_phi'] if nm.split('_')[0] in prev else None)}
  print('PRODUCT',nm,'rank',hs['rank_mod7'],'bad',hs['hitting_bad'],'D',len(Dp),'Rphi',stp['R_phi'],'R2',stp['R2'],'RJ',stp['R_J'],'Rfull',stp['R_full'],'Ea',stp['E_a'],'target',stp['target'],'Cfull',stp['C_full'],'diff',products[nm]['differences'],'improve',products[nm]['improvement_vs_previous'],flush=True)
 # product coordinate order/invariance test on n15: permute product D rows (no 3^15 grid)
 D12f=statsK(K12)[0]; D3f=statsK(K3)[0]; Dp15=np.hstack([np.repeat(D12f,len(D3f),axis=0),np.tile(D3f,(len(D12f),1))]); W15=np.repeat(np.sum(D12f!=0,axis=1),len(D3f))+np.tile(np.sum(D3f!=0,axis=1),len(D12f)); w15=np.array([U1**int(x) for x in W15])
 base=products['n15_n12new_plus_L3']['R_phi']; ord_tests=[]
 # block-order/interleaving permutations that preserve within-block coordinate order (A=0..11, B=12..14)
 rng=np.random.default_rng(20261263); orders=[list(range(15)),list(range(12,15))+list(range(12)),[0,12,1,13,2,14,3,4,5,6,7,8,9,10,11]]
 for _ in range(5):
  A=list(range(12)); B=[12,13,14]; o=[]; ia=ib=0
  while ia<len(A) or ib<len(B):
   if ia>=len(A): o.append(B[ib]); ib+=1
   elif ib>=len(B): o.append(A[ia]); ia+=1
   elif rng.random()<0.5: o.append(A[ia]); ia+=1
   else: o.append(B[ib]); ib+=1
  orders.append(o)
 for o in orders:
  st=p36.stats(Dp15[:,o],w15,range(15),15); ord_tests.append({'order':o,'R_phi':st['R_phi'],'diff_from_base':st['R_phi']-base})
 print('ORDER TESTS n15 (block-preserving) maxdiff',max(abs(x['diff_from_base']) for x in ord_tests),flush=True)
 # additive alternatives table (sum of factor Rphi values)
 r12=fres['n12new']['R_phi']; r6=fres['n6_Rphi_min']['R_phi']; r9=fres['n9bestRphi']['R_phi']; r3=fres['L3']['R_phi']
 combo_summary={'n15_n12new+L3':[r12,r3,r12+r3],'n15_n12new+2L3':[r12,2*r3,r12+2*r3],'n15_n9bestRphi+n6min':[r9,r6,r9+r6],'n18_n12new+n6min':[r12,r6,r12+r6],'n18_n12new+2L3':[r12,2*r3,r12+2*r3],'n18_n9bestRphi_sq':[r9,r9,2*r9],'n21_n12new+n9bestRphi':[r12,r9,r12+r9],'n21_n12new+n6min+L3':[r12,r6,r3,r12+r6+r3],'n21_n12new+3L3':[r12,3*r3,r12+3*r3],'n21_n9bestRphi_sq+L3':[r9,r9,r3,2*r9+r3]}
 print('COMBO SUMMARY',combo_summary,flush=True)
 # alternative n6/n9 factors summary
 alts={'n6_Rphi_min':fres['n6_Rphi_min']['R_phi'],'Kstar':None,'n9bestRphi':fres['n9bestRphi']['R_phi'],'n9_C0':None,'n9_C4bestgap':None}
 # optional known n6/n9 stats from other bases quick
 for nm,K in [('n6_Kstar',np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]],dtype=int)),('n9_C0',np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=int)),('n9_C4bestgap',np.array([[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]],dtype=int))]:
  D,wt,w,st=statsK(K); alts[nm]={'D':len(D),'R_phi':st['R_phi'],'R2':st['R2']}
 out={'factors':fres,'lines':lines,'hitting_lines':hit_lines,'products':products,'order_tests_n15_block_preserving':ord_tests,'combination_summaries':combo_summary,'alternative_factors':alts,'previous_records':prev,'seconds':round(time.time()-t0,2)}
 json.dump(out,open(os.path.join(OUT,'01_products.json'),'w'),indent=1); print('DONE',out['seconds'],flush=True)
if __name__=='__main__': main()
