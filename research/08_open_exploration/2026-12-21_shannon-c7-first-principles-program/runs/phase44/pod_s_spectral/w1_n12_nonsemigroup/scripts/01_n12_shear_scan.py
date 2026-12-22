"""01_n12_shear_scan.py -- all343 rank-1 shear extensions K12=(v_i|phi_i)+row(0|L)
for K9 bases; D12 depends only s_i=phi_i.v; evaluate D-trie R2/Rphi/RJ/Rfull.
Also validates n12 K*⊕K* order-min and tensor-factorization stub."""
import importlib.util,itertools,json,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36)
U1=p36.U1; P=7
K9bases={
 'n9bestR2':np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=int),
 'n9bestRphi':np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=int),
 'n9orbit6split':np.array([[1,1,2,4,6,4,0,0,0],[5,3,2,1,5,6,0,0,0],[0,0,0,0,0,0,1,2,3]],dtype=int),
 'n9orbit5split':np.array([[0,2,3,1,1,0,0,0,0],[1,5,3,2,0,2,0,0,0],[0,0,0,0,0,0,1,2,3]],dtype=int),
 'n9bestgap':np.array([[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]],dtype=int),
}
D9=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int8); WT9=np.sum(D9!=0,axis=1); WD9=np.array([U1**int(w) for w in WT9]); V=np.array([1,1,6],dtype=int); wtV=3
def scan_K9(K9):
 syn=(D9.astype(np.int16)@K9.T)%7; by={}
 for idx,row in enumerate(syn): by.setdefault(tuple(int(x) for x in row),[]).append(idx)
 idx0=np.array(by.get((0,0,0),[]),dtype=int)
 rows=[]; best={k:(9,None,None) for k in ['R2','R_phi','R_J','R_full']}; t0=time.time(); Dsizes=[]
 for s in itertools.product(range(7),repeat=3):
  # D12: (delta9, 0), (delta9, v) for syn=-s, (delta9,-v) for syn=s
  d0=idx0; dneg=np.array(by.get(tuple((-x)%7 for x in s),[]),dtype=int); dpos=np.array(by.get(s,[]),dtype=int)
  ds=np.vstack([np.hstack([D9[d0],np.zeros((len(d0),3),dtype=np.int8)]),np.hstack([D9[dneg],np.tile(V,(len(dneg),1)).astype(np.int8)]),np.hstack([D9[dpos],np.tile((-V)%7,(len(dpos),1)).astype(np.int8)])])
  wt=np.sum(ds!=0,axis=1); w=np.array([U1**int(x) for x in wt]); st=p36.stats(ds,w,range(12),12); Dsizes.append(len(ds))
  row={'s':list(s),'D':len(ds),'R2':st['R2'],'R_phi':st['R_phi'],'R_J':st['R_J'],'R_full':st['R_full'],'E_a':st['E_a'],'C_full':st['C_full'],'target':st['target']}
  rows.append(row)
  for k in best:
   if st[k]<best[k][0]: best[k]=(st[k],list(s),st)
 return rows,best,Dsizes,round(time.time()-t0,2)
def main():
 t0=time.time(); out={'H_minus_L12':8*np.log(7)-12*np.log(p36.TH),'validation':{},'scans':{}}
 # validate n12 K*⊕K* order-min
 kstar=np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]],dtype=int); D6=p36.getD(kstar); D12=p36.cart([D6,D6]); w=np.array([U1**int(np.sum(d!=0)) for d in D12]); order=[6,9,7,0,8,3,4,5,2,11,10,1]
 st_order=p36.stats(D12,w,order,12); st_block=p36.stats(D12,w,range(12),12)
 out['validation']['Kstar_plus_Kstar']={'D':len(D12),'order':order,'stats_order':st_order,'stats_block':st_block}
 print('VALID order R2',st_order['R2'],'Rphi',st_order['R_phi'],'block R2',st_block['R2'],flush=True)
 # tensor factorization stub: all 6+6 coordinate partitions of 12 for K12=Kstar⊕Kstar
 K12=np.zeros((4,12),dtype=int); K12[0:2,0:6]=kstar; K12[2:4,6:12]=kstar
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
   if r==rows: break
  return r
 def support_dim(K,mask):
  # dim of K vectors zero outside mask
  cols=list(mask); M=K[:,cols]; return rank_mod(K)-rank_mod(K[:, [c for c in range(12) if c not in mask]]) if False else None
 # K∩ supported in A: kernel of K restricted to B? vectors in rowspace K zero on B: rowspace(K) ∩ {v:v_B=0}; dim = dim rowspace K - rank(K[:,B])? projection onto B rank; kernel dim=dim(K)-rank(K[:,B])
 def fact_dims(K,mask):
  B=[c for c in range(12) if c not in mask]; d=rank_mod(K); return d-rank_mod(K[:,B]), d-rank_mod(K[:,A_mask]) if False else None
 A_mask=set()
 parts=[]
 for A in itertools.combinations(range(12),6):
  if 0 not in A: continue
  Aset=set(A); Bset=set(range(12))-Aset
  KA=rank_mod(K12)-rank_mod(K12[:,[c for c in range(12) if c not in Aset]])
  KB=rank_mod(K12)-rank_mod(K12[:,[c for c in range(12) if c not in Bset]])
  if KA+KB==rank_mod(K12): parts.append(list(A))
 out['validation']['tensor_factorization_Kstar_plus_Kstar']={'K_rank':rank_mod(K12),'partitions_6plus6_with_K_direct_sum':parts,'original_block_partition':list(range(6)),'count':len(parts),'note':'Uniform on Kperp factorizes across A|B iff K=(K∩F7^A)⊕(K∩F7^B); criterion dim sum=rankK4. Original block partition factors trivially (K12=K*⊕K*); additional symmetric partitions listed. Evaluation-order permutation does not alter labeled-coordinate product factorization; if partition is taken in ordered positions, mapped partition is in list.'}
 print('factor partitions',len(parts),parts[:5],flush=True)
 # scan all K9 bases
 for name,K9 in K9bases.items():
  rows,best,Dsizes,sec=scan_K9(K9); out['scans'][name]={'best':{k:{'value':float(best[k][0]),'s':best[k][1],'R2':best[k][2]['R2'],'R_phi':best[k][2]['R_phi'],'R_J':best[k][2]['R_J'],'R_full':best[k][2]['R_full'],'D':len([1 for _ in []]) if False else None} for k in best},'seconds':sec,'D_min':int(min(Dsizes)),'D_max':int(max(Dsizes)),'rows':rows}
  b=out['scans'][name]['best']; print('SCAN',name,'sec',sec,'D',min(Dsizes),max(Dsizes),'minR2',b['R2']['value'],'s',b['R2']['s'],'minRphi',b['R_phi']['value'],'s',b['R_phi']['s'],'minRJ',b['R_J']['value'],flush=True)
  json.dump(out,open(os.path.join(OUT,'01_n12_shear_scan.json'),'w'),indent=1)
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'01_n12_shear_scan.json'),'w'),indent=1); print('wrote',out['seconds'])
if __name__=='__main__': main()
