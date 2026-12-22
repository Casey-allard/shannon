"""02_verify_witness.py -- direct verification of best n12 shear witness (K9 bestgap, s=[4,2,2])."""
import importlib.util,itertools,json,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36); U1=p36.U1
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
def main():
 t0=time.time(); K9=np.array([[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]],dtype=int); s=[4,2,2]; L=np.array([1,2,3],dtype=int)
 # verify K9 hitting all342 nonzero
 co=np.array(list(itertools.product(range(7),repeat=3)),dtype=np.int8); K9v=(co.astype(np.int16)@K9)%7; z9=np.all(K9v==0,axis=1); bad9=int(np.sum((~z9)&(~np.any((K9v==3)|(K9v==4),axis=1))))
 # construct K12 rows v_i | phi_i=(s_i,0,0), row4=0|L
 K12=np.zeros((4,12),dtype=int); K12[:3,:9]=K9; K12[0,9]=s[0]; K12[1,9]=s[1]; K12[2,9]=s[2]; K12[3,9:12]=L
 co4=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int8); K12v=(co4.astype(np.int16)@K12)%7; z=np.all(K12v==0,axis=1); bad=int(np.sum((~z)&(~np.any((K12v==3)|(K12v==4),axis=1))))
 # direct enumerate D12={d in {0,±1}^12: K12 d=0}
 D12all=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); mask=np.all((D12all.astype(np.int16)@K12.T)%7==0,axis=1); D=D12all[mask]; wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); st=p36.stats(D,w,range(12),12)
 print('bad9',bad9,'bad12',bad,'rank',rank_mod(K12),'D',len(D),'Z',w.sum()); print('STATS', {k:st[k] for k in ['R2','R_phi','R_J','R_full','E_a','target','C_full']},'EC',st['EC'],flush=True)
 # cross-check scan row
 scan=json.load(open(os.path.join(OUT,'01_n12_shear_scan.json')))['scans']['n9bestgap']; row=[r for r in scan['rows'] if r['s']==s][0]; print('SCANROW',row,flush=True)
 out={'K9_bestgap':K9.tolist(),'K9_hitting_bad_342':bad9,'s':s,'phi_columns':[[s[0],0,0],[s[1],0,0],[s[2],0,0]],'K12':K12.tolist(),'rank_mod7':rank_mod(K12),'hitting_size':len(co4),'hitting_nonzero':int(np.sum(~z)),'hitting_bad':bad,'D_size':int(len(D)),'Z':float(w.sum()),'weight_hist':{str(int(k)):int(v) for k,v in zip(*np.unique(wt,return_counts=True))},'stats':st,'scan_row':row,'independent_enumeration_D12_3^12':True,'seconds':round(time.time()-t0,2)}
 json.dump(out,open(os.path.join(OUT,'02_verify_witness.json'),'w'),indent=1); print('wrote')
if __name__=='__main__': main()
