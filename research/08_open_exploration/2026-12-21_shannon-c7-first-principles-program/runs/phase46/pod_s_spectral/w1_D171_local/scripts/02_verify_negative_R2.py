"""02_verify_negative_R2.py -- direct full verification of coordinate-swap [6,11] and
single-entry edit [3,7]=5 negative-R2 witnesses from D171 record."""
import importlib.util,itertools,json,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36); U1=p36.U1
K0=np.array([[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]],dtype=int)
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
def check(K,name):
 co=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int8); Kv=(co.astype(np.int16)@K)%7; zero=np.all(Kv==0,axis=1); bad=int(np.sum((~zero)&(~np.any((Kv==3)|(Kv==4),axis=1))))
 Dall=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); mask=np.all((Dall.astype(np.int16)@K.T)%7==0,axis=1); D=Dall[mask]; wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); st=p36.stats(D,w,range(12),12)
 print(name,'rank',rank_mod(K),'bad',bad,'D',len(D),'Z',w.sum(),'R2',st['R2'],'Rphi',st['R_phi'],'RJ',st['R_J'],'Rfull',st['R_full'],'Ea',st['E_a'],'target',st['target'],'Cfull',st['C_full'],'EC',st['EC'],flush=True)
 return {'name':name,'K':K.tolist(),'rank':rank_mod(K),'hitting_nonzero':int(np.sum(~zero)),'hitting_bad':bad,'D_size':int(len(D)),'Z':float(w.sum()),'weight_hist':{str(int(k)):int(v) for k,v in zip(*np.unique(wt,return_counts=True))},'stats':st,'direct_D_enumeration_3^12':True}
def main():
 t0=time.time(); out={}
 Ksw=K0.copy(); Ksw[:,[6,11]]=Ksw[:,[11,6]]; out['swap_6_11']=check(Ksw,'swap6_11')
 Ked=K0.copy(); Ked[3,7]=5; out['edit_r3_c7_to5']=check(Ked,'edit_r3_c7_to5')
 out['record_K0']=K0.tolist(); out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'02_verify_negative_R2.json'),'w'),indent=1); print('wrote')
if __name__=='__main__': main()
