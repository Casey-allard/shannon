#!/usr/bin/env python3
import os,sys,json,time
from decimal import Decimal
CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
import numpy as np
nm=sys.argv[1]; prec=int(sys.argv[2]); D=np.load(MY+'/outputs/_exact94_'+nm+'.npy'); t=time.time(); ds=A.trie_decimal(D,prec=prec,want_levels=True)
def rec(v):
 if isinstance(v,Decimal): return str(v)
 if isinstance(v,dict): return {k:rec(x) for k,x in v.items()}
 if isinstance(v,list): return [rec(x) for x in v]
 return v
out=rec(ds); out['seconds']=time.time()-t; json.dump(out,open(MY+'/outputs/_exact94_'+nm+'_dec.json','w'),indent=2); print(nm,'prec',prec,'sec',round(time.time()-t,2),'Rphi',str(ds['R_phi'])[:90],flush=True)
