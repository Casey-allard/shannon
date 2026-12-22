import importlib.util,os,numpy as np,math
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
spec=importlib.util.spec_from_file_location('n21lib',os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py'));lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
K=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
D,wt=lib.buildD(K);U=lib.U1;w=U**wt.astype(float);out=os.path.join(HERE,'outputs','n21_D_p.txt')
with open(out,'w') as f:
 f.write(f'{len(D)} {D.shape[1]}\n')
 for r in range(len(D)):
  f.write(' '.join(str(int(D[r,c])) for c in range(D.shape[1]))+' '+repr(float(w[r]))+'\n')
print('wrote',out,len(D),D.shape[1],flush=True)
