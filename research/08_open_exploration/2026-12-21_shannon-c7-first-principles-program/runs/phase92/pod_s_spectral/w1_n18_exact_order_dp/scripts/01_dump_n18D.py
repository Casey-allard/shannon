import json,os,time,importlib.util,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n18_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
K=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=int)
D,wt=lib.buildD(K); w=np.array([lib.U1**int(x) for x in wt]); Z=float(w.sum()); p=w/Z
# map D symbols 0,1,6 -> 0,1,2 (three symbols)
mp={0:0,1:1,6:2}; dig=np.vectorize(mp.get)(D).astype(int)
with open(os.path.join(OUT,'n18_D_p.txt'),'w') as f:
 f.write(f'{len(D)} 18\n')
 for r in range(len(D)):
  f.write(' '.join(str(dig[r,c]) for c in range(18))+' '+repr(float(p[r]))+'\n')
print('wrote',len(D),'Z',Z,'weights sum',p.sum(),'dig hist',np.bincount(dig.ravel()),flush=True)
