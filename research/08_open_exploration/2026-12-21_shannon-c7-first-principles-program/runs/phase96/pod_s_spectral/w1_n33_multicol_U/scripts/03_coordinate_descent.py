"""03_coordinate_descent.py -- exact best single-column-vector coordinate descent for U4x21 using full n12 spectrum (vectorized chunked)."""
import itertools,json,os,time,importlib.util,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
spec=json.load(open(os.path.join(root,'phase95/pod_s_spectral/w2_n12_coset_spectrum/outputs/01_n12_coset_spectrum.json'))); R12=np.array([z['Rphi_coset'] for z in spec['spectrum']],dtype=float)
d91=json.load(open(os.path.join(root,'phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json'))); K21=np.array(d91['n21_current_D7721']['K_rows'],dtype=np.int64)
sp=importlib.util.spec_from_file_location('n21','n21_lib.py'); n21=importlib.util.module_from_spec(sp); sp.loader.exec_module(n21)
D21,wt21=n21.buildD(K21); D21=np.asarray(D21,dtype=np.int64); U1=1/(2*math.cos(math.pi/7)); w21=np.array([U1**int(x) for x in wt21]); p21=w21/float(w21.sum()); R21base=0.9468978101681351
allv=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64)
def enc4(V):
 V=np.mod(V,7).astype(np.int64); return V[:,0]+7*V[:,1]+49*V[:,2]+343*V[:,3]
def avg_U(U):
 T=(-(D21@np.asarray(U,dtype=np.int64).T))%7; return float(p21@R12[enc4(T)])
U=np.zeros((4,21),dtype=np.int64); U[:,10]=[0,0,0,2]; cur=avg_U(U); print('START',cur,'Rphi',R21base+cur,flush=True); t0=time.time(); hist=[]; CH=200
for sweep in range(1,6):
 improved=False
 for j in range(21):
  ts=time.time(); T=(-(D21@U.T))%7; base=(T + np.outer(D21[:,j],U[:,j]))%7; y=D21[:,j]; m0=y==0; m1=y==1; m6=y==6
  fixed=float(p21[m0]@R12[enc4(base[m0])]) if m0.any() else 0.0
  b1=base[m1]; p1=p21[m1]; b6=base[m6]; p6=p21[m6]
  # also negative sign: target for y=1 -> base - v; y=6 -> base + v
  best=(cur,None)
  for st in range(0,len(allv),CH):
   V=allv[st:st+CH]; nv=len(V)
   # build target codes arrays
   if len(b1):
    target=(b1[None,:,:]-V[:,None,:])%7; codes=enc4(target.reshape(-1,4)).reshape(nv,len(b1)); vals=float(fixed)+ (p1[None,:]*R12[codes]).sum(axis=1)
   else: vals=np.full(nv,fixed)
   if len(b6):
    target=(b6[None,:,:]+V[:,None,:])%7; codes=enc4(target.reshape(-1,4)).reshape(nv,len(b6)); vals=vals+(p6[None,:]*R12[codes]).sum(axis=1)
   k=int(np.argmin(vals))
   if float(vals[k])<best[0]-1e-14: best=(float(vals[k]),V[k].copy())
  if best[1] is not None:
   U[:,j]=best[1]; cur=best[0]; improved=True; hist.append({'sweep':sweep,'col':j,'new_avg':cur,'new_Rphi':R21base+cur,'U':U.tolist(),'seconds':round(time.time()-t0,2)}); print('SWEEP',sweep,'col',j,'improved avg',cur,'Rphi',R21base+cur,'Ucol',best[1].tolist(),'sec',round(time.time()-t0,1),flush=True); json.dump({'current_avg':cur,'current_Rphi':R21base+cur,'U':U.tolist(),'history':hist,'seconds':round(time.time()-t0,2)},open(os.path.join(OUT,'03_coordinate_descent.json'),'w'),indent=1)
  print(' sweep',sweep,'col',j,'best_col_avg',best[0],'cur',cur,'col_sec',round(time.time()-ts,1),flush=True)
 json.dump({'current_avg':cur,'current_Rphi':R21base+cur,'U':U.tolist(),'history':hist,'seconds':round(time.time()-t0,2)},open(os.path.join(OUT,'03_coordinate_descent.json'),'w'),indent=1)
 if not improved: print('LOCAL OPTIMUM sweep',sweep,'avg',cur,'Rphi',R21base+cur,'sec',round(time.time()-t0,2),flush=True); break
print('DONE avg',cur,'Rphi',R21base+cur,'sec',round(time.time()-t0,2),flush=True)
