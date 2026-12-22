import numpy as np,os,json,time,math
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); D0='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase96'; FN={}; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0],FN)
u=1/(2*math.cos(math.pi/7)); delta21=0.0005953362599039336; # exact gains from coset table known float values
Rtab21=np.array([0.9468978101681191,0.946302473908208,1.0258501554244877,1.0709741718441768,1.0709741718441768,1.0258501554244877,0.946302473908208]); g21=Rtab21[0]-Rtab21
# load B factors
from collections import Counter
K15=[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]]
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
K9=[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
D15=np.array(FN['mitm_D'](K15)); D18=np.array(FN['mitm_D'](K18)); D21=np.array(FN['mitm_D'](K21)); D9=np.array(FN['mitm_D'](K9)); D3=np.array([[0,0,0],[1,1,1],[6,6,6]],dtype=np.int8); D30=np.load('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase94/pod_v_verify/c7-v-w5/outputs/candidate_n30_D.npy')
D24=np.array([np.concatenate([a,b]) for a in D21 for b in D3],dtype=np.int8); D27=np.array([np.concatenate([a,b]) for a in D18 for b in D9],dtype=np.int8)
Bs={'n15':(D15,8),'n18':(D18,16),'n21':(D21,10),'n24':(D24,10),'n27':(D27,16),'n30new':(D30,22)}
rng=np.random.default_rng(9605); out={}; t0=time.time()
for lab,(DB,j) in Bs.items():
 wt=np.sum(DB!=0,axis=1); uw=u**wt; p=uw/uw.sum(); baseline=float((p*g21[DB[:,j]%7]).sum()); best=baseline; bw=None; evals=0; dim=DB.shape[1]; budget={'n15':3000,'n18':3000,'n21':1500,'n24':800,'n27':600,'n30new':220}[lab]; x0=DB[:,j].copy()
 # coordinate is baseline known; try sparse random + hill climb from baseline among support pattern
 for it in range(budget):
  typ=int(rng.integers(0,4)); w=np.zeros(dim,dtype=np.int64)
  if typ==0:
   idxs=rng.choice(dim,size=min(int(rng.integers(1,5)),dim),replace=False); w[idxs]=rng.integers(1,7,size=len(idxs))
  elif typ==1:
   w=rng.integers(0,3,size=dim); w*=rng.choice([1,6],size=dim)
  elif typ==2:
   w=np.zeros(dim,dtype=np.int64); w[j]=1; idxs=rng.choice(dim,size=min(int(rng.integers(1,4)),dim),replace=False); w[idxs]=(w[idxs]+rng.integers(1,7,size=len(idxs)))%7
  else:
   w=rng.integers(0,7,size=dim); nz=rng.choice(dim,size=min(int(rng.integers(1,4)),dim),replace=False); mask=np.zeros(dim,dtype=bool); mask[nz]=True; w[~mask]=0
  if not np.any(w): continue
  k=(DB@w)%7; val=float((p*g21[k]).sum()); evals+=1
  if val>best+1e-15: best=val; bw=w.copy(); print(lab,'NEW best gain',best,'w',w.tolist(),'it',it,flush=True)
 out[lab]={'dim':dim,'baseline_coordinate_j':j,'baseline_gain':baseline,'best_random_gain':best,'best_w':None if bw is None else bw.tolist(),'evals':evals,'seconds':round(time.time()-t0,2),'best_Rphi_float':float(1.5042213188876499 if False else 0)}; print(lab,'baseline',baseline,'best',best,'diff',best-baseline,'evals',evals,'sec',round(time.time()-t0,2),flush=True)
json.dump({'search':'independent rank1 random/sparse linear functional audit fresh seed9605; float weights; not proof/global','results':out},open(W+'/outputs/independent_phase96_rank1_random_search.json','w'),indent=1)
