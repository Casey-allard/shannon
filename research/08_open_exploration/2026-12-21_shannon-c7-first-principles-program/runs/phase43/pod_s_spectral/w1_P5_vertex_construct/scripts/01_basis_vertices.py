"""01_basis_vertices.py -- construct/verify P5 vertices by extending support to a basis of A5,
solve A_S x=b; evaluate line and product Hxp2 crystals."""
import importlib.util,itertools,json,math,os,time
import numpy as np
from scipy.sparse.linalg import spsolve
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('pl',os.path.join(HERE,'pn_lib.py')); pl=importlib.util.module_from_spec(spec); spec.loader.exec_module(pl)
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon'; N2JSON=os.path.join(ROOT,'research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json')
def product_p():
 with open(N2JSON) as f: rows=json.load(f)
 p2=np.array(min(rows,key=lambda e:abs(e['s']-pl.U1))['p'],float); p2/=p2.sum()
 Hidx=[i for i,x in enumerate(itertools.product(range(7),repeat=3)) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
 # H first3 then p2 last2: index = h*49 + y
 p=np.zeros(7**5)
 for hi in Hidx:
  for yi in range(49): p[hi*49+yi]=pH[hi]*p2[yi]
 return p,p2,Hidx
def make_vertex(A,p,b,n,seed,tag):
 supp=np.where(p>1e-15)[0]; non=np.setdiff1d(np.arange(7**n),supp); rng=np.random.default_rng(seed); extra=rng.choice(non,size=A.shape[0]-len(supp),replace=False); cols=np.sort(np.concatenate([supp,extra])); B=A[:,cols].tocsc()
 t=time.time(); x=spsolve(B,b); ts=round(time.time()-t,2); res=float(np.max(np.abs(A[:,cols]@x-b)))
 # map back
 pv=np.zeros(7**n); pv[cols]=x; supv=np.where(pv>1e-11)[0]; pvclean=np.maximum(pv,0); pvclean[pvclean<1e-12]=0; pvclean/=pvclean.sum()
 return {'tag':tag,'support':int(len(supp)),'basis_size':int(len(cols)),'spsolve_seconds':ts,'basis_residual_max':res,'x_min':float(x.min()),'x_max':float(x.max()),'extra_abs_max':float(np.max(np.abs(x[len(supp):])) if len(extra)>0 else 0),'vertex_support_gt1e-11':int(len(supv)),'sum_x':float(x.sum()),'face_residual':float(np.max(np.abs(A@pvclean-b)))},pvclean
def main():
 t0=time.time(); n=5; A=pl.build_A(n); b=pl.TH**(-n)*np.ones(A.shape[0]); out={'setup':{'shape':list(A.shape),'nnz':int(A.nnz),'b_m':float(pl.TH**(-n))},'candidates':{}}
 # line L12300
 pL=pl.hitting_line_p([1,2,3,0,0]); t=time.time(); evL=pl.eval_pn(pL,n); out['known_line_eval']={'eval':evL,'seconds':round(time.time()-t,2),'support':int(np.sum(pL>1e-15))}; print('line eval',evL['R2'],evL['R_phi'],'supp',out['known_line_eval']['support'],flush=True)
 pP,p2,Hidx=product_p(); out['product_info']={'p2_support':int(np.sum(p2>1e-15)),'H_support':49,'support':int(np.sum(pP>1e-15))}; print('product support',np.sum(pP>1e-15),flush=True)
 out['candidates']['product']={'eval':pl.eval_pn(pP,n)}; print('product eval',out['candidates']['product']['eval']['R2'],out['candidates']['product']['eval']['R_phi'],flush=True)
 # also reversed order p2 first? optional skip
 for tag,p,seed in [('line',pL,20261244),('product',pP,20261245)]:
  try:
   rec,pv=make_vertex(A,p,b,n,seed,tag); rec['eval']=pl.eval_pn(pv,n); out['candidates'][tag+'_vertex']=rec; np.save(os.path.join(OUT,f'vertex_{tag}.npy'),pv); print(tag,'vert',{k:rec[k] for k in ['support','basis_size','spsolve_seconds','basis_residual_max','x_min','extra_abs_max','vertex_support_gt1e-11','sum_x','face_residual']},'R2',rec['eval']['R2'],'Rphi',rec['eval']['R_phi'],flush=True)
  except Exception as e:
   out['candidates'][tag+'_vertex']={'error':str(e)}; print(tag,'ERR',e,flush=True)
 out['seconds']=round(time.time()-t0,2)
 json.dump(out,open(os.path.join(OUT,'01_basis_vertices.json'),'w'),indent=1); print('wrote',out['seconds'])
if __name__=='__main__': main()
