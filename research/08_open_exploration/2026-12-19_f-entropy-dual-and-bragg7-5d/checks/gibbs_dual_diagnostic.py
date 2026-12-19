#!/usr/bin/env python3
"""Diagnostic of the claimed Gibbs/Fenchel entropy lower-bound dual on F_n.

We record: (i) entropy minima at n=1,2,3; (ii) the Fenchel/Lagrange affine lower
bound sup_lambda min_x (A_f^T lambda)_x; (iii) the maximum-entropy Gibbs dual
value; (iv) the Renyi-2 bound H >= -ln||p||^2 with the DNN upper bound theta^-n.
"""
import itertools,json,math
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; ROOT=HERE.parents[3]
OUT=HERE/'gibbs_dual_diagnostic_results.json'
TH=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); LOGTH=math.log(TH); LOG7=math.log(7)


def setup(n):
 xs=np.array(list(itertools.product(range(7),repeat=n)),dtype=int)
 H=[-2,-1,0,1,2]; reps=[]; seen=set()
 for f in itertools.product(H,repeat=n):
  if not any(f) or f in seen: continue
  reps.append(f); seen.add(f); seen.add(tuple(-x for x in f))
 tr=np.exp(2j*np.pi*(xs@np.array(reps).T)/7)
 A=np.vstack([tr.real.T,tr.imag.T,np.ones((1,len(xs)))]); b=np.zeros(len(A)); b[-1]=1
 return A,b,xs

def H(p): q=p[p>0]; return float(-np.sum(q*np.log(q)))
def main():
 p1=np.load(HERE/'seed_p1_minH.npy').ravel()
 p2=np.load(HERE/'seed_p2_minH.npy').ravel()
 f3=json.loads((ROOT/'research/08_open_exploration/2026-12-18_bragg6-f1f3-dual/checks/f3_entropy_search_results.json').read_text())
 p3=np.zeros(343)
 for s,v in zip(f3['best_p'],f3['best_values']): p3[s[0]*49+s[1]*7+s[2]]=v
 seeds={1:p1,2:p2,3:p3}
 prior=json.loads((ROOT/'research/08_open_exploration/2026-12-18_u1-renyi2-stability/checks/renyi_floor_results.json').read_text())
 dnn=json.loads((ROOT/'research/08_open_exploration/2026-12-18_u1-renyi2-stability/checks/dnn_lift_results.json').read_text())
 out={'theta':TH,'logtheta':LOGTH,'log7':LOG7,'table':{},'affine_dual':{},'gibbs_max_entropy':{},'renyi2':{}}
 for n,p in seeds.items():
  h=H(p); R=float(p@p); D=n*LOG7-h
  out['table'][str(n)]={'H':h,'delta':h/n-LOGTH,'norm2':R,'D_rel_uniform':D,
                        'renyi_delta':-math.log(R)/n-LOGTH}
  A,b,xs=setup(n); A_f=A[:-1]
  # sup_lambda min_x (A_f^T lambda)_x via LP: max t s.t. t <= (A_f^T lambda)_x
  nlam=A_f.shape[0]; nvar=nlam+1
  c=np.zeros(nvar); c[-1]=-1.0
  # t - A_f^T lambda <=0
  Aub=np.hstack([-A_f.T,np.ones((A_f.shape[1],1))])
  res=linprog(c,A_ub=Aub,b_ub=np.zeros(A_f.shape[1]),bounds=[(None,None)]*nlam+[(None,None)],method='highs')
  out['affine_dual'][str(n)]={'value':float(res.fun*-1) if res.success else None,'status':str(res.message),'n_rows_Af':int(nlam)}
  out['gibbs_max_entropy'][str(n)]={'value_logN':float(n*LOG7),'H_uniform':h if False else float(n*LOG7)}
  r=float(prior['results'][str(n)]['best_norm2'])
  dnnv=float(dnn['results'][str(n)]['DNN_lift_value']) if str(n) in dnn['results'] else None
  out['renyi2'][str(n)]={'sampled_R':r,'sampled_Renyi_delta':-math.log(r)/n-LOGTH,'DNN_value':dnnv,
                          'DNN_delta_floor': (math.log(TH) if dnnv is None else -math.log(dnnv)/n-LOGTH)}
 print(json.dumps(out['table'],indent=1)); print('affine',out['affine_dual']); print('renyi2',out['renyi2'])
 out['diagnosis']=('The affine/Fenchel lower-bound dual sup_lambda min_x (A_f^T lambda)_x is 0: every '
  'nonconstant Fourier constraint row has zero mean over x, hence min_x<=mean=0 and lambda=0 attains 0. '
  'The Gibbs log-partition formula is the convex dual of MAX entropy (value n log 7, attained by uniform in F_n), not of MIN entropy. '
  'The Renyi-2 bound H>=-ln||p||^2 plus the DNN upper bound ||p||^2<=theta^-n gives H>=n log theta with delta=0 exactly: it collapses to log theta, no strict gap. '
  'No lambda supported on the forbidden Fourier box yields a lower bound > log theta at n=1,2,3.')
 OUT.write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__': main()
