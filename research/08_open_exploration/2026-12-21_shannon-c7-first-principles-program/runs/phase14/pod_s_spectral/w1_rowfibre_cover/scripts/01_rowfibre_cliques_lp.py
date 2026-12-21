"""01_rowfibre_cliques_lp.py -- Q_H (1,1,2,3) m=4 theta-tight graph.
Loads adjacency/witness from phase12 w3 outputs (read-only), verifies degree80,
edges27440, alpha=15 witness zero conflicts, enumerates ALL maximal cliques by
bitset Bron-Kerbosch, builds row-fibre LP/MILP constraints
  m_x in [0,15], sum_{x in C} m_x <= 15 for every maximal clique C,
  maximize sum_x m_x,
solves LP; records prior 120s MILP incumbent/upper (run separately, not rerun).
Writes cliques for w2/w3 search.
Run pinned python -u -B -W error (<2 s).
"""
import json,os,time,collections
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P12='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase12/pod_s_spectral/w3_alpha_quotients/outputs'
def main():
 A=np.load(os.path.join(P12,'A_E_1123.npy')); ind=np.load(os.path.join(P12,'ind_E_1123_ils.npy'))
 n=len(A); assert n==343 and int(A.sum())==27440 and np.array_equal(A,A.T) and int(np.diag(A).sum())==0
 assert all(A.sum(1)==80); conf=int(A[np.ix_(ind,ind)].sum()); assert conf==0
 adj=[0]*n
 for i in range(n):
  m=0
  for j in np.nonzero(A[i])[0]: m|=1<<int(j)
  adj[i]=m
 cliques=[]; t=time.time()
 def bk(R,P,X):
  if P==0 and X==0: cliques.append(R); return
  ux=P|X; best=None; bestc=-1
  while ux:
   b=ux&-ux; u=b.bit_length()-1; ux^=b
   c=(P&adj[u]).bit_count()
   if c>bestc: bestc=c; best=u
  cand=P & ~adj[best] if best is not None else P
  while cand:
   b=cand&-cand; v=b.bit_length()-1; cand^=b
   bk(R|b,P&adj[v],X&adj[v]); P&=~b; X|=b
 bk(0,(1<<n)-1,0)
 sizes=collections.Counter(c.bit_count() for c in cliques)
 cllist=[]
 for c in cliques:
  vs=[]; x=c
  while x:
   b=x&-x; vs.append(b.bit_length()-1); x^=b
  cllist.append(vs)
 rows=[]; cols=[]; data=[]
 for r,vs in enumerate(cllist):
  for j in vs: rows.append(r); cols.append(j); data.append(1.0)
 M=csr_matrix((data,(rows,cols)),shape=(len(cllist),n))
 ub=np.full(len(cllist),15.0)
 t1=time.time(); res=linprog(-np.ones(n),A_ub=M,b_ub=ub,bounds=[(0,15)]*n,method='highs')
 lp=float(-res.fun) if res.success else None
 out={'graph':{'name':'Q_H=(1,1,2,3) m4 quotient','N':343,'edges':27440,'degree':80,'symmetric':True,'loops':0},
  'alpha_witness':{'file':'phase12 w3 ind_E_1123_ils.npy','size':int(len(ind)),'conflicts':conf,'zero_conflict':conf==0},
  'cliques':{'n_maximal':len(cllist),'size_distribution':{str(k):int(v) for k,v in sorted(sizes.items())},'max_clique_size':int(max(sizes)),'seconds_enum':round(time.time()-t,3),
    'file':'cliques_1123.json'},
  'rowfibre_model':{'variables':'m_x in [0,15] integer for x=0..342','constraints':'sum_{x in C} m_x <=15 for every maximal clique C of G (14798); includes all edge/clique inequalities',
    'objective':'maximize sum_x m_x = |S| (row-fibre size)'},
  'LP_relaxation':{'status':res.status if res.success else 'fail','upper':lp,'seconds':round(time.time()-t1,3)},
  'MILP_run':{'note':'run separately with HiGHS time_limit=120 s, mip_rel_gap=0.0; not rerun here','status':'Time limit reached (HiGHS Status 13)','incumbent_sum_m':310,'incumbent_value_counts':{'0':52,'1':272,'2':19},'mip_dual_upper_bound':320,'mip_gap_reported':0.03225806451612903,'seconds':120.39},
  'bounds':{'product_baseline_15sq':225,'theta_squared':299.548039152,'theta_integer_ceiling_floor':299,'rowfibre_LP_upper':lp,'rowfibre_MILP_upper_recorded':320,'best_rowfibre_upper':min([x for x in [lp,320] if x is not None])},
  'interpretation':'Row-fibre clique LP/MILP upper (320) is far above product baseline225 and above theta integer floor299; does not prove product-optimality or upper225. Clique family 14798 may be useful to w2/w3 as additional search constraints.'}
 with open(os.path.join(OUT,'cliques_1123.json'),'w') as f: json.dump({'n':n,'n_cliques':len(cllist),'cliques':cllist},f,separators=(',',':'))
 with open(os.path.join(OUT,'01_rowfibre_cliques_lp.json'),'w') as f: json.dump(out,f,indent=1)
 print('cliques',len(cllist),'sizes',dict(sorted(sizes.items())),'LP',lp,'seconds',round(time.time()-t,2))
 print('wrote outputs')
if __name__=='__main__': main()
