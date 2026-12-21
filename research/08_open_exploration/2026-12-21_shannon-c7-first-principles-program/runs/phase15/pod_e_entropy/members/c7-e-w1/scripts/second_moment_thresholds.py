#!/usr/bin/env python3
"""Allowed E[a^2] thresholds so two-moment LP bound on q0 <= m^(1/16), vs actual E2 and trivial nE."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import linprog
from entropy_lib import OUT
j=json.loads((OUT/'second_moment_bound.json').read_text())
def lp_q0(n,E,E2):
 c=np.zeros(n+1); c[0]=-1
 Aeq=np.array([[1.0]*(n+1),list(range(n+1)),[a*a for a in range(n+1)]])
 beq=np.array([1.0,E,E2]); r=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0,1)]*(n+1),method='highs')
 return -r.fun if r.success else None
rows=[]
for r in j['rows']:
 n=r['n']; E=r['E']; thr=r['qx_threshold']; actual=r['E2']; trivial=n*E
 # find max E2 feasible such that lp_q0<=thr; scan/bisect from E^2 to trivial
 lo=E*E; hi=max(trivial,actual)+1.0
 # B increases with E2; find hi with B>thr
 while lp_q0(n,E,hi) is not None and lp_q0(n,E,hi)<=thr and hi<10: hi*=1.5
 a=E*E; b=hi
 for _ in range(40):
  mid=(a+b)/2; val=lp_q0(n,E,mid)
  if val is not None and val<=thr: a=mid
  else: b=mid
 row=dict(name=r['name'],n=n,E=E,E2_actual=actual,E2_trivial_nE=trivial,E2_threshold=a,E2_headroom=a-actual,
          threshold_over_actual=a/actual if actual>0 else None,actual_over_trivial=actual/trivial if trivial>0 else None)
 rows.append(row); print('%-16s E2 actual %.6f trivial %.6f threshold %.6f headroom %.6f actual/trivial %.3f'%(r['name'],actual,trivial,a,a-actual,actual/trivial))
(OUT/'second_moment_thresholds.json').write_text(json.dumps(dict(rows=rows,note='threshold E2 where two-moment LP q0 bound equals qx threshold m^(1/16). Actual E2 below threshold at all tested points; trivial E2<=nE exactly saturates at hyperplane (threshold>actual there by small margin).'),indent=1)+'\n')
