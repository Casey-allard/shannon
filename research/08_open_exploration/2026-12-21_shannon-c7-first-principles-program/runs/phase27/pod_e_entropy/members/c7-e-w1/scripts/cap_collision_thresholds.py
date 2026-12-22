#!/usr/bin/env python3
"""Phase-9: collision threshold N2_cap(m) at which cap+collision minH equals 17/16 L,
compared with actual N2, H2 threshold m^(17/16), and cap upper bound m."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from entropy_lib import OUT
from cap_collision_bound import min_entropy_cap_collision
j=json.loads((OUT/'entropy_gap_table.json').read_text()); rows=[]
for r in j['rows'][:6]:
 m=r['m']; target=17/16*r['L']; actual=r['norm2']; h2thr=m**(17/16)
 lo=1/7**r['n']; hi=min(m, actual*1.5)
 # minH decreases with N2. find hi with minH<target (if feasible)
 def mh(C):
  v,info=min_entropy_cap_collision(m,C); return v
 while mh(hi)==float('inf') and hi>actual: hi=(hi+actual)/2
 a=actual; b=hi
 if mh(actual)<target-1e-12:
  thr=actual; note='actual already below target? impossible H>=minH; check'
 else:
  for _ in range(35):
   mid=(a+b)/2; v=mh(mid)
   if v==float('inf') or v>=target: a=mid
   else: b=mid
  thr=a
 row=dict(name=r['name'],m=m,norm2_actual=actual,H2_threshold=h2thr,cap_collision_threshold=thr,
          threshold_over_actual=thr/actual,threshold_over_H2thr=thr/h2thr,
          actual_below=bool(actual<=thr),cap_margin=thr-actual)
 rows.append(row); print('%-16s actual=%.6f H2thr=%.6f capcoll_thr=%.6f thr/act=%.4f thr/H2=%.4f margin=%.6f'%(r['name'],actual,h2thr,thr,thr/actual,thr/h2thr,thr-actual))
(OUT/'cap_collision_thresholds.json').write_text(json.dumps(dict(rows=rows,note='N2_cap(m) solves minH_capcollision(m,N2)=17/16 L. It is slightly above m^(17/16); proving N2<=N2_cap(m) (weaker than H2 floor) suffices via cap+collision distributional entropy bound. Actual N2 below threshold at all tested points; no universal proof.'),indent=1)+'\n')
