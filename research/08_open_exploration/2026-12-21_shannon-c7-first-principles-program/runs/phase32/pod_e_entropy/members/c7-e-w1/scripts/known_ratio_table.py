#!/usr/bin/env python3
"""Phase-7: table of all known TRMI ratios vs candidate beta; confirm minimum known ratio .0934110919."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from entropy_lib import OUT
rows=[
 dict(name='u1 hyperplane H, n=3 global counterexample',n=3,s='u1',kind='global',ratio=0.0934110919470125),
 dict(name='u1 face p1 vertex',n=1,s='u1',kind='global',ratio=0.30937956206656186),
 dict(name='u1 face p2 vertex',n=2,s='u1',kind='global',ratio=0.20645597827547055),
 dict(name='u1 face p1(x)p2',n=3,s='u1',kind='global',ratio=0.2402626941522124),
 dict(name='u1 face uniform',n=3,s='u1',kind='global',ratio=0.8394096023657832),
 dict(name='H deformation KKT/SOSC',n=3,s='0.6',kind='boundary_KKT_SOSC',ratio=0.11694494799809271),
 dict(name='S62 exact strict-local KKT',n=3,s='0.6',kind='boundary_KKT_SOSC',ratio=0.12729784216455156),
 dict(name='S65 exact strict-local KKT',n=3,s='0.6',kind='boundary_KKT_SOSC',ratio=0.13718986342304307),
 dict(name='p* candidate global',n=3,s='0.6',kind='global_candidate',ratio=0.14528832953365886),
 dict(name='n2 S20 KKT+bracket',n=2,s='0.6',kind='global_candidate_KKT_bracket',ratio=0.16360081431188306),
 dict(name='n4 p2(x)p2 product',n=4,s='0.6',kind='global_candidate_product',ratio=0.16360081431188306),
 dict(name='n2 certified-global crystal',n=2,s='0.7',kind='outside_window_global',ratio=0.061471604015781264),
 dict(name='n1 s=1 crystal',n=1,s='1',kind='outside_window_global',ratio=0.0),
]
# sanity: load exact hyperplane stats from phase6 artifacts if present
h=json.loads((OUT/'u1_hyperplane_counterexample.json').read_text())
rows[0]['ratio']=float(h['numeric']['Delta']/(h['numeric']['Iq']/3))
inwin=[r for r in rows if r['kind'] in ('global','boundary_KKT_SOSC','global_candidate','global_candidate_KKT_bracket','global_candidate_product')]
min_all=min(inwin,key=lambda r:r['ratio'])
cands=[('1/16',1/16),('1/32',1/32),('.05',.05),('.09',.09),('.081732',.081732),('.005',.005),('1/8',.125)]
comp=[]
for name,b in cands:
 comp.append(dict(beta_name=name,beta=b,below_min_known_ratio=bool(b<=min_all['ratio']),refuted_by_known_point=bool(any(b>r['ratio'] for r in inwin))))
out=dict(rows=rows,min_known_window_ratio=min_all['ratio'],min_known_window_point=min_all['name'],candidate_betas=comp,
         note='Closed-window global counterexample caps beta at .0934110919. On boundary-KKT/SOSC class for s>u1, H at s=.6 caps at .11694495. Outside-window crystals are lower but excluded from the window.')
(OUT/'known_ratio_table.json').write_text(json.dumps(out,indent=1)+'\n')
print('min known window ratio',min_all['ratio'],min_all['name'])
for c in comp: print(c)
print('wrote',OUT/'known_ratio_table.json')
