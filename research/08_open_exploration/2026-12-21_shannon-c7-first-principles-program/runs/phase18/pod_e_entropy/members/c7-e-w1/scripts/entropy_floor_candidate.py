#!/usr/bin/env python3
"""Phase-7: test the sufficient entropy-floor candidate H(p)>=(2/3)n ln7 on known points.
It implies Delta>=(2/3)ln7-ln theta=delta0=.0980115451 and TRMI(beta0), beta0=delta0/ln theta=.081732...
Sharp at the u1 hyperplane (H=ln49=(2/3)*3ln7). Fails at outside-window crystals."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from entropy_lib import OUT
ln7=math.log(7); target_coef=2/3*ln7
rows=[
 ('u1 hyperplane H n=3',3,math.log(49),'global at u1; equality'),
 ('u1 p1 n=1',1,1.5276377847952858,'global at u1'),
 ('u1 p2 n=2',2,2.8465342631413355,'global at u1'),
 ('u1 p1xp2 n=3',3,4.3741720479366215,'global at u1'),
 ('H deformation s=.6 n=3',3,math.log(49),'KKT/SOSC; equality'),
 ('S62 local KKT n=3',3,3.9686333925996546,'KKT/SOSC'),
 ('S65 local KKT n=3',3,3.9985748443613733,'KKT/SOSC'),
 ('p* n=3 s=.6',3,4.048399936137399,'global candidate'),
 ('n2 S20 s=.6',2,2.7354657600710626,'global candidate/KKT+bracket'),
 ('n1 branch A s=.6',1,1.5116641164221456,'exact global'),
 ('n2 crystal outside s=.7',2,2.481728,'certified global outside window'),
 ('n2 crystal outside s=.8',2,2.46757719,'certified global outside window'),
]
out=[]
for name,n,H,kind in rows:
    req=n*target_coef; out.append(dict(name=name,n=n,H=H,required=req,margin=H-req,holds=bool(H>=req-1e-12),kind=kind))
coef=sum(1 for r in out if r['holds'])/len(out)
delta0=target_coef-math.log(3.317667207394096); beta0=delta0/math.log(3.317667207394096)
res=dict(rows=out,delta0=delta0,beta0=beta0,note='H>=(2/3)n ln7 implies Delta>=delta0 and TRMI(beta0) because I_q/n<=ln theta. Holds on all listed window candidates incl equality at hyperplane; fails outside-window crystals. Unproved.')
(OUT/'entropy_floor_candidate.json').write_text(json.dumps(res,indent=1)+'\n')
for r in out: print(r['name'],'H',round(r['H'],5),'req',round(r['required'],5),'holds',r['holds'])
print('delta0',delta0,'beta0',beta0)
