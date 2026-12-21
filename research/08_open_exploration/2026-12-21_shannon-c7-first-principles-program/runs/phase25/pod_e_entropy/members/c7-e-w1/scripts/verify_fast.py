#!/usr/bin/env python3
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, adj_count_matrix, OUT, U1, THETA, states, pstar_numpy
from fast_rj import fast_metrics
with open(OUT/'sequential_chain.json') as f: rows={r['name']:r for r in json.load(f)['rows']}
# test p1,p2,H u1,H s=.6,uniform n1-3,S62,p1^2 etc by reconstructing
u=U1; den=5-u-u*u; p1=np.zeros(7); p1[0]=1/den; p1[1]=p1[2]=(1-u)/den; p1[3]=1/den; p1[5]=(1+u-u*u)/den
with open(OUT/'n2_minimizers.json') as f: J2=json.load(f)
p2=np.array([o for o in J2 if abs(o['s']-u)<1e-12][0]['p']); m2=[o for o in J2 if abs(o['s']-u)<1e-12][0]['m']
S=states(3); Hidx=[i for i,x in enumerate(S) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
tests=[('p1',p1,u,1,THETA**-1),('p2',p2,u,2,m2),('H u1',pH,u,3,THETA**-3),('H s=.6',pH,.6,3,179/6125),('uniform n1',np.ones(7)/7,u,1,(1+2*u)/7),('uniform n2',np.ones(49)/49,u,2,((1+2*u)/7)**2),('uniform n3',np.ones(343)/343,u,3,((1+2*u)/7)**3),('p1^2',np.kron(p1,p1),u,2,THETA**-2),('p1^3',np.kron(p1,np.kron(p1,p1)),u,3,THETA**-3),('p1xp2',np.kron(p1,p2),u,3,THETA**-1*m2),('p2^2',np.kron(p2,p2),u,4,m2*m2)]
for name,p,s,n,m in tests:
 W=tensor_W(s,n); A=adj_count_matrix(n).astype(float); fm=fast_metrics(p,s,n,m=m,W=W,A=A); r=rows.get(name)
 print(name,'fast RJ',fm['RJ'],'Rfull',fm['Rfull'],'EC',[round(c,6) for c in fm['EC']])
