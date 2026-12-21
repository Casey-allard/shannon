from fractions import Fraction as F
import numpy as np, json, time
from explore import cycle,complement,strong,path,petersen
from search import q_numeric
C5=cycle(5); C7=cycle(7); Cb=complement(C7); C9=cycle(9)
C4=cycle(4); P4=path(4); P3=path(3)
K3=np.ones((3,3),bool)^np.eye(3,dtype=bool)
K4=np.ones((4,4),bool)^np.eye(4,dtype=bool)
graphs={
 'C5':(C5,F(3,7)), 'C7':(C7,F(61,201)), 'Cbar7':(Cb,F(61,140)), 'C9':(C9,F(61,262)),
 'P4':(P4,F(61,140)), 'K3':(K3,F(5,7)), 'P6':(path(6),F(61,201)), 'K4':(K4,F(19,28)),
 'P3':(P3,F(1,2)), 'C4':(C4,F(1,2)),
}
names=list(graphs)
res=[]
for i,a in enumerate(names):
 for b in names[i:]:
  A,qA=graphs[a]; B,qB=graphs[b]
  P=strong(A,B)
  M=np.eye(P.shape[0])+(4/7)*P.astype(float)
  best,x=q_numeric(M,restarts=25,iters=350,seed=11*i+3)
  ratio=best/float(qA*qB)
  res.append((ratio,a,b,best,float(qA*qB),P.shape[0]))
res.sort()
for r in res[:30]:
 print('ratio %.10f %s x %s q=%.10f prod=%.10f n=%d'%r)
json.dump([{'ratio':r[0],'a':r[1],'b':r[2],'q_num':r[3],'qprod':r[4],'n':r[5]} for r in res],open('targeted2_results.json','w'),indent=1)
