from fractions import Fraction as F
import numpy as np, json, time
from explore import cycle,complement,strong,path,petersen
from search import q_numeric

C5=cycle(5); C7=cycle(7); Cb=complement(C7); C9=cycle(9)
# exact q known for these; P4, K3 etc via q_exact
from explore import q_exact
graphs={
 'C5':(C5,F(3,7)), 'C7':(C7,F(61,201)), 'Cbar7':(Cb,F(61,140)), 'C9':(C9,F(61,262)),
 'P4':(path(4),F(61,140)), 'K3':(np.ones((3,3),bool)^np.eye(3,dtype=bool),F(5,7)),
 'P6':(path(6),F(61,201)), 'Pet':(petersen(),F(1,4)),
 'C5sq':(strong(C5,C5),F(11,56)),
 'C7sq':(strong(C7,C7),F(671,7182)),
 'C7xCbar7':(strong(C7,Cb),F(671,4956)),
}
names=list(graphs)
res=[]
for i,a in enumerate(names):
 for b in names[i:]:
  A,qA=graphs[a]; B,qB=graphs[b]
  P=strong(A,B)
  M=np.eye(P.shape[0])+(4/7)*P.astype(float)
  best,x=q_numeric(M,restarts=40,iters=500,seed=11*i+3)
  ratio=best/float(qA*qB)
  res.append((ratio,a,b,best,float(qA*qB),P.shape[0]))
res.sort()
for r in res[:25]:
 print('ratio %.9f %s x %s q=%.9f prod=%.9f n=%d'%r)
