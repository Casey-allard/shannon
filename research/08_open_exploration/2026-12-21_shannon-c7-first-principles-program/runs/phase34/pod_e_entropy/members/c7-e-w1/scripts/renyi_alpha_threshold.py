#!/usr/bin/env python3
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import brentq
from entropy_lib import tensor_W, features, OUT
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
S65 = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]
W=tensor_W(.6,3)
def p_of(S):
 k=len(S); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W[np.ix_(S,S)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
 sol=np.linalg.solve(M,b); p=np.zeros(343); p[S]=sol[:k]; return p
out={}
for nm,S in [('S62',S62),('S65',S65)]:
 p=p_of(S); m=float(p@W@p); f=features(p,.6,3); nD=3*f['Delta']; target=8*nD
 def D(a):
  if abs(a-1)<1e-10: return f['Iq']
  E=float(p@tensor_W(.6**a,3)@p)
  return (math.log(E)-a*math.log(m))/(a-1)
 # find root D(a)=target between 1 and 2 if sign change
 vals={str(a):D(a) for a in [1.01,1.1,1.25,1.5,1.6,1.65,1.7,1.75,1.9,2.0]}
 roots=[]
 for a,b in zip([1.01,1.1,1.25,1.5,1.6,1.65,1.7,1.75,1.9],[1.1,1.25,1.5,1.6,1.65,1.7,1.75,1.9,2.0]):
  if (D(a)-target)*(D(b)-target)<0:
   roots.append(brentq(lambda x: D(x)-target,a,b))
 out[nm]=dict(target_8nDelta=target,D_at_1_5=D(1.5),D_at_1_75=D(1.75),alpha_threshold=roots,vals=vals)
 print(nm,'target',target,'roots',roots)
(OUT/'renyi_alpha_threshold.json').write_text(json.dumps(out,indent=1)+'\n')
print('wrote',OUT/'renyi_alpha_threshold.json')
