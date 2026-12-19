#!/usr/bin/env python3
"""C5 calibration for the F4 entropy check: the 25-code has Delta4(C5)=0."""
import itertools,json,math
import numpy as np
C5sq=[(i,(2*i)%5) for i in range(5)]
C4=[(a,b,c,d) for (a,b) in C5sq for (c,d) in C5sq]
C=np.array(C4)
diff=np.abs(C[:,None,:]-C[None,:,:]); dist=np.minimum(diff,5-diff)
edges=int(((dist<=1).all(2)&~np.eye(len(C),dtype=bool)).sum()//2)
H=math.log(len(C)); th=math.sqrt(5)
rec={'M':len(C),'edges':edges,'H':H,'theta':th,'Delta4':H/4-math.log(th),'witness':[list(map(int,x)) for x in C]}
print(json.dumps({k:v for k,v in rec.items() if k!='witness'},indent=1))
open('c5_calibration_results.json','w').write(json.dumps(rec,indent=1)+'\n')
