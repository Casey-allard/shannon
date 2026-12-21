import sys, time
sys.path.insert(0,'.')
from proto_P import compute_P
import numpy as np, os
D=os.path.dirname(os.path.abspath(__file__))
rel=sys.argv[1]; d=int(sys.argv[2])
with open(os.path.join(D,rel)) as f:
    P=np.array([[int(x) for x in l.split()] for l in f if l.strip() and not l.startswith('#')],dtype=np.int64)
print('loaded',rel,P.shape,flush=True)
r=compute_P(P,d,verbose=True)
print('RESULT',rel,r,flush=True)
