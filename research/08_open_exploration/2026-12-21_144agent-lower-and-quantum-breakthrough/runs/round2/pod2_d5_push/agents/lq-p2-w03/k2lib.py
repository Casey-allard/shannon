#!/usr/bin/env python3
import numpy as np
from d5q import B5_SET, rref2, quotient_map, quotient_F

# encode B5 points as base7 ints for vectorized membership
_B5_ENC=set()
for row in __import__('itertools').product((0,1,6),repeat=5):
    x=0
    for a in row: x=x*7+a
    _B5_ENC.add(x)
_AB=np.array([(a,b) for a in range(7) for b in range(7) if not (a==0 and b==0)],dtype=np.int64)  # 48x2
_PW5=np.array([7**4,7**3,7**2,7,1],dtype=np.int64)

def valid_H2(u,w):
    V=(_AB[:,0:1]*u[None,:]+_AB[:,1:2]*w[None,:])%7   # (48,5)
    enc=(V*_PW5[None,:]).sum(axis=1)
    for x in enc.tolist():
        if x in _B5_ENC: return False
    return True
