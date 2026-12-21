import math, numpy as np
from vbp_core import *
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
print("theta=",theta,"theta^2=",theta*theta)
# C7 m=1 singletons
V,A=conflict_matrix(1)
print("C7 verts",len(V),"edges",int((A.sum()-len(V))/2))
e=edge_list_from_conflict(A)
val,st,_=theta_w(np.ones(7),e)
print("theta_w(C7,1)=",val,"status",st," err",val-theta)
# C7^2 singletons
V2,A2=conflict_matrix(2)
e2=edge_list_from_conflict(A2)
val2,st2,_=theta_w(np.ones(49),e2)
print("theta_w(C7^2,1)=",val2,"status",st2," err vs theta^2",val2-theta*theta)
# K3 weights 10,10,10
val3,st3,_=theta_w([10,10,10],[(0,1),(0,2),(1,2)])
print("theta_w(K3,[10,10,10])=",val3)
# edgeless 3 weights
val4,st4,_=theta_w([3,4,5],[])
print("theta_w(edgeless,[3,4,5])=",val4)
# single
val5,st5,_=theta_w([10],[])
print("theta_w(single,[10])=",val5)
