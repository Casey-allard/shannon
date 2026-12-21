#!/usr/bin/env python3
"""Independent numeric check of Pod L w3 flat-representation facts (phase1)."""
import numpy as np, math, json
th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7):
    A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
G1=np.eye(7)+u1*A
ev=np.linalg.eigvalsh(G1)
y=(7-th)/2
Mstar=th*np.eye(7)-np.ones((7,7))+y*A
G1b=(Mstar+np.ones((7,7)))/th
w,V=np.linalg.eigh(G1)
# rank-5 sqrt factor: u_x = G1^{1/2} e_x / sqrt((G1)_{xx})? diag G1 =1 -> norm 1.
sq=V@np.diag(np.sqrt(np.maximum(w,0)))@V.T
U=sq  # columns? rows u_x = row of sqrt matrix; diag norm 1
c=np.ones(7)/math.sqrt(7)
cdot=U@c   # c·u_x = sum_y U[x,y] c_y
res={"theta":th,"u1":u1,"G1_eigs":sorted([round(float(z),12) for z in ev]),
     "G1_rank":int(np.sum(ev>1e-10)),
     "max_abs_G1_minus_(Mstar+J)/theta":float(np.max(np.abs(G1-G1b))),
     "c_dot_u_min":float(cdot.min()),"c_dot_u_max":float(cdot.max()),
     "expected_theta_inv_sqrt":1/math.sqrt(th),
     "err_vs_theta_inv_sqrt":float(np.max(np.abs(cdot-1/math.sqrt(th)))),
     "Mstar_eigs":sorted([round(float(z),10) for z in np.linalg.eigvalsh(Mstar)]),
     "Mstar_min_eig":float(np.linalg.eigvalsh(Mstar)[0])}
print(json.dumps(res,indent=2))
