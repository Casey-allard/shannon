import numpy as np
from scipy.optimize import linprog
for m in [.5,.7115,.7741,.9]:
    c=2*np.pi*np.arange(7)/7
    # vars q0..q6,t
    A=[]; b=[]
    for a in range(7):
        row=np.zeros(8); row[a]=1; row[7]=-1; A.append(row); b.append(0)
    row=np.zeros(8); row[:7]=-np.cos(c); A.append(row); b.append(-m)
    A.append(np.r_[np.ones(7),0]); b.append(1)
    res=linprog(np.r_[np.zeros(7),1], A_ub=np.array(A), b_ub=np.array(b), bounds=[(0,None)]*8, method='highs')
    print('m',m,'min max q',res.fun, 'q',np.round(res.x[:7],4), res.status)