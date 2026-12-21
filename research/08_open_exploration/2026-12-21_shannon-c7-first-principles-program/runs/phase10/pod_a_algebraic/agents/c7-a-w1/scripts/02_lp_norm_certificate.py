import numpy as np, math, json
from scipy.optimize import linprog
import itertools
# variables g_x x=1..6, g0=1 fixed; objective sum g_x
# constraints Fourier hat g(k)=0 for k in {3,4,5,6}; k3 gives two real eq, k4 conjugate? real g: k4=conj k3? 7-k3=4 yes. So k3 only 2 eqs; k2? outside B? B={0,1,2,5,6}; outside {3,4}. yes.
x=range(1,7)
A=[]; b=[]
for k in [3]:
    row_re=[]; row_im=[]
    for j in x:
        th=2*math.pi*k*j/7
        row_re.append(math.cos(th)); row_im.append(math.sin(th))
    # sum_x g_x cos(th) plus g0*1 =0 -> A row g = -1
    A.append(row_re); b.append(-1.0)
    A.append(row_im); b.append(0.0)
c=np.ones(6)
res=linprog(c,A_eq=np.array(A),b_eq=np.array(b),bounds=[(0,None)]*6,method='highs')
print('status',res.message,'S_min',None if not res.success else 1+res.fun,'offsum',None if not res.success else res.fun)
print('g',res.x if res.success else None)
print('7^(1/3)',7**(1/3))
# n1 known p1 norm
u=1/(2*math.cos(math.pi/7))
den=5-u-u*u
a=1/den;bb=(1-u)/den;cc=(1+u-u*u)/den
p=[a,bb,bb,a,0,cc,0]
print('p1 norm2',sum(z*z for z in p),'bound from g', (1+res.fun)/7 if res.success else None)
# Dual bound interpretation ||p||^2 <= sumg / 7
