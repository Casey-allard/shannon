
import numpy as np, math
from scipy.optimize import linprog
th=3.3176672073940954

def del_sarte_min_pass(d):
    # full inner-distribution LP on Z7^d, by type (radial): use explicit types from qpsi? simpler brute orbit types
    import itertools
    V=list(itertools.product(range(7),repeat=d))
    # use orbit types by absolute coordinate multiset (B_d orbits = theta-lp variables)
    def typ(x): return tuple(sorted(abs(c) for c in x))
    types=sorted(set(typ(x) for x in V))
    idx={t:i for i,t in enumerate(types)}
    N=np.array([sum(1 for x in V if typ(x)==t) for t in types],float)
    # character sums for each type: phi[t, xi] = (1/N_t) sum_{x in t} omega^{-xi.x}? use cos real
    def w(xi): return np.array([np.exp(2j*np.pi*np.dot(xi,x)/7) for x in V])
    # Fourier of inner distribution: fhat(xi)= sum_t a_t sum_{x in type t} omega^{-xi x} = sum_t a_t N_t phi_t(xi)
    # build phi using one representative per type and orbit average via character: sum over type
    from collections import defaultdict
    bytype=defaultdict(list)
    for x in V: bytype[typ(x)].append(x)
    xi_list=V
    Phi=np.zeros((len(types),len(V)),complex)
    for i,t in enumerate(types):
        Phi[i]=sum(np.exp(2j*np.pi*np.array([np.dot(np.array(xi),np.array(x)) for xi in xi_list])/7) for x in bytype[t])/N[i]
    # variables a_t; a at type (d,0,0,0)=1; a at type of e1 =0 ; a>=0
    i0=idx[(d,0)] if d==2 else None
    return types,N,Phi

# d=1 explicit
a2,a3=0,0
# LP in variables a2,a3: constraints fhat(j)>=0 for j=0..6
cos=np.cos
rows=[]; b=[]
for j in range(7):
    # fhat_j = 1 + 2 a2 cos(2pi*2j/7)+2 a3 cos(2pi*3j/7) >=0
    rows.append([-2*cos(2*np.pi*2*j/7), -2*cos(2*np.pi*3*j/7)]); b.append(1.0)
# P_pass = (1/7)*(fhat(0)+2fhat(1)+2fhat(2))
c=[]
for j in [0,1,2]:
    w=1 if j==0 else 2
    c.append(w*(2*cos(2*np.pi*2*j/7))/7)
c=[sum(c[0]*0+[ (1 if j==0 else 2)*2*np.cos(2*np.pi*2*j/7) for j in [0,1,2]])/7,
   sum([(1 if j==0 else 2)*2*np.cos(2*np.pi*3*j/7) for j in [0,1,2]])/7]
const=sum([(1 if j==0 else 2) for j in [0,1,2]])/7
res=linprog(c, A_ub=np.array(rows), b_ub=np.array(b), bounds=[(0,None),(0,None)], method='highs')
print('d1 LP min P_pass =', res.fun+const, 'threshold',(th/7), 'ratio',(res.fun+const)/(th/7), res.success)
print('a2,a3=',res.x)
# optimum value of M = 1+2a2+2a3
print('M=',1+2*res.x[0]+2*res.x[1], 'theta', th)
# maximize M via LP
res2=linprog([-2,-2], A_ub=np.array(rows), b_ub=np.array(b), bounds=[(0,None),(0,None)], method='highs')
print('max M=',1-2*res2.fun, 'a=',res2.x)
# P_pass at max-M optimum
a=res2.x
print('P_pass at LP-max-M vertex:', (1+2*a[0]+2*a[1] + 2*(1+2*a[0]*np.cos(4*np.pi/7)+2*a[1]*np.cos(6*np.pi/7)) + 2*(1+2*a[0]*np.cos(8*np.pi/7)+2*a[1]*np.cos(12*np.pi/7)))/7)
print('threshold', th/7)

# verify identity on S={0,2,4}
S=[0,2,4]
def fhat(S,xi):
    return sum(np.exp(2j*np.pi*xi*x/7) for x in S)
# h1 values
h1={0:1.0,1:1/(2*np.cos(np.pi/7)),6:1/(2*np.cos(np.pi/7)),2:0,3:0,4:0,5:0}
for d in [1,2]:
    pass
# d=1 check P_pass of S
p=[abs(fhat(S,xi))**2/(7*3) for xi in range(7)]
print('d1 S Ppass=',sum(p[i] for i in [0,1,2,5,6]), 'value in json 0.5191507')
print('P_pass list',p)
# identity sum hhat p =1: hhat(k)= sum_x h(x) omega...
hh=[sum(h1[x]*np.exp(-2j*np.pi*k*x/7) for x in h1) for k in range(7)]
print('hhat',np.round(np.real(hh),6))
print('sum hhat p=',sum(np.real(hh[k])*p[k] for k in range(7)))
