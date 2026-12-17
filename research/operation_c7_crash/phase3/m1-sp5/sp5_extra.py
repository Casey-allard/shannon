import numpy as np, math
u1=1/(2*math.cos(math.pi/7)); th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def Wmat(s): return np.eye(7)+s*A
z=np.load('../../phase1/itgap-proof/minimizers_grid.npz')
for sv in [u1,.56,.58,.60]:
    key='%.6f'%sv
    p1=z['p1_'+key].astype(float); p2=z['p2_'+key].astype(float); p5=np.kron(np.kron(p1,p2),p2)
    W=Wmat(sv); Wp=W.copy()
    # m5 via tensor: use kron huge? build via tapply not available quickly: use np.kron of 7x7 5 times =16807^2 too big; use formula m5=m1*m2^2
    m1=float(p1@W@p1); m2=float(p2@np.kron(W,W)@p2); m5=m1*m2*m2
    n2=float(p5@p5); eta=1-n2/m5
    H5=float(-(p5[p5>0]*np.log(p5[p5>0])).sum())
    h2bound=-(1/5)*math.log(1-eta) if eta<1 else float('nan')
    print('s %.6f m1 %.8f m2 %.8f m5 %.10f'%(sv,m1,m2,m5))
    print('   ||p5||^2 %.6e eta %.6f  H5 %.6f Delta5 %.6f  H2bound-(1/5)ln(1-eta) %.6f  eta/5 %.6f'%(n2,eta,H5,(H5+math.log(m5))/5,h2bound,eta/5))
# PSD certificate at u1
W=Wmat(u1); c=1/th
ev=np.linalg.eigvalsh(W-c*np.ones((7,7))); print('u1 eig(W-theta^-1 J):',ev)
# naive Fourier bound at .60: (1/N)(lam0^5 + sum_{neg} lam)
for sv in [.56,.58,.60]:
    lam=np.array([1+2*sv*math.cos(2*math.pi*k/7) for k in range(7)])
    lams=np.array([np.prod(lam[[ (i//(7**j))%7 for j in range(5)]]) for i in range(7**5)])
    lb=(lams[0]+lams[lams<0].sum())/7**5
    print('s %.2f Fourier |hatp|<=1 bound: %.6f (neg sum %.1f) ; lam0^5/N %.6f'%(sv,lb,lams[lams<0].sum(),lams[0]/7**5))
    # also bound using sum_{neg}|hatp|^2 <= N-1 -1? trivial: (1/N)(lam0^5 + sum_neg lam) same if |hatp|<=1 individually.