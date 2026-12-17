import numpy as np, math, json
u1=1/(2*math.cos(math.pi/7)); th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
z=np.load('../../phase1/itgap-proof/minimizers_grid.npz')
def applyW(p,s,n):
    q=p.reshape((7,)*n); W=np.eye(7)+s*A
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()
print("H2-bound / eta-related table")
for n in [1,2,3,4]:
  for s in [u1,.56,.58,.60]:
    p=z['p%d_%.6f'%(n,s)]; v=z['v%d_%.6f'%(n,s)]
    m,H,D,lam=map(float,v[:4]); c0=float((p*p).sum()); eta=1-c0/m
    h2b=-math.log(1-eta)/n if eta<1 else 99
    print('n=%d s=%.4f D=%.5f eta=%.5f eta/n=%.5f H2b=%.5f'%(n,s,D,eta,eta/n,h2b))
# a_x distribution
for n,s in [(2,.6),(2,u1)]:
    p=z['p%d_%.6f'%(n,s)]; v=z['v%d_%.6f'%(n,s)]; m=float(v[0])
    Wp=applyW(p,s,n); supp=p>1e-12
    a=1-p[supp]/m
    print('n',n,'s',s,'a stats min/mean/max',a.min(), (p[supp]*a).sum(), a.max())
    print('  a values sorted', np.round(np.sort(a),4))
    print('  m*a (neighbors)', np.round(np.sort(m*a),5))
# integral quantities from stored grid via Simpson-ish
D=json.load(open('../../phase1/itgap-proof/itgap_numbers_numeric.json'))
for n in [1,2,3,4]:
    rows=D[str(n)]
    ss=np.array([r['s'] for r in rows]); lam=np.array([r['Lambda'] for r in rows]); de=np.array([r['Delta'] for r in rows])
    # integrate over [u1,.6] by trapezoid using points up to .6 (append interpolation not needed)
    mask=ss<=0.6000001
    s2=ss[mask]; l2=lam[mask]; d2=de[mask]
    IL=np.trapezoid(l2/s2,s2); ID=np.trapezoid(d2/s2,s2)
    print('n',n,'int_Lambda(u1,.6)=%.6f int_Delta=%.6f  total I=%.6f'%(IL,ID,math.log(th)-math.log([3,math.sqrt(10),33**(1/3),108**.25][n-1])))
print('I1,I2,I3,I4', [math.log(th)-math.log([3,math.sqrt(10),33**(1/3),108**.25][n-1]) for n in [1,2,3,4]])

