import numpy as np, math, json
u1=1/(2*math.cos(math.pi/7))
z=np.load('../../phase1/itgap-proof/minimizers_grid.npz')
for n,s in [(2,u1),(2,.6),(3,u1),(4,u1)]:
    p=z['p%d_%.6f'%(n,s)]
    F=np.fft.fftn(p.reshape((7,)*n)); ab=np.abs(F)**2
    q=ab/ab.sum()
    Hq=float(-(q[q>0]*np.log(q[q>0])).sum())
    Hp=float(-(p[p>0]*np.log(p[p>0])).sum())
    print('n %d s %.4f H(p)=%.5f H(q)=%.5f  nlog7=%.5f  sum=%.5f slack=%.5f'%(n,s,Hp,Hq,n*math.log(7),Hp+Hq,Hp+Hq-n*math.log(7)))
    d=ab.max()/ab.sum(); print('  qmax',d,'h(delta2)+delta2nlog7 bound', -(d*math.log(d)+(1-d)*math.log(1-d))+d*n*math.log(7)+ (1-d)*math.log(7**n-1))
    print('  entropy lower from qmax: nlog7 - Hmax =', n*math.log(7)-(-(d*math.log(d)+(1-d)*math.log(1-d))+d*n*math.log(7)+(1-d)*math.log(7**n-1)))

