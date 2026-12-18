import numpy as np, math
u1=1/(2*math.cos(math.pi/7))
base='/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase3/m1-sp5/'
for name,s in [('dir1',0.60),('sparse500',0.60)]:
    S=np.load(base+'sp5_locmin_%s_S.npy'%name); v=np.load(base+'sp5_locmin_%s.npy'%name); p=v/v.sum()
    digs=np.array(np.unravel_index(S,(7,)*5)).T
    d=np.abs(digs[:,None,:]-digs[None,:,:]); d=np.minimum(d,7-d)
    mask=(d<=1).all(2); a=(d==1).sum(2); W=np.where(mask,s**a,0.0)
    m=float(p@W@p); h=(W*a)@p/m; E=float(p@h); uu=h-E
    varh=float(p@(uu*uu)); Kuu=float((p*uu)@(W@(p*uu)))/m
    Q=(p[:,None]*p[None,:]*W)/m; VE=float((Q*a*a).sum())-E*E-E
    print(name,'E',E,'VE',VE,'varh',varh,'Kuu',Kuu,'Kuu/varh',Kuu/varh)
    print('   CS condition: 2 varh^2/Kuu = %.5f vs VE %.5f -> ratio %.3f'%(2*varh**2/Kuu,VE,2*varh**2/Kuu/VE))
    print('   Markov sufficient: 2varh=%.5f vs VE %.5f ratio %.3f'%(2*varh,VE,2*varh/VE))
    # decomposition cond and E
    print('   cond',VE+E-varh,'E',E,'E-cond',E-(VE+E-varh))
