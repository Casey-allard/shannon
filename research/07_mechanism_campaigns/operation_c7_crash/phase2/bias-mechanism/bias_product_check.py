import numpy as np, itertools

def load_optima():
    C=[]
    for line in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt'):
        v=[int(t) for t in line.split()]
        C.append(tuple((t//7, t%7) for t in v))
    return C

def fourier(points, n):
    M=len(points); out=np.zeros(7**n, dtype=complex)
    w=np.exp(2j*np.pi/7)
    pts=np.array(points) % 7
    for idx, ell in enumerate(itertools.product(range(7), repeat=n)):
        if idx==0: continue
        vals=(pts @ np.array(ell)) % 7
        out[idx]=np.sum(w**vals)/M
    return out

C=load_optima()
print('n optima', len(C), 'first', C[0])
abshat=np.abs(fourier(C[0],2))
print('M_all d2', abshat.max(), 'argmax', np.unravel_index(abshat.argmax(), abshat.shape))
for ii in np.argsort(abshat)[::-1][:6]:
    print(' top', np.unravel_index(ii, (7,7)), abshat[ii])
mask=np.array([not (0 in e) for e in itertools.product(range(7), repeat=2)])
el=[e for e,m in zip(itertools.product(range(7), repeat=2), mask) if m]
print('M_prim d2', abshat[mask].max(), 'argmax', el[int(abshat[mask].argmax())])
prod=[(a[0],a[1],b[0],b[1]) for a in C[0] for b in C[0]]
print('|CxC|=',len(prod))
ap=np.abs(fourier(prod,4))
print('M_all CxC', ap.max(), 'argmax', np.unravel_index(ap.argmax(), (7,7,7,7)))
mask4=np.array([all(t!=0 for t in e) for e in itertools.product(range(7), repeat=4)])
print('M_prim CxC', ap[mask4].max())
print('M_all(C)=',abshat.max(),'M_prim(C)=',abshat[mask].max(), 'squares', abshat.max()**2, abshat[mask].max()**2)
print('does M_all(CxC)==M_all(C)?', np.isclose(ap.max(), abshat.max()))
ell=np.unravel_index(abshat.argmax(), (7,7))
vals=[ (int(np.dot(ell,x)))%7 for x in C[0]]
print('level counts top ell', ell, np.bincount(vals, minlength=7))