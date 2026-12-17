import itertools, math, numpy as np
C10=[(0,2),(1,0),(1,4),(2,2),(3,4),(3,6),(4,1),(5,3),(5,5),(6,0)]
M=10
zeta=np.exp(2j*np.pi/7)
V=list(itertools.product(range(7),repeat=2))
Nhat={xi: abs(sum(zeta**(sum(xi[k]*x[k] for k in range(2))%7) for x in C10))**2 for xi in V}
a={d: sum(1 for x in C10 for y in C10 if tuple((x[i]-y[i])%7 for i in range(2))==d)/M for d in V}
print("a0",a[(0,0)])
for d in [(1,0),(0,1),(1,1),(1,6)]:
    print("a(d)",d,a[d])
# check a_hat = Nhat/M
for xi in V:
    ah=sum(a[d]*zeta**(xi[0]*d[0]+xi[1]*d[1]) for d in V)
    assert abs(ah-Nhat[xi]/M)<1e-9,(xi,ah,Nhat[xi]/M)
print("a_hat=Nhat/M ok")
reps=[(0,1),(1,0),(1,1),(1,2),(1,3),(1,4),(1,5),(1,6)]
for d in [(1,0),(0,1),(1,1),(1,6)]:
    s=0
    for i,xi in enumerate(reps):
        for r in (1,2,4):
            m=(xi[0]*d[0]+xi[1]*d[1])%7
            s+= 2*Nhat[tuple((r*t)%7 for t in xi)]*math.cos(2*math.pi*r*m/7)
    print("d",d,"M^2+sum",M*M+s)
# also check with evec concat consistency: reconstruct triples from T-list e-vecs
