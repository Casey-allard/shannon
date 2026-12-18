import itertools, math, numpy as np
from scipy.spatial import ConvexHull
zeta=np.exp(2j*np.pi/7)
def comps(M,p=7):
    def rec(rem,k,pref):
        if k==1: yield tuple(pref+[rem]); return
        for a in range(rem+1): yield from rec(rem-a,k-1,pref+[a])
    yield from rec(M,p,[])
def triples_num(M):
    S=set()
    for nn in comps(M):
        vals=tuple(round(abs(sum(nn[a]*zeta**((k*a)%7) for a in range(7)))**2,9) for k in (1,2,4))
        S.add(vals)
    return np.array(sorted(S))
V=list(itertools.product(range(7),repeat=2)); Dreps=[]
for d in V:
    if d==(0,0): continue
    nd=tuple((-x)%7 for x in d)
    if d<nd: Dreps.append(d)
Dset=set(tuple(x%7 for x in dd) for dd in itertools.product([-1,0,1],repeat=2) if dd!=(0,0))
Dr=[j for j,d in enumerate(Dreps) if d in Dset]
print("D reps",[Dreps[j] for j in Dr],"Dr",Dr)
C10=[(0,2),(1,0),(1,4),(2,2),(3,4),(3,6),(4,1),(5,3),(5,5),(6,0)]
M=10
a=np.zeros(24)
for j,d in enumerate(Dreps):
    N=sum(1 for x in C10 for y in C10 if tuple((x[i]-y[i])%7 for i in range(2))==d)
    a[j]=N/M
print("a on D",a[Dr])
reps=[(0,1),(1,0),(1,1),(1,2),(1,3),(1,4),(1,5),(1,6)]
def cosrow(xi):
    return np.array([2*math.cos(2*math.pi*(xi[0]*d[0]+xi[1]*d[1])/7) for d in Dreps])
for i,xi in enumerate(reps):
    vals=[]
    for k in (1,2,4):
        vals.append(M*(1+cosrow(tuple((k*t)%7 for t in xi))@a))
    print(xi,np.round(vals,4))
T=triples_num(M)
print("T has",len(T))
for i,xi in enumerate(reps):
    vals=tuple(round(M*(1+cosrow(tuple((k*t)%7 for t in xi))@a),7) for k in (1,2,4))
    dmin=np.min(np.abs(T-np.array(vals)).max(1)); print(i,"dist to T",dmin)
# check hull equations satisfied by vals of class 0
h=ConvexHull(T); eq=h.equations
print("class0 in hull",np.max(eq[:,:3]@np.array(vals)[None,:].T.T.ravel()+eq[:,3]) if False else None)
vals=np.array([M*(1+cosrow(tuple((k*t)%7 for t in xi))@a) for xi in reps for k in (1,2,4)])
print("max hull violation over triples", max(np.max(eq[:,:3]@vals[3*i:3*i+3].T+eq[:,3]) for i in range(8)))

# rebuild LP matrices here
import importlib.util
spec=importlib.util.spec_from_file_location("cr","/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/idel-higher/p1_convrelax.py")
# just redo manually
T=triples_num(M); hull=ConvexHull(T); eq=hull.equations
triple_rows=[]
for xi in reps:
    for k in (1,2,4):
        triple_rows.append(cosrow(tuple((k*t)%7 for t in xi)))
triple_rows=np.array(triple_rows)
viol=[]
for i in range(8):
    for f in eq:
        row=f[:3] @ triple_rows[3*i:3*i+3]
        rhs=-f[3]-f[:3].sum()
        viol.append(row@a-rhs)
print("max LP violation at 10-code a:",max(viol))
print("a min max",a.min(),a.max())
print("aeq check",a[Dr])

for i in range(2):
    for k in range(3):
        row=triple_rows[3*i+k]
        print("class",i,"k",k,"1+row@a=",1+row@a)
print("expected triple class0", [0.308,0.6431,5.0489])
print("cosrow xi0", np.round(cosrow(reps[0]),3))
print("a", np.round(a,3))
