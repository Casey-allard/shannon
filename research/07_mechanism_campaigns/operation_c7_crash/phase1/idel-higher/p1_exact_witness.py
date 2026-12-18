from fractions import Fraction as Fr
import itertools, math, numpy as np
import importlib.util as iu

spec=iu.spec_from_file_location("tm","p1_trace_milp.py"); tm=iu.module_from_spec(spec); spec.loader.exec_module(tm)
M=11
a,T,Q=tm.solve(11,True)
reps=tm.reps; cosrow=tm.cosrow
V=[]
for i,xi in enumerate(reps):
    V.append([M*(1+cosrow(tuple((k*t)%7 for t in xi))@a) for k in (1,2,4)])

# monomial basis 1,x,x^2 with x^3 = -x^2+2x+1
def mul(u,v):
    c=[Fr(0)]*5
    for i in range(3):
        for j in range(3): c[i+j]+=u[i]*v[j]
    for deg in (4,3):
        co=c[deg]
        if co:
            c[deg]=Fr(0); c[deg-1]+=-co; c[deg-2]+=2*co; c[deg-3]+=co
    return (c[0],c[1],c[2])
def add(u,v): return tuple(u[i]+v[i] for i in range(3))
def scal(u,s): return tuple(x*s for x in u)
ONE=(Fr(1),Fr(0),Fr(0)); X=(Fr(0),Fr(1),Fr(0)); XSQ=(Fr(0),Fr(0),Fr(1))
E1=X; E2=add(XSQ,scal(ONE,-2)); E3=add(add(ONE,scal(X,-1)),scal(XSQ,-1))
em={0:add(X,scal(X,0)),1:E1,2:E2,3:E3,4:E3,5:E2,6:E1}
em[0]=scal(ONE,2)
e1n=2*math.cos(2*math.pi/7); e2n=2*math.cos(4*math.pi/7); e3n=2*math.cos(6*math.pi/7)
def ev(u): return float(u[0])+float(u[1])*e1n+float(u[2])*e1n*e1n
for m in range(7): assert abs(ev(em[m])-2*math.cos(2*math.pi*m/7))<1e-9,(m,ev(em[m]))

roots=[e1n,e2n,e3n]
eco=[]
for i in range(8):
    A=np.array([[1,r,r*r-2] for r in roots])
    co=np.linalg.solve(A, np.array(V[i]))
    coi=[int(round(x)) for x in co]
    # convert e-basis (a,b,c) -> monomial (a-2c, b, c)
    al=(Fr(coi[0]-2*coi[2]),Fr(coi[1]),Fr(coi[2]))
    eco.append(al)
    assert abs(ev(al)-V[i][0])<1e-6

def apply_auto(u, r):
    g=[E1,E2,E3][r]
    g2=add(mul(g,g),scal(ONE,-2))  # wait: g2 should serve for coefficient c of e2? see below
    # u = a + b*x + c*x^2 ; automorphism x->g: a + b g + c g^2
    g2=mul(g,g)
    return add(add(scal(ONE,u[0]),scal(g,u[1])),scal(g2,u[2]))

for i in range(8):
    for r in range(3):
        ar=apply_auto(eco[i],r)
        assert abs(ev(ar)-V[i][r])<1e-6,(i,r,ev(ar),V[i][r])
print("automorphism check ok")

Dset=set(tuple(x%7 for x in dd) for dd in itertools.product([-1,0,1],repeat=2) if dd!=(0,0))
bad=0
for d in itertools.product(range(7),repeat=2):
    s=scal(ONE,M*M)  # monomial tuple for M^2
    for i,xi in enumerate(reps):
        mm=(xi[0]*d[0]+xi[1]*d[1])%7
        for r,rk in enumerate((1,2,4)):
            lam=apply_auto(eco[i],r)
            s=add(s, mul(lam, em[(rk*mm)%7]))
    s=scal(s,Fr(1,49*M))
    v=ev(s)
    if d in Dset and abs(v)>1e-8: bad+=1; print("NONZERO on D",d,v)
    if v<-1e-9 or v>1+1e-9: print("OUT",d,v)
    if d==(0,0): print("a(0)=",v)
print("bad on D",bad)

for i in range(8):
    al=eco[i]
    s=add(add(apply_auto(al,0),apply_auto(al,1)),apply_auto(al,2))
    e2x=add(add(mul(apply_auto(al,0),apply_auto(al,1)),mul(apply_auto(al,1),apply_auto(al,2))),mul(apply_auto(al,2),apply_auto(al,0)))
    e3x=mul(mul(apply_auto(al,0),apply_auto(al,1)),apply_auto(al,2))
    print(i,"trace",round(ev(s)),"e2",round(ev(e2x)),"e3",round(ev(e3x)),"coords tr",s)