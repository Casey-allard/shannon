import itertools, math, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
# reuse via import without running main
import importlib.util
spec=importlib.util.spec_from_file_location("tm","/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/idel-higher/p1_trace_milp.py")
tm=importlib.util.module_from_spec(spec); spec.loader.exec_module(tm)
M=11
a,T,Q=tm.solve(11,True)
reps=tm.reps; cosrow=tm.cosrow
e1v=2*math.cos(2*math.pi/7); e2v=2*math.cos(4*math.pi/7)
for i,xi in enumerate(reps):
    vals=[M*(1+cosrow(tuple((k*t)%7 for t in xi))@a) for k in (1,2,4)]
    e2=vals[0]*vals[1]+vals[1]*vals[2]+vals[2]*vals[0]; e3=vals[0]*vals[1]*vals[2]
    print(xi,[repr(v) for v in vals])
    print("   e2-round",repr(e2-round(e2)),"e3-round",repr(e3-round(e3)),"e1-round",repr(sum(vals)-round(sum(vals))))
    print("   disc", repr((vals[0]-vals[1])**2*(vals[1]-vals[2])**2*(vals[2]-vals[0])**2))

# check T membership
import importlib.util as iu
spec2=iu.spec_from_file_location("pc2","/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/idel-higher/p1_cpsat_pc2.py")
pc2=iu.module_from_spec(spec2); spec2.loader.exec_module(pc2)
T=pc2.triple_set(11)
def val(e): return e[0]+e[1]*e1v+e[2]*e2v
Tnum=np.array([[val(t[0])/2,val(t[1])/2,val(t[2])/2] for t in T])
for i,xi in enumerate(reps):
    vals=np.array([M*(1+cosrow(tuple((k*t)%7 for t in xi))@a) for k in (1,2,4)])
    dd=np.min(np.abs(Tnum-vals).max(1))
    print(xi,"min max-coord dist to T:",dd)

print("=== field membership ===")
# basis conj evaluation: e1=2cos(2pi/7), e2=2cos(4pi/7); conjugates cyclic (e1,e2)->(e2,-1-e1-e2)->(-1-e1-e2,e1)
def coords(vals):
    e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7); e3=-1-e1-e2
    # matrix rows: value of (1,e1,e2) under identity, sigma2, sigma4
    A=np.array([[1,e1,e2],[1,e2,e3],[1,e3,e1]])
    return np.linalg.solve(A, np.array(vals))
for i,xi in enumerate(reps):
    vals=[M*(1+cosrow(tuple((k*t)%7 for t in xi))@a) for k in (1,2,4)]
    co=coords(vals)
    print(xi,"e-coords",np.round(co,6)," ints?",np.max(np.abs(co-np.round(co)))<1e-6)
