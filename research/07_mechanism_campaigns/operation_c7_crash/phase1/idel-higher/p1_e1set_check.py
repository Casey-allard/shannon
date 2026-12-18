import itertools, math, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
import importlib.util as iu
# reuse functions from p1_e1set by importing (it has main guarded)
spec=iu.spec_from_file_location("e1s","p1_e1set.py"); e1s=iu.module_from_spec(spec); spec.loader.exec_module(e1s)
M=11
TV=e1s.Tvals_for(M)
a=e1s.solve_e1restrict(M,TV)
reps=e1s.reps; cosrow=e1s.cosrow
for i,xi in enumerate(reps):
    vals=[M*(1+cosrow(tuple((k*t)%7 for t in xi))@a) for k in (1,2,4)]
    e2=vals[0]*vals[1]+vals[1]*vals[2]+vals[2]*vals[0]; e3=vals[0]*vals[1]*vals[2]
    print(xi,"vals",np.round(vals,4),"e1",round(sum(vals),4),"e2",e2,"e3",e3)
