"""Wedge A Cycle 2 (A-C2.1): integer marginal relaxations of Case III for alpha(C_7^4) <= 111.

Case III: I subset Z_7^4, |I| = 112, every one of the 28 axis-slices has exactly 16 points.
Relaxation R3 (3-D fibre IP): T(a,b,c) = |{x3 : (a,b,c,x3) in I}|, integer in [0,3];
   every cyclic 2x2x2 box of T sums to <= 3  (points over a box are pairwise adjacent in coords 0..2,
   so their x3 values form an independent set of C_7, size <= 3);
   axis-slice sums of T along axes 0,1,2 all equal 16.
Optionally choose which 3 of the 4 coordinates are kept (all choices are equivalent by symmetry).
Usage: wa_c2_fiber_ip.py [timelimit] [workers]"""
import sys, itertools, time, json, os
from ortools.sat.python import cp_model

tl = float(sys.argv[1]) if len(sys.argv) > 1 else 50
wk = int(sys.argv[2]) if len(sys.argv) > 2 else 16
n = 7
m = cp_model.CpModel()
T = {v: m.NewIntVar(0, 3, f't{v}') for v in itertools.product(range(n), repeat=3)}
for v in T:
    m.Add(sum(T[tuple((v[i] + e[i]) % n for i in range(3))] for e in itertools.product((0, 1), repeat=3)) <= 3)
for ax in range(3):
    for c in range(n):
        m.Add(sum(T[v] for v in T if v[ax] == c) == 16)
# symmetry breaking (translation): none needed for feasibility; keep model pure.
s = cp_model.CpSolver()
s.parameters.max_time_in_seconds = tl
s.parameters.num_workers = wk
t0 = time.time()
st = s.Solve(m)
res = dict(model='R3_fiber_IP_caseIII', status=s.StatusName(st), secs=round(time.time() - t0, 2))
if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
    res['T'] = {''.join(map(str, v)): int(s.Value(T[v])) for v in T}
print(json.dumps({k: v for k, v in res.items() if k != 'T'}))
od = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out')
os.makedirs(od, exist_ok=True)
json.dump(res, open(os.path.join(od, 'c2_fiber_ip.json'), 'w'))
