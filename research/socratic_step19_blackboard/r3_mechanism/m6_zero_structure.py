"""r3 m6: does C5^4 have an independent 25-set with (#zeros per word) profile beating the product code?
Product of two (0,0)-Lovasz squares: sum_x C(z_x,2) = 14.  Counting relaxation allows 18.
Maximise sum_x C(z_x,2) over independent 25-sets (CP-SAT); report also sum C(z,3), C(z,4)."""
import itertools, sys
from math import comb
from ortools.sat.python import cp_model
def adj1(a, b): return (a - b) % 5 in (1, 4)
V = list(itertools.product(range(5), repeat=4)); idx = {v: i for i, v in enumerate(V)}
z = [sum(1 for c in v if c == 0) for v in V]
m = cp_model.CpModel(); x = [m.NewBoolVar("") for _ in V]
for base in V:
    m.Add(sum(x[idx[tuple((b + e[k]) % 5 for k, b in enumerate(base))]] for e in itertools.product((0, 1), repeat=4)) <= 1)
m.Add(sum(x) == 25)
# lexicographic objective: maximise sum C(z,2) (second-order), tie-break by C(z,3)
m.Maximize(sum((100 * comb(z[i], 2) + comb(z[i], 3)) * x[i] for i in range(len(V))))
s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = float(sys.argv[1]); s.parameters.num_workers = 8
st = s.Solve(m); S = [V[i] for i in range(len(V)) if s.Value(x[i])]
for a, b in itertools.combinations(S, 2):
    assert any(p != q and not adj1(p, q) for p, q in zip(a, b))
zs = [sum(1 for c in v if c == 0) for v in S]
print(s.StatusName(st), "size", len(S), "sumC2", sum(comb(t, 2) for t in zs), "sumC3", sum(comb(t, 3) for t in zs),
      "sumC4", sum(comb(t, 4) for t in zs), "bound", s.BestObjectiveBound())
print("zero profile", sorted(zs, reverse=True)); print("code", S)
for eps_num, eps_den in [(1, 5), (1, 10), (1, 2)]:
    w = [eps_den + eps_num] + [eps_den] * 4
    tot = sum(w[v[0]] * w[v[1]] * w[v[2]] * w[v[3]] for v in S)
    sq = (w[0] ** 2 + 4 * eps_den ** 2) ** 2
    print(f"weights {w}: code weight {tot}  vs (alpha_w(C5^2))^2 = {sq}")
