"""baseR5 m=4: alpha_w(Q^4) (core pentagon) and a long CP-SAT on H6^4 hinted with the
product of two optimal H6^2 codes. PP prediction = 18,181,127,216 + alpha_w(Q^4);
Stage-36 best known alpha_w(H6^4) >= 18,184,225,401 (FEASIBLE)."""
import itertools, math, sys
from ortools.sat.python import cp_model
def solve(n, E, w, mp, tl, hint=None):
    V = list(itertools.product(range(n), repeat=mp)); idx = {v: i for i, v in enumerate(V)}
    m = cp_model.CpModel(); x = [m.NewBoolVar("") for _ in V]
    for combo in itertools.product(sorted(E), repeat=mp):
        m.AddAtMostOne([x[idx[v]] for v in itertools.product(*combo)])
    m.Maximize(sum(math.prod(w[a] for a in v) * x[i] for i, v in enumerate(V)))
    if hint is not None:
        for i, v in enumerate(V): m.AddHint(x[i], v in hint)
    s = cp_model.CpSolver(); s.parameters.num_workers = 12; s.parameters.max_time_in_seconds = tl
    st = s.Solve(m); sel = [V[i] for i in range(len(V)) if s.Value(x[i])]
    Es = set(E) | {(b, a) for a, b in E}
    for a, b in itertools.combinations(sel, 2):
        assert any(p != q and (p, q) not in Es for p, q in zip(a, b))
    return int(round(s.ObjectiveValue())), int(round(s.BestObjectiveBound())), s.StatusName(st), sel
QE = [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)]; wQ = [37, 19, 8, 8, 26]
HE = QE + [(0, 5)]; wH = [359, 19, 8, 8, 26, 322]
vq, uq, sq, _ = solve(5, QE, wQ, 4, int(sys.argv[1]))
pred = 18181127216 + vq
print(f"alpha_w(Q^4) >= {vq} [{sq}, ub {uq}] root {vq**0.25:.5f}; PP prediction alpha_w(H^4) >= {pred} (root {pred**0.25:.5f})", flush=True)
v2, _, _, c2 = solve(6, HE, wH, 2, 60)
hint = {a + b for a in c2 for b in c2}
v4, u4, s4, _ = solve(6, HE, wH, 4, int(sys.argv[2]), hint)
print(f"alpha_w(H^4) >= {v4} [{s4}, ub {u4}] root {v4**0.25:.5f}; vs PP pred {pred}; vs Stage36 18184225401", flush=True)
