"""One-step pendant-peeling lemma test:  alpha_w(G x H) == alpha_w(G x Q) + n * alpha_w(G)  for random weighted G?
Q = C5(B,A,V,H,D) weights q, H = Q + pendant N on B with w_B = q_B + n, w_N = n.  (x = strong product)
'<=' is proved (expansion argument). Equality for all G would give PP for every power by induction."""
import itertools, random, sys
from ortools.sat.python import cp_model

def mwis(nv, w, adj):
    m = cp_model.CpModel(); x = [m.NewBoolVar("") for _ in range(nv)]
    for i in range(nv):
        for j in range(i + 1, nv):
            if adj(i, j): m.AddBoolOr([x[i].Not(), x[j].Not()])
    m.Maximize(sum(w[i] * x[i] for i in range(nv)))
    s = cp_model.CpSolver(); s.parameters.num_workers = 8; s.parameters.max_time_in_seconds = 60
    st = s.Solve(m); assert s.StatusName(st) == "OPTIMAL"
    return int(round(s.ObjectiveValue()))

def strong(GV, Gw, Gadj, LV, Lw, Ladj):
    V = [(g, l) for g in range(GV) for l in range(LV)]
    w = [Gw[g] * Lw[l] for g, l in V]
    def adj(i, j):
        (g1, l1), (g2, l2) = V[i], V[j]
        return (g1 == g2 or Gadj(g1, g2)) and (l1 == l2 or Ladj(l1, l2))
    return mwis(len(V), w, adj)

QE = {(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)}            # B=0 A=1 V=2 H=3 D=4
HE = QE | {(0, 5)}                                        # N=5
def mk(E): return lambda a, b: (min(a, b), max(a, b)) in E
if __name__ == "__main__":
    random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    bad = 0
    for trial in range(int(sys.argv[2]) if len(sys.argv) > 2 else 60):
        q = [random.randint(1, 4) for _ in range(5)]; n = random.randint(1, 4)
        wQ = q; wH = [q[0] + n] + q[1:] + [n]
        gv = random.randint(2, 5); p = random.random()
        GE = {(i, j) for i in range(gv) for j in range(i + 1, gv) if random.random() < p}
        Gw = [random.randint(1, 4) for _ in range(gv)]
        if random.random() < 0.3:      # sometimes use G = Q or H itself or C5 with weights
            gv, GE, Gw = 5, QE, [random.randint(1, 4) for _ in range(5)]
        Gadj = mk(GE)
        aG = mwis(gv, Gw, Gadj)
        lhs = strong(gv, Gw, Gadj, 6, wH, mk(HE)); rhs = strong(gv, Gw, Gadj, 5, wQ, mk(QE)) + n * aG
        if lhs != rhs:
            bad += 1; print("MISMATCH", dict(q=q, n=n, gv=gv, GE=sorted(GE), Gw=Gw, lhs=lhs, rhs=rhs), flush=True)
    print("trials done, mismatches:", bad)
