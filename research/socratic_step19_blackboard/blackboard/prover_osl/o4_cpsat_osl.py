"""CP-SAT based OSL checker for G in the class K = {H^a x Q^b} (and arbitrary small G).
Second, independent implementation (does not import o1_mwis).  OSL(G) is n-independent (Lemma O.1),
so we test it with the pendant weight Nbig in the *last* factor only:
  deficit(G) = alpha(G x Q) + Nbig*alpha(G) - alpha(G x H_Nbig).
G itself is built with the true pendant weight n of the class (G's weights depend on n)."""
import itertools, sys, random
from ortools.sat.python import cp_model

QE = {(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)}
def adjL(E, a, b): return a != b and ((a, b) in E or (b, a) in E)
HE = QE | {(0, 5)}

def letters(kind): return range(5) if kind == "Q" else range(6)
def lw(kind, q, n):
    if kind == "Q": return list(q)
    w = list(q) + [n]; w[0] = q[0] + n; return w
def ledges(kind): return QE if kind == "Q" else HE

def product_graph(kinds, q, n):
    """vertices = words; weight = product; adjacency = strong product."""
    Ls = [list(letters(k)) for k in kinds]
    W = [lw(k, q, n) for k in kinds]
    V = list(itertools.product(*Ls))
    w = []
    for v in V:
        p = 1
        for i, l in enumerate(v): p *= W[i][l]
        w.append(p)
    return V, w

def conf(kinds, u, v):
    for i, k in enumerate(kinds):
        if not (u[i] == v[i] or adjL(ledges(k), u[i], v[i])): return False
    return True

def solve(kinds, q, n, tl=600, workers=6, hint=None):
    V, w = product_graph(kinds, q, n)
    m = cp_model.CpModel(); x = [m.NewBoolVar("") for _ in V]
    nv = len(V)
    # edges; add per-coordinate-clique structure via pairwise clauses (fine for <= ~1500 vertices)
    for i in range(nv):
        for j in range(i + 1, nv):
            if conf(kinds, V[i], V[j]): m.AddBoolOr([x[i].Not(), x[j].Not()])
    m.Maximize(sum(w[i] * x[i] for i in range(nv)))
    s = cp_model.CpSolver(); s.parameters.num_workers = 4; s.parameters.max_time_in_seconds = tl
    st = s.Solve(m)
    sel = [V[i] for i in range(nv) if s.Value(x[i])]
    # independent verification of the returned set
    for a in range(len(sel)):
        for b in range(a + 1, len(sel)):
            assert not conf(kinds, sel[a], sel[b])
    return s.StatusName(st), int(round(s.ObjectiveValue())), int(round(s.BestObjectiveBound())), sel

def osl(kindsG, q, n, Nbig=None, tl=600):
    """returns (deficit or None if not all optimal, details)"""
    tot = sum(q) + 1
    sz = 1
    if Nbig is None:
        # Nbig must exceed alpha(GxQ)/1 ... any N works by Lemma O.1, but large N makes the test exact on beta
        Nbig = 10 ** 7
    stG, aG, _, _ = solve(kindsG, q, n, tl)
    # last factor: Q (core) and H with pendant Nbig
    stQ, aQ, bQ, selQ = solve(kindsG + ["Q"], q, n, tl)
    # H factor with Nbig: emulate by temporarily using lw with n=Nbig only on last coordinate
    V, w = product_graph(kindsG + ["H"], q, n)
    # rebuild weights with Nbig on the last coordinate
    WG = [lw(k, q, n) for k in kindsG]; WL = lw("H", q, Nbig)
    m = cp_model.CpModel(); x = [m.NewBoolVar("") for _ in V]; kinds = kindsG + ["H"]
    wt = []
    for v in V:
        p = 1
        for i, l in enumerate(v[:-1]): p *= WG[i][l]
        wt.append(p * WL[v[-1]])
    for i in range(len(V)):
        for j in range(i + 1, len(V)):
            if conf(kinds, V[i], V[j]): m.AddBoolOr([x[i].Not(), x[j].Not()])
    m.Maximize(sum(wt[i] * x[i] for i in range(len(V))))
    s = cp_model.CpSolver(); s.parameters.num_workers = 4; s.parameters.max_time_in_seconds = tl
    stH = s.StatusName(s.Solve(m)); aH = int(round(s.ObjectiveValue()))
    ok = (stG == stQ == stH == "OPTIMAL")
    return (aQ + Nbig * aG - aH if ok else None), dict(aG=aG, aQ=aQ, aH=aH, st=(stG, stQ, stH), selQ=selQ)

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "c5check":   # cross-check the o1 counterexamples with CP-SAT on G = C5
        for Gw, q in [([100, 99, 90, 90, 99], [10, 9, 9, 9, 9]), ([106, 82, 76, 94, 116], [37, 19, 8, 8, 26])]:
            # treat G as a 'Q-kind' factor with weights Gw: G = weighted C5 in cycle order
            V = list(itertools.product(range(5), range(5)))
            def solveG(L, Lw_, E):
                VV = list(itertools.product(range(5), L)); m = cp_model.CpModel(); x = [m.NewBoolVar("") for _ in VV]
                for i in range(len(VV)):
                    for j in range(i + 1, len(VV)):
                        a, b = VV[i], VV[j]
                        if (a[0] == b[0] or adjL(QE, a[0], b[0])) and (a[1] == b[1] or adjL(E, a[1], b[1])):
                            m.AddBoolOr([x[i].Not(), x[j].Not()])
                m.Maximize(sum(Gw[a] * Lw_[l] * x[i] for i, (a, l) in enumerate(VV)))
                s = cp_model.CpSolver(); s.parameters.num_workers = 6; st = s.Solve(m)
                return s.StatusName(st), int(round(s.ObjectiveValue()))
            aG = max(Gw[i] + Gw[(i + 2) % 5] for i in range(5))
            for n in [1, 5, 1000]:
                wH = list(q) + [n]; wH[0] = q[0] + n
                stQ, aQ = solveG(range(5), q, QE); stH, aH = solveG(range(6), wH, HE)
                print("CP-SAT: Gw", Gw, "q", q, "n", n, stQ, stH, "alpha(GxH)=", aH, " alpha(GxQ)+n alpha(G)=", aQ + n * aG,
                      " deficit", aQ + n * aG - aH)
    elif mode == "scanQ2":
        top = int(sys.argv[2]); random.seed(int(sys.argv[3]))
        cnt = 0; bad = 0
        cores = [q for q in itertools.product(range(1, top + 1), repeat=5) if q[0] >= max(q[1:])]
        random.shuffle(cores)
        for q in cores[:int(sys.argv[4])]:
            d, info = osl(["Q", "Q"], list(q), 1, tl=120)
            cnt += 1
            if d is None: print("not closed", q, info["st"]); continue
            if d: bad += 1; print("OSL(Q^2) FAILS q=", q, "deficit", d, info["aQ"], flush=True)
        print("OSL(Q^2) scan: tested", cnt, "failures", bad)
    elif mode == "classK":
        # random B-dominant cores (and the given n) on the small class members
        random.seed(int(sys.argv[2])); trials = int(sys.argv[3]); bad = 0; cnt = 0
        for t in range(trials):
            qB = random.randint(3, 12); q = [qB] + [random.randint(1, qB) for _ in range(4)]
            n = random.randint(1, 15)
            for G in (["H"], ["Q", "H"], ["H", "H"], ["Q", "Q"]):
                d, info = osl(G, q, n, tl=120)
                cnt += 1
                if d is None: print("not closed", q, n, G, info["st"]); continue
                if d: bad += 1; print("OSL FAILS on class member", G, "q", q, "n", n, "deficit", d, flush=True)
        print("class-K scan: tested", cnt, "failures", bad)
    elif mode == "baseR5":
        q = [37, 19, 8, 8, 26]; n = 322
        for G in (["Q"], ["H"], ["Q", "Q"], ["Q", "H"], ["H", "H"]):
            d, info = osl(G, q, n, tl=900)
            print("baseR5 OSL on", G, "deficit", d, info["st"], "alpha(G)", info["aG"], "alpha(GxQ)", info["aQ"], flush=True)
