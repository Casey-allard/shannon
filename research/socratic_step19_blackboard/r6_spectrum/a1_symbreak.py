"""A1 (C7bar^3 <= 2 C5^2 ⊔ K1) in the shadow formulation with SOUND symmetry breaking:
 (S1) the K1 fibre is a clique of C7bar^3, contained in a maximal clique I1 x I2 x I3 (I_j maximal
      independent sets of C7, all rotations of {0,2,4}); enlarging the K1 fibre to the full box keeps a
      solution valid, and Aut(C7bar^3) ⊇ (Z7)^3 maps any such box to {0,2,4}^3. So WLOG K-box = {0,2,4}^3.
 (S2) the point (1,1,1) ∉ K-box is covered by some copy c at some t; swapping copies and translating C5^2
      (automorphisms of the target) WLOG c = 0, t = (0,0).
Remaining: cover the 316 points of Z7^3 minus {0,2,4}^3 with the 2 copies.
Usage: a1_symbreak.py cpsat WORKERS TLIM   |   a1_symbreak.py cnf out.cnf
"""
import itertools, json, sys, time

NB = 7
def c7adj(i, k):
    return (i - k) % 7 in (1, 6)
# target: 2 copies of C5 x C5 (closeness: both coords differ by <= 1 mod 5)
T = [(c, a, b) for c in range(2) for a in range(5) for b in range(5)]
def close(x, y):
    return x[0] == y[0] and (x[1] - y[1]) % 5 in (0, 1, 4) and (x[2] - y[2]) % 5 in (0, 1, 4)
PAIRS = [(i, j) for i in range(len(T)) for j in range(i, len(T)) if close(T[i], T[j])]
KBOX = set(itertools.product((0, 2, 4), repeat=3))
PTS = [p for p in itertools.product(range(NB), repeat=3) if p not in KBOX]
T0 = T.index((0, 0, 0))
P0 = (1, 1, 1)

def build_cnf(path):
    sv = lambda t, j, i: 1 + (t * 3 + j) * NB + i
    nS = len(T) * 3 * NB
    cls = []
    for (t, u) in PAIRS:
        for j in range(3):
            for i in range(NB):
                for k in range(NB):
                    if c7adj(i, k) and (t != u or i < k):
                        cls.append([-sv(t, j, i), -sv(u, j, k)])
    yv = lambda pi, t: nS + 1 + pi * len(T) + t
    for pi, p in enumerate(PTS):
        cls.append([yv(pi, t) for t in range(len(T))])
        for t in range(len(T)):
            for j in range(3):
                cls.append([-yv(pi, t), sv(t, j, p[j])])
    # (S2)
    for j in range(3):
        cls.append([sv(T0, j, P0[j])])
    nv = nS + len(PTS) * len(T)
    with open(path, "w") as fh:
        fh.write(f"p cnf {nv} {len(cls)}\n")
        for c in cls:
            fh.write(" ".join(map(str, c)) + " 0\n")
    print(json.dumps({"vars": nv, "clauses": len(cls), "points": len(PTS)}))

def cpsat(workers, tlim):
    from ortools.sat.python import cp_model
    m = cp_model.CpModel()
    s = [[[m.NewBoolVar("") for i in range(NB)] for j in range(3)] for t in range(len(T))]
    for (t, u) in PAIRS:
        for j in range(3):
            for i in range(NB):
                for k in range(NB):
                    if c7adj(i, k) and (t != u or i < k):
                        m.AddBoolOr([s[t][j][i].Not(), s[u][j][k].Not()])
    for p in PTS:
        ys = []
        for t in range(len(T)):
            y = m.NewBoolVar("")
            for j in range(3):
                m.AddImplication(y, s[t][j][p[j]])
            ys.append(y)
        m.AddBoolOr(ys)
    for j in range(3):
        m.Add(s[T0][j][P0[j]] == 1)
    sol = cp_model.CpSolver()
    sol.parameters.num_workers = workers
    sol.parameters.max_time_in_seconds = tlim
    t0 = time.time()
    st = sol.Solve(m)
    res = {"status": sol.StatusName(st), "seconds": round(time.time() - t0, 1)}
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sig = [[[i for i in range(NB) if sol.Value(s[t][j][i])] for j in range(3)] for t in range(len(T))]
        wit = []
        for p in itertools.product(range(NB), repeat=3):
            if p in KBOX:
                wit.append([[0, 0, list(p)], [1, 0, []]])
            else:
                t = next(t for t in range(len(T)) if all(p[j] in sig[t][j] for j in range(3)))
                wit.append([[0, 0, list(p)], [0, T[t][0], [T[t][1], T[t][2]]]])
        spec = {"left": [{"mult": 1, "factors": ["C7bar"] * 3}],
                "right": [{"mult": 2, "factors": ["C5", "C5"]}, {"mult": 1, "factors": []}]}
        with open("witnesses/A1_symbreak.json", "w") as fh:
            json.dump({"spec": spec, "witness": wit, "shadows": sig}, fh)
        res["witness_file"] = "witnesses/A1_symbreak.json"
    print(json.dumps(res), flush=True)

if __name__ == "__main__":
    if sys.argv[1] == "cnf":
        build_cnf(sys.argv[2])
    else:
        cpsat(int(sys.argv[2]), float(sys.argv[3]))
