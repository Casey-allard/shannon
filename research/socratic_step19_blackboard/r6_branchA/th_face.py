"""TH(G) max-face probe.
S(G) = {x/theta : x in TH(G), sum x = theta}.  By Lemma A1.2, S(G) is exactly the set of
maximisers of Lambda(G, .) = H(q) + max_{x in TH} sum q log x.  We probe whether S(G) is the
single point U (uniform) by maximising / minimising x_{v0} over {x in TH(G): sum x >= theta - eps}.
TH(G) = {diag(Y)[1:] : Y psd (N+1)x(N+1), Y00 = 1, Y0v = Yvv, Yuv = 0 for uv in E}.
"""
import sys
import json
import numpy as np
import cvxpy as cp
from graphs import cycle, complement, strong, g27_meeting


def th_problem(A):
    N = A.shape[0]
    Y = cp.Variable((N + 1, N + 1), symmetric=True)
    cons = [Y >> 0, Y[0, 0] == 1]
    cons += [Y[0, v + 1] == Y[v + 1, v + 1] for v in range(N)]
    iu, ju = np.nonzero(np.triu(A, 1))
    cons += [Y[i + 1, j + 1] == 0 for i, j in zip(iu, ju)]
    x = cp.hstack([Y[v + 1, v + 1] for v in range(N)])
    return Y, x, cons


def theta(A, solver="CLARABEL"):
    Y, x, cons = th_problem(A)
    p = cp.Problem(cp.Maximize(cp.sum(x)), cons)
    p.solve(solver=solver)
    return p.value, np.array(x.value).ravel()


def face_probe(A, th, eps, v0=0, solver="CLARABEL"):
    out = {}
    for sense in ("max", "min"):
        Y, x, cons = th_problem(A)
        cons = cons + [cp.sum(x) >= th - eps]
        obj = cp.Maximize(x[v0]) if sense == "max" else cp.Minimize(x[v0])
        p = cp.Problem(obj, cons)
        import warnings
        try:
            p.solve(solver=solver)
            out[sense] = float(p.value)
        except UserWarning:
            out[sense] = float("nan")
    return out


if __name__ == "__main__":
    C5, C7 = cycle(5), cycle(7)
    graphs = {
        "C5": C5, "C7": C7, "C7bar": complement(C7),
        "C5xC5": strong(C5, C5), "C7xC7": strong(C7, C7),
        "C7barxC7bar": strong(complement(C7), complement(C7)),
        "G27": g27_meeting(), "S27": complement(g27_meeting()),
    }
    which = sys.argv[1:] or list(graphs)
    res = {}
    for name in which:
        A = graphs[name]
        N = A.shape[0]
        th, x = theta(A)
        row = {"N": N, "theta": th, "uniform_x": th / N, "probes": {}}
        for eps in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
            pr = face_probe(A, th, eps)
            row["probes"][str(eps)] = pr
            print(name, N, f"theta={th:.9f}", f"eps={eps:g}", f"max x0={pr['max']:.6f}",
                  f"min x0={pr['min']:.6f}", f"unif={th/N:.6f}", flush=True)
        res[name] = row
    with open("th_face_" + "_".join(which) + ".json", "w") as f:
        json.dump(res, f, indent=1)
