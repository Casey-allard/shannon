"""Seat T: test the nested-acceptance conjecture for lossless pattern closure, theta(G_m) =? theta(base)^m (m=2,3),
on small custom bases (explicit-word pattern graphs, CLARABEL).  Acceptance set of heavy h = lights adjacent to h."""
import sys, itertools, math
import numpy as np, cvxpy as cp
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import t_patgraph as TP

def theta(wts, A):
    n = len(wts); wm = max(wts); r = np.sqrt(np.array([x / wm for x in wts], float))
    X = cp.Variable((n, n), symmetric=True)
    iu = np.argwhere(np.triu(A, 1))
    cons = [X >> 0, cp.trace(X) == 1] + ([X[iu[:, 0], iu[:, 1]] == 0] if len(iu) else [])
    p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(r, r), X))), cons); p.solve(solver=cp.CLARABEL)
    return p.value * wm

BASES = {
  # name: (letters, weights, edges, heavy, light)
  "nested_XY": ("XYabcde", [50, 45, 3, 2, 2, 2, 2], ["XY", "Xa", "Xb", "Ya", "ab", "bc", "cd", "de", "ea"], "XY", "abcde"),
  "incomp_XY": ("XYabcde", [50, 45, 3, 2, 2, 2, 2], ["XY", "Xa", "Xb", "Yc", "ab", "bc", "cd", "de", "ea"], "XY", "abcde"),
  "H6": ("BAVHDN", [359, 19, 8, 8, 26, 322], ["BA", "AV", "VH", "HD", "DB", "BN"], "BN", "AVHD"),
  "Pstar": ("BAVHD", [359, 19, 8, 8, 348], ["BA", "AV", "VH", "HD", "DB"], "BD", "AVH"),
  "nested2": ("XYabcde", [10, 9, 3, 3, 3, 3, 3], ["XY", "Xa", "Xb", "Ya", "ab", "bc", "cd", "de", "ea"], "XY", "abcde"),
  "incomp2": ("XYabcde", [10, 9, 3, 3, 3, 3, 3], ["XY", "Xa", "Xb", "Yc", "ab", "bc", "cd", "de", "ea"], "XY", "abcde"),
  "nested3": ("XYabcde", [10, 9, 3, 3, 3, 3, 3], ["XY", "Xa", "Ya", "ab", "bc", "cd", "de", "ea"], "XY", "abcde"),
  "incomp3": ("XYabcde", [10, 9, 3, 3, 3, 3, 3], ["XY", "Xa", "Yc", "ab", "bc", "cd", "de", "ea"], "XY", "abcde"),
  "nested4": ("XYabcde", [4, 3, 3, 3, 3, 3, 3], ["XY", "Xa", "Ya", "ab", "bc", "cd", "de", "ea"], "XY", "abcde"),
  "nested5": ("XYabcde", [4, 3, 3, 3, 3, 3, 3], ["XY", "Xa", "Xb", "Ya", "ab", "bc", "cd", "de", "ea"], "XY", "abcde"),
  "incomp4": ("XYabcde", [4, 3, 3, 3, 3, 3, 3], ["XY", "Xa", "Yc", "ab", "bc", "cd", "de", "ea"], "XY", "abcde"),
  "nested6": ("XYabcde", [6, 5, 2, 2, 2, 2, 2], ["XY", "Xa", "Ya", "ab", "bc", "cd", "de", "ea"], "XY", "abcde"),
  "H6_w3": ("BAVHDN", [30, 9, 8, 8, 10, 12], ["BA", "AV", "VH", "HD", "DB", "BN"], "BN", "AVHD"),
  "H6_w2": ("BAVHDN", [100, 7, 5, 4, 9, 80], ["BA", "AV", "VH", "HD", "DB", "BN"], "BN", "AVHD"),
  "P_3": ("BAVHD", [3, 1, 1, 1, 3], ["BA", "AV", "VH", "HD", "DB"], "BD", "AVH"),
}
for name in (sys.argv[1].split(",") if __name__ == "__main__" else []):
    TP.BASES[name] = BASES[name]
    let, w, E, heavy, light = BASES[name]
    k = len(let)
    A1 = np.zeros((k, k), bool)
    for e in E:
        i, j = let.index(e[0]), let.index(e[1]); A1[i, j] = A1[j, i] = True
    t1 = theta(list(w), A1)
    acc = {h: sorted(l for l in light if A1[let.index(h), let.index(l)]) for h in heavy}
    for m in ((2,) if len(sys.argv) < 3 else tuple(int(x) for x in sys.argv[2].split(','))):
        keep, wts, A = TP.build(name, m, m)
        if len(wts) > 260:
            print(f"{name} m={m}: {len(wts)} vertices, skip"); continue
        th = theta(wts, A)
        print(f"{name} acceptance={acc}: theta(base)={t1:.7f}  m={m}: c(m)={th ** (1/m):.7f}  loss={t1 - th ** (1/m):.2e}  (n={len(wts)})", flush=True)
