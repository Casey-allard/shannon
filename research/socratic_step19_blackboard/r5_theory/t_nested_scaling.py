"""Seat T: loss of pattern closure at m=2, L(f) = theta(base) - theta(G_2)^(1/2), as lights are scaled by f.
H6-type (nested acceptance) vs P*-type (incomparable).  Explicit-word pattern graphs, CLARABEL."""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import t_patgraph as TP
from t_nested_test import theta
def run(name, let, w, E, heavy, light):
    TP.BASES[name] = (let, w, E, heavy, light)
    k = len(let); A1 = np.zeros((k, k), bool)
    for e in E:
        i, j = let.index(e[0]), let.index(e[1]); A1[i, j] = A1[j, i] = True
    t1 = theta(list(w), A1)
    keep, wts, A = TP.build(name, 2, 2)
    t2 = theta(wts, A) ** 0.5
    return t1, t1 - t2
for f in ([1.0, 0.5, 0.25, 0.125, 0.0625] if __name__ == "__main__" else []):
    sc = lambda x: max(1, int(round(x * f * 64)))
    t1, L = run(f"h6f{f}", "BAVHDN", [30 * 64, sc(9), sc(8), sc(8), sc(10), 12 * 64],
                ["BA", "AV", "VH", "HD", "DB", "BN"], "BN", "AVHD")
    t1p, Lp = run(f"psf{f}", "BAVHD", [30 * 64, sc(9), sc(8), sc(8), 28 * 64],
                  ["BA", "AV", "VH", "HD", "DB"], "BD", "AVH")
    print(f"f={f}: H6-type theta={t1/64:.6f} loss/64={L/64:.3e} (rel {L/(t1 - 30*64 - 0):.3e})   "
          f"P*-type theta={t1p/64:.6f} loss/64={Lp/64:.3e}", flush=True)
