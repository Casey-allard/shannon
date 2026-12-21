#!/usr/bin/env python3
"""Round-2 d=6: exact single-relocation variance-minimization descent from START M=1120.

Fields: B_I(x)=(1_I*K_box^{⊗6})(x) and c1-weighted Lovasz field
L_I(x)=(1_I*W^{⊗6})(x), W=delta_0+c1(delta_1+delta_{-1}), c1=1/(2 cos(pi/7)).
Enumerates all admissible single-point relocations keeping 0-conflict M=1120 and
does greedy steepest descent on Var(L) and separately on Var(B).
"""
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R2 = HERE.parents[1]
START = R2 / "START_d6_M1120.json"
D = 6
N = 7 ** D
C1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
SHIFTS = [tuple(int(v) for v in s) for s in np.ndindex((3,) * D)]
SHIFTS = [tuple(v - 1 for v in s) for s in SHIFTS]
POW7 = np.array([7 ** (D - 1 - i) for i in range(D)], dtype=np.int64)
SHIFT_ARR = np.array([tuple(v - 1 for v in s) for s in np.ndindex((3,) * D)], dtype=np.int64)
WFLAT = np.array([C1 ** int(np.count_nonzero(s)) for s in SHIFT_ARR], dtype=np.float64)
TAPS_W = {-1: C1, 0: 1.0, 1: C1}
TAPS_W2 = {-2: C1 * C1, -1: 2 * C1, 0: 1 + 2 * C1 * C1, 1: 2 * C1, 2: C1 * C1}
TAPS_K2 = {-2: 1.0, -1: 2.0, 0: 3.0, 1: 2.0, 2: 1.0}
W2_1D = {0: 1 + 2 * C1 * C1, 1: 2 * C1, 6: 2 * C1, 2: C1 * C1, 5: C1 * C1}
K2_1D = {0: 3.0, 1: 2.0, 6: 2.0, 2: 1.0, 5: 1.0}
A_W = float((WFLAT ** 2).sum())
A_K = float(len(SHIFTS))


def load_start():
    obj = json.loads(START.read_text())
    return [tuple(int(v) for v in p) for p in obj["points"]]


def flat_of(p):
    return int(np.array(p, dtype=np.int64) @ POW7)


def coord_of(flat):
    out = [0] * D
    for i in range(D - 1, -1, -1):
        out[i] = flat % 7
        flat //= 7
    return tuple(out)


def conv_taps(Y, taps):
    Z = Y.astype(np.float64).copy()
    for ax in range(D):
        out = np.zeros_like(Z)
        for off, w in taps.items():
            if off == 0:
                out += w * Z
            else:
                out += w * np.roll(Z, off, axis=ax)
        Z = out
    return Z


def neighbour_flats(p):
    return ((np.array(p, dtype=np.int64) + SHIFT_ARR) % 7) @ POW7


def initial_arrays(pts):
    Xn = np.zeros((7,) * D, dtype=np.float64)
    Bf = np.zeros(N, dtype=np.int64)
    for p in pts:
        Xn[p] = 1.0
        Bf[neighbour_flats(p)] += 1
    return Xn, Bf


def run(pts, target, max_steps):
    pts_cur = set(pts)
    M = len(pts_cur)
    Xn, Bf = initial_arrays(pts_cur)
    Lc = conv_taps(Xn, TAPS_W)
    Cc = conv_taps(Xn, TAPS_W2) if target == "L" else None
    CBc = conv_taps(Xn, TAPS_K2) if target == "B" else None
    mean_L = M * (1 + 2 * C1) ** D / N
    mean_B = M * 3 ** D / N
    S2L = float((Lc * Lc).sum())
    S2B = int((Bf.astype(np.int64) ** 2).sum())
    trace = [{"step": 0, "S2_L": S2L, "Var_L": S2L / N - mean_L ** 2,
              "S2_B": S2B, "Var_B": S2B / N - mean_B ** 2}]
    insertable_events = []
    for step in range(1, max_steps + 1):
        ins = np.flatnonzero(Bf == 0)
        if len(ins) > 0:
            insertable_events.append({"step": step, "count": int(len(ins)),
                                      "points": [list(coord_of(int(i))) for i in ins[:50]]})
            break
        cands = []
        cur_list = list(pts_cur)
        for p in cur_list:
            nb = neighbour_flats(p)
            sel = nb[Bf[nb] == 1]
            for f in sel:
                x = coord_of(int(f))
                if x != p and x not in pts_cur:
                    cands.append((p, x))
        if not cands:
            break
        best = None
        for (p, q) in cands:
            pf, qf = flat_of(p), flat_of(q)
            diff = tuple((q[i] - p[i]) % 7 for i in range(D))
            if target == "L":
                W2diff = 1.0
                for v in diff:
                    W2diff *= W2_1D.get(v, 0.0)
                dS2 = 2.0 * (Cc.ravel()[qf] - Cc.ravel()[pf]) + 2.0 * (A_W - W2diff)
            else:
                K2diff = 1.0
                for v in diff:
                    K2diff *= K2_1D.get(v, 0.0)
                dS2 = 2.0 * (CBc.ravel()[qf] - CBc.ravel()[pf]) + 2.0 * (A_K - K2diff)
            if dS2 < -1e-12 and (best is None or dS2 < best[0]):
                best = (dS2, p, q)
        if best is None:
            break
        dS2, p, q = best
        pts_cur.remove(p)
        pts_cur.add(q)
        Xn[p] = 0.0
        Xn[q] = 1.0
        pnb = neighbour_flats(p)
        qnb = neighbour_flats(q)
        Lc.ravel()[qnb] += WFLAT
        Lc.ravel()[pnb] -= WFLAT
        Bf[qnb] += 1
        Bf[pnb] -= 1
        if target == "L":
            Cc = conv_taps(Xn, TAPS_W2)
        else:
            CBc = conv_taps(Xn, TAPS_K2)
        S2L = float((Lc * Lc).sum())
        S2B = int((Bf.astype(np.int64) ** 2).sum())
        actual_L = S2L - trace[-1]["S2_L"]
        if target == "L" and abs(actual_L - dS2) > 1e-6 * max(1.0, abs(dS2)):
            raise RuntimeError(f"delta mismatch step {step}: actual {actual_L} formula {dS2}")
        trace.append({"step": step, "move": [list(p), list(q)], "dS2": float(dS2),
                      "S2_L": S2L, "Var_L": S2L / N - mean_L ** 2,
                      "S2_B": S2B, "Var_B": S2B / N - mean_B ** 2})
    return {"target": target, "steps": len(trace) - 1,
            "initial": {"Var_L": trace[0]["Var_L"], "Var_B": trace[0]["Var_B"]},
            "final": {"Var_L": trace[-1]["Var_L"], "Var_B": trace[-1]["Var_B"]},
            "insertable_events": insertable_events,
            "final_pts": [list(t) for t in sorted(pts_cur)],
            "trace": trace}


def main():
    pts = load_start()
    M = len(pts)
    Xn, Bf = initial_arrays(pts)
    L = conv_taps(Xn, TAPS_W)
    mean_L = M * (1 + 2 * C1) ** D / N
    mean_B = M * 3 ** D / N
    out = {"c1": C1, "seed_M": M, "N": N,
           "initial_Var_L": float((L * L).sum() / N - mean_L ** 2),
           "initial_Var_B": float((Bf.astype(np.float64) ** 2).sum() / N - mean_B ** 2),
           "integer_var_B_floor": float((mean_B - math.floor(mean_B)) * (math.ceil(mean_B) - mean_B))}
    resL = run(pts, "L", 300)
    resB = run(pts, "B", 300)
    out["descent_target_L"] = {k: v for k, v in resL.items() if k != "final_pts"}
    out["descent_target_B"] = {k: v for k, v in resB.items() if k != "final_pts"}
    for name, res in (("L", resL), ("B", resB)):
        (HERE / f"intermediate_r2_descent_{name}_M{M}.txt").write_text(
            "\n".join(" ".join(map(str, p)) for p in res["final_pts"]) + "\n")
    (HERE / "output_d6_variance_moves.json").write_text(json.dumps(out, indent=1))
    lines = []
    lines.append("Round-2 d=6 variance-minimization single-relocation descent (START M=1120)")
    lines.append("=" * 70)
    lines.append(f"initial Var(L)={out['initial_Var_L']:.12f}, Var(B)={out['initial_Var_B']:.12f}")
    lines.append(f"integer Var(B) floor for mean {mean_B:.6f}: {out['integer_var_B_floor']:.9f}")
    for key in ("descent_target_L", "descent_target_B"):
        r = out[key]
        lines.append(f"[{key}] steps={r['steps']} initial Var_L={r['initial']['Var_L']:.12f} "
                     f"final Var_L={r['final']['Var_L']:.12f} final Var_B={r['final']['Var_B']:.12f} "
                     f"insertable_events={len(r['insertable_events'])}")
        for t in r["trace"]:
            lines.append(f"  step {t['step']}: dS2={t.get('dS2')} Var_L={t['Var_L']:.12f} Var_B={t['Var_B']:.12f}")
    text = "\n".join(lines) + "\n"
    (HERE / "output_d6_variance_moves.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
