#!/usr/bin/env python3
"""Phase 7 / w4: KKT stationary class, p_H hyperplane family, and KKT-constant cap.

Builds C7^3 and the hyperplane H={x0+2*x1+3*x2=0 mod 7}, |H|=49. For p uniform on H:
  m_H(s) = (1+2 s^3)/49
  E_q[a] = 6 s^3/(1+2 s^3),  Lambda = E_q[a]/3 = 2 s^3/(1+2 s^3)
  n Delta = log(1+2 s^3),  I_q = E_q[a] log s + log(49/(1+2 s^3)).
Verifies KKT (on support equality, off-support >= m) on rational s and computes ratio.
Also evaluates the uniform stationary point (unique full-support stationary for s>u1).
"""
from __future__ import annotations
import itertools, json, math, pathlib
from fractions import Fraction

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "01_kkt_analysis.json"
P = 7
U1 = 1.0 / (2 * math.cos(math.pi / 7))
THETA = 7.0 / (1 + 2 * U1)


def build_W(s, n=3):
    # vertices tuples in lex order
    verts = list(itertools.product(range(P), repeat=n))
    idx = {v: i for i, v in enumerate(verts)}
    N = len(verts)
    W = [[0.0] * N for _ in range(N)]
    for i, x in enumerate(verts):
        for j, y in enumerate(verts):
            a = 0
            ok = True
            for xi, yi in zip(x, y):
                d = (yi - xi) % P
                if d == 0:
                    continue
                if d in (1, P - 1):
                    a += 1
                else:
                    ok = False; break
            if ok:
                W[i][j] = s ** a
    return verts, idx, W


def main():
    n = 3
    verts = list(itertools.product(range(P), repeat=n))
    idx = {v: i for i, v in enumerate(verts)}
    H = [v for v in verts if (v[0] + 2 * v[1] + 3 * v[2]) % P == 0]
    assert len(H) == 49
    Hset = set(H)
    # count weight enumerators of rows x: c_a(x)=#{y in H: W(x,y)=s^a}
    counts = []
    for x in verts:
        c = [0, 0, 0, 0]
        for y in H:
            a = 0; ok = True
            for xi, yi in zip(x, y):
                d = (yi - xi) % P
                if d == 0:
                    continue
                if d in (1, P - 1):
                    a += 1
                else:
                    ok = False; break
            if ok:
                c[a] += 1
        counts.append(c)
    # Check on-support counts all equal; off support patterns
    on_counts = {tuple(counts[idx[x]]) for x in H}
    off_counts = sorted({tuple(counts[i]) for i, x in enumerate(verts) if x not in H})
    out = {"H_size": len(H), "on_support_weight_counts": sorted(on_counts),
           "off_support_weight_count_vectors": off_counts}

    # exact rational checks at selected s
    rational_s = [Fraction(14, 25), Fraction(57, 100), Fraction(29, 50), Fraction(59, 100), Fraction(3, 5)]
    rows = []
    for sf in rational_s:
        s = float(sf)
        m = (1 + 2 * sf ** 3) / 49
        on_vals = {sum(Fraction(c[a]) * sf ** a for a in range(4)) / 49 for c in on_counts}
        off_vals = [sum(Fraction(c[a]) * sf ** a for a in range(4)) / 49 for c in off_counts]
        eq_on = len(on_vals) == 1 and list(on_vals)[0] == m
        min_off = min(off_vals)
        E_a = 6 * sf ** 3 / (1 + 2 * sf ** 3)
        Lambda = E_a / 3
        H_ent = math.log(49)
        L = math.log(49) - math.log(float(1 + 2 * sf ** 3))
        nDelta = math.log(float(1 + 2 * sf ** 3))
        Delta = nDelta / 3
        # exact I_q = E_a log s + L (transcendental in rational s; float labelled)
        Iq = float(E_a) * math.log(s) + L
        ratio = nDelta / Iq
        rows.append({"s": str(sf), "s_float": s, "m_exact": str(m), "m_float": float(m),
                     "on_support_equal_m": bool(eq_on),
                     "off_support_min_slack_exact": str(min_off - m),
                     "off_support_min_slack_float": float(min_off - m),
                     "KKT_valid": bool(eq_on and min_off >= m),
                     "H": H_ent, "Delta": Delta, "Lambda": float(Lambda),
                     "I_q": Iq, "TRMI_ratio": ratio})
        print("p_H", rows[-1]["s"], "m", m, "KKT", rows[-1]["KKT_valid"],
              "slack", float(min_off - m), "ratio", ratio, flush=True)
    out["pH_rows"] = rows

    # at u1: p_H is global minimizer / stationary; ratios from formulas
    s = U1
    m = (1 + 2 * s ** 3) / 49
    E_a = 6 * s ** 3 / (1 + 2 * s ** 3)
    nDelta = math.log(1 + 2 * s ** 3)
    Iq = E_a * math.log(s) + math.log(49 / (1 + 2 * s ** 3))
    out["pH_u1"] = {"s": s, "m": m, "H": math.log(49), "nDelta": nDelta,
                    "Delta": nDelta / 3, "Lambda": E_a / 3, "E_a": E_a,
                    "I_q": Iq, "TRMI_ratio": nDelta / Iq,
                    "theta_minus3_check": abs(m - THETA ** -3),
                    "on_support_all_equal_m": "exact in Q(u1) (prior phase6; numeric check below)"}
    # numeric W p at u1: all states should equal theta^-3
    verts2, idx2, W = build_W(U1, 3)
    p = [0.0] * 343
    for y in H:
        p[idx[y]] = 1.0 / 49
    Wp = [sum(W[i][j] * p[j] for j in range(343)) for i in range(343)]
    max_res = max(abs(v - THETA ** -3) for v in Wp)
    out["pH_u1"]["max_abs_Wp_minus_theta_minus3"] = max_res
    out["pH_u1"]["all_states_equal_m_numeric"] = max_res < 1e-12
    print("pH u1 ratio", out["pH_u1"]["TRMI_ratio"], "Wp residual", max_res, flush=True)

    # dense grid KKT / ratio scan on [u1, .6]
    grid = []
    N = 400
    for i in range(N + 1):
        s = U1 + (0.6 - U1) * i / N
        c_on = on_counts
        m = (1 + 2 * s ** 3) / 49
        c0 = next(iter(on_counts))
        on_val = sum(c0[a] * s ** a for a in range(4)) / 49
        min_off_val = min(sum(c[a] * s ** a for a in range(4)) / 49 for c in off_counts)
        E_a = 6 * s ** 3 / (1 + 2 * s ** 3)
        nd = math.log(1 + 2 * s ** 3)
        Iq = E_a * math.log(s) + math.log(49 / (1 + 2 * s ** 3))
        grid.append((s, min_off_val - m, nd / Iq))
    out["grid"] = {"u1": U1, "s_max": 0.6,
                   "min_off_slack": min(g[1] for g in grid),
                   "min_ratio": min(g[2] for g in grid),
                   "min_ratio_at_s": min(grid, key=lambda g: g[2])[0],
                   "max_ratio": max(g[2] for g in grid),
                   "n_points": len(grid)}

    # uniform stationary point ratios on grid
    uni = []
    for s in [U1 + (0.6 - U1) * i / 100 for i in range(101)]:
        Ln = math.log(7) - math.log(1 + 2 * s)
        Iq1 = Ln + (2 * s / (1 + 2 * s)) * math.log(s)
        uni.append((s, math.log(1 + 2 * s) / Iq1))
    out["uniform_stationary"] = {"min_ratio": min(u[1] for u in uni),
                                 "max_ratio": max(u[1] for u in uni),
                                 "ratio_at_u1": uni[0][1], "ratio_at_06": uni[-1][1]}

    out["known_KKT_summary_from_PodE_phase5_6"] = {
        "sources": "phase5/6 pod_e JSONs and PHASE6_RESULTS.md",
        "n1": {"window_min_ratio": 0.29152725, "where": "s=3/5 saddle; all 127 supports x 11 s exhaustive"},
        "n2": {"window_min_ratio": 0.1636008143118837, "where": "s=3/5 S20 exact rational KKT"},
        "n3": {"window_min_ratio_scanned": 0.15331925, "pstar": 0.14528832953365883,
               "S62": 0.1272978422, "S65": 0.13718986,
               "pH_at_s06": rows[-1]["TRMI_ratio"], "pH_at_u1": out["pH_u1"]["TRMI_ratio"]},
        "outside_window_n2_crystals": {"s_range": [0.70, 0.95], "ratio_range": [0.0607057882406389, 0.06163109338699511]},
        "KKT_universal_constant_cap": out["pH_u1"]["TRMI_ratio"],
        "interpretation": "p_H is boundary KKT (strict slack for s>u1) with ratio -> .093411 as s -> u1+, so no KKT-universal beta > .0934110919 on closed or open window. beta=1/16=.0625 is below cap."
    }
    out["targets"] = {"beta_1_16": 1 / 16, "beta_1_8": 1 / 8,
                      "margin_pH_u1_minus_1_16": out["pH_u1"]["TRMI_ratio"] - 1 / 16,
                      "beta_max_KKT_possible": out["pH_u1"]["TRMI_ratio"]}
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({k: out[k] for k in ("pH_u1", "grid", "uniform_stationary", "targets")}, indent=2)[:2500])
    print("wrote", OUT)


if __name__ == "__main__":
    main()
