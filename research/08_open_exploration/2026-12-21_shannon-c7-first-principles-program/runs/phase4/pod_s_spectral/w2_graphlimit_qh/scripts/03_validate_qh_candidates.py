#!/usr/bin/env python3
"""Validate the Q-LP extremal reflexive monomials.

Evaluates all LP candidates on calibration graphs, random connected graphs, and
disconnected graphs (where alpha is additive but reflexive densities are not
multiplicative), and searches for cohomomorphism-monotonicity violations.

Outputs: outputs/03_validate_qh_candidates.json
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[3] / "phase2/pod_s_spectral/w2_closure_hypotheses/scripts"))
import qh_lib
import reflexive_lib as RL

OUT = HERE.parent / "outputs"
THETA_C7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
THETA_Q = THETA_C7**3 / 7


def build_Fs():
    return RL.connected_up_to5() + [RL.cycle(6), RL.cycle(7), RL.cycle(8), RL.cycle(9), RL.path(6), RL.path(7), RL.path(8)]


def evaluate(e, Fs, G):
    n = G.shape[0]
    M = np.eye(n, dtype=int) + G
    val = 0.0
    for ef, F in zip(e, Fs):
        if abs(ef) < 1e-15:
            continue
        h = RL.hom_reflexive(F, M)
        val += ef * (math.log(h) - F.shape[0] * math.log(n))
    return math.exp(val)


def hom_exists(A, B):
    na, nb = A.shape[0], B.shape[0]
    adjB = [set(np.flatnonzero(B[i]).tolist()) for i in range(nb)]
    order = sorted(range(na), key=lambda v: -int(A[v].sum()))
    assign = {}

    def bt(idx):
        if idx == len(order):
            return True
        v = order[idx]
        for w in range(nb):
            ok = True
            for u in order[:idx]:
                if A[v, u] and w not in adjB[assign[u]]:
                    ok = False
                    break
            if ok:
                assign[v] = w
                if bt(idx + 1):
                    return True
                del assign[v]
        return False

    return bt(0)


def disconnect(A, B):
    n, m = A.shape[0], B.shape[0]
    C = np.zeros((n + m, n + m), dtype=int)
    C[:n, :n] = A
    C[n:, n:] = B
    return C


def main():
    res = {}
    Fs = build_Fs()
    d = json.load(open(OUT / "02_qh_monomial_lp.json"))
    lead_full = [0.0] * len(Fs)
    for idx, val in zip(d["lead_F_indices"], d["lead_F_thetaLoTrue"]["e"]):
        lead_full[idx] = val
    cands = {
        "lead_F": lead_full,
        "small_F": d["small_F_thetaLoTrue"]["e"],
        "extended_F": d["extended_F_thetaLoTrue"]["e"],
        "extended_F_noThetaLo": d["extended_F_thetaLoFalse"]["e"],
    }
    AQ, S, _ = qh_lib.build_Q()
    key = {
        "C5": RL.cycle(5), "C7": RL.cycle(7), "C7^2": RL.strong(RL.cycle(7), RL.cycle(7)),
        "C5^2": RL.strong(RL.cycle(5), RL.cycle(5)), "G27": RL.g27(), "Q": AQ,
        "Petersen": RL.petersen(),
    }
    vals = {}
    for label, e in cands.items():
        vals[label] = {nm: evaluate(e, Fs, G) for nm, G in key.items()}
        print(label, {k: round(v, 6) for k, v in vals[label].items()}, flush=True)
    res["key_values"] = vals
    res["calibration"] = {}
    for label, v in vals.items():
        res["calibration"][label] = {
            "C5_ge_sqrt5": v["C5"] >= math.sqrt(5) - 1e-6,
            "G27_le_7": v["G27"] <= 7 + 1e-6,
            "C7_ge_Theta_lo": v["C7"] >= 3.2588407547461085 - 1e-6,
            "Q_lt_theta_Q": v["Q"] < THETA_Q,
            "Q_ge_sqrt21": v["Q"] >= math.sqrt(21) - 1e-5,
        }

    # ---------- broader validation: random connected n=6..10 (new RNG) ----------
    import random
    rng = random.Random(777001)
    rand_conn = []
    for n in [6, 7, 8, 9, 10]:
        for s in range(25):
            while True:
                A = np.zeros((n, n), dtype=int)
                for i in range(n):
                    for j in range(i + 1, n):
                        if rng.random() < 0.45:
                            A[i, j] = A[j, i] = 1
                seen = {0}; st = [0]
                while st:
                    u = st.pop()
                    for v in range(n):
                        if A[u, v] and v not in seen:
                            seen.add(v); st.append(v)
                if len(seen) == n:
                    break
            rand_conn.append((f"rand_n{n}_{s}", A, RL.alpha_exact(A)))

    # ---------- disconnected graphs with exact additive alpha ----------
    small_pool = [("K2", RL.complete(2)), ("P3", RL.path(3)), ("C4", RL.cycle(4)),
                  ("C5", RL.cycle(5)), ("C6", RL.cycle(6)), ("C7", RL.cycle(7)),
                  ("K3", RL.complete(3)), ("K1", RL.complete(1))]
    disc = []
    for (n1, A), (n2, B) in __import__("itertools").combinations_with_replacement(small_pool, 2):
        G = disconnect(A, B)
        a = RL.alpha_exact(A) + RL.alpha_exact(B) if G.shape[0] <= 14 else None
        if a is None:
            continue
        disc.append((f"{n1}+{n2}", G, a))
    # add random disjoint unions of two random connected small graphs
    for i in range(15):
        n1, n2 = rng.choice([3, 4, 5]), rng.choice([3, 4, 5])
        def rnd(n):
            while True:
                A = np.zeros((n, n), dtype=int)
                for u in range(n):
                    for w in range(u + 1, n):
                        if rng.random() < 0.5:
                            A[u, w] = A[w, u] = 1
                seen = {0}; st = [0]
                while st:
                    x = st.pop()
                    for y in range(n):
                        if A[x, y] and y not in seen:
                            seen.add(y); st.append(y)
                if len(seen) == n:
                    return A
        G = disconnect(rnd(n1), rnd(n2))
        disc.append((f"drand_{i}", G, RL.alpha_exact(G)))

    outv = {}
    for label, e in cands.items():
        worst_conn = None; vc = []
        for nm, A, a in rand_conn:
            v = evaluate(e, Fs, A); marg = v - a
            if worst_conn is None or marg < worst_conn["margin"]:
                worst_conn = {"graph": nm, "f": v, "alpha": a, "margin": marg}
            if marg < -1e-3:
                vc.append({"graph": nm, "f": v, "alpha": a, "margin": marg})
        worst_disc = None; vd = []
        for nm, A, a in disc:
            v = evaluate(e, Fs, A); marg = v - a
            if worst_disc is None or marg < worst_disc["margin"]:
                worst_disc = {"graph": nm, "f": v, "alpha": a, "margin": marg}
            if marg < -1e-3:
                vd.append({"graph": nm, "f": v, "alpha": a, "margin": marg})
        outv[label] = {
            "connected_worst": worst_conn, "connected_num_violations": len(vc),
            "disconnected_worst": worst_disc, "disconnected_num_violations": len(vd),
            "disconnected_violations_sample": vd[:8],
        }
        print("validate", label, "conn viol", len(vc), "worst", worst_conn, "| disc viol", len(vd), "worst", worst_disc, flush=True)
    res["validation"] = outv

    # ---------- monotonicity witnesses on connected <=5 pool ----------
    pool = [(f"c{i}", F) for i, F in enumerate(RL.connected_up_to5())]
    mono = {}
    for label, e in cands.items():
        vals_pool = [evaluate(e, Fs, F) for _, F in pool]
        found = None
        for gi, (gn, G) in enumerate(pool):
            Gbar = 1 - G - np.eye(G.shape[0], dtype=int)
            for hi, (hn, H) in enumerate(pool):
                if gi == hi:
                    continue
                Hbar = 1 - H - np.eye(H.shape[0], dtype=int)
                if hom_exists(Gbar, Hbar) and vals_pool[gi] > vals_pool[hi] + 1e-5:
                    found = {"G": gn, "H": hn, "f_G": vals_pool[gi], "f_H": vals_pool[hi], "margin": vals_pool[gi] - vals_pool[hi]}
                    break
            if found:
                break
        mono[label] = {"monotone_on_pool": found is None, "violation": found}
        print("mono", label, found, flush=True)
    res["monotonicity"] = mono
    res["disconnected_test_graphs"] = [x[0] for x in disc]
    (OUT / "03_validate_qh_candidates.json").write_text(json.dumps(res, indent=2))
    print("wrote outputs/03_validate_qh_candidates.json")


if __name__ == "__main__":
    main()
