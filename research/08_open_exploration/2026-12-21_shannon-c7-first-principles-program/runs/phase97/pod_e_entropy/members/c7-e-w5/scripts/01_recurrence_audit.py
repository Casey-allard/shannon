#!/usr/bin/env python3
"""Phase 97 c7-e-w5 independent PTC audit: exact recurrence & closure extension.

Own implementation (built on the w5 independent audit libraries copied into
this directory).  Checks:

  * base factor exact Decimal metrics & exact coordinate pmax (independently
    recomputed from D tables / coset engines);
  * exact Z_A(s) constancy for K12 and K21 by the algebraic-integer DP
    (u^3 = 2u^2 + u - 1) over ALL syndromes;
  * exact q vectors of A=n21,n12 cosets 0,+t,-t;
  * the exact recurrence for single-column F2 mixing:
        R' = R_B + R_A(0) - delta_A * p_j,  j = argmax coordinate of B
        H_A(p) = max(p, max_k[(1-p) q_A0[k] + p q_At[k]])
    and its fixed point p_A* = max_k q0[k]/(1 - qt[k] + q0[k]);
  * independent Pareto DP to N (default 300) with the recurrence; compare
    best R records with w1 Phase96 05_nested_closure.json;
  * exact Decimal replay (230 digits) of the best records for the Phase96
    improved lengths using the scalar recurrence (atoms exact).
  * extension: DP up to N_EXT, report all strict lower records beyond 300 vs
    the Phase96 closure baseline (best R per n from w1 05 + also vs
    Phase96 w2 propagation baseline).
"""
from __future__ import annotations

import json
import math
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))

import p96_lib as M  # noqa: E402
import p96_nodes as ND  # noqa: E402
import audit_lib as L  # noqa: E402
import dec_fast as F  # noqa: E402
import p95_lib as P95  # noqa: E402

PREC = 230
P97 = ROOT.parents[3]  # .../runs/phase97
P96_ROOT = ROOT.parents[3] / "phase96" / "pod_e_entropy"

CHECKS = []


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:600]})
    return bool(ok)


def fmt(d):
    return format(d, "f")


def get_data(verbose=True):
    """Build independent factors, D tables, engines, exact atom metrics and
    exact q vectors for A=n12,n21."""
    t0 = time.time()
    fac = M.get_factors()
    D, cos_codes, _ = M.build_D_sets(fac, verbose=verbose)
    cache = M.CosetCache(OUT / "ptc_phase97_coset_cache.json")
    engines = {"n12": M.N12CosetEngine(fac["n12"]["K_rref"]),
               "n21": M.N21CosetEngine(fac["n21"]["K_rref"])}
    if verbose:
        print("[data] engines built", round(time.time() - t0, 1), flush=True)
    atoms = {}
    for name in ("n3", "n6", "n9", "n12", "n15", "n18", "n21"):
        ln = int(name[1:])
        if name in ("n12", "n21"):
            m = M.get_coset_metrics(cache, engines[name], name, 0, prec=PREC)
            md = {k: m[k] for k in ("R_phi", "R2", "R_J", "R_full", "HminusL",
                                    "Ea", "Z", "C_full", "H")}
            md["target"] = m["target_ln"]
        else:
            td = F.trie_decimal_fast(D[name], prec=PREC)
            md = {k: td[k] for k in ("R_phi", "R2", "R_J", "R_full", "HminusL",
                                     "Ea", "target", "Z", "C_full", "H")}
        rows = D[name] if name not in ("n12", "n21") else \
            engines[name].coset_from_code(0)[0]
        wt = (rows != 0).sum(axis=1).astype(np.int64)
        u = L.dec_constants(PREC + 30)[2]
        Z = Decimal(md["Z"])
        probs = []
        for j in range(rows.shape[1]):
            nz = rows[:, j] != 0
            s = sum((u ** int(w) for w in wt[nz].tolist()), Decimal(0)) / Z
            probs.append(s)
        pmax = max(probs)
        # canonical tie-break: exact ties (e.g. n3 coords 0,1,2; n9 coords 4,5)
        # choose the SMALLEST index among coordinates at the max (Decimal
        # rounding can otherwise select either member of an exact tie).
        cand = [j for j, s in enumerate(probs) if s >= pmax - Decimal("1e-100")]
        argj = min(cand)
        pmax = probs[argj]
        cnt_at_j = [int(x) for x in np.bincount(rows[:, argj].astype(np.int64) + 1, minlength=3)]
        atoms[ln] = {"name": name, "R": md["R_phi"], "R2": md["R2"],
                     "pmax": pmax, "j": int(argj), "metrics": md,
                     "cnt": cnt_at_j, "Dsize": int(len(rows)),
                     "rank": int(fac[name]["rank"]), "n": ln}
    cache.save()
    # exact q vectors for A=n21,n12 (cosets 0,+t,-t)
    qex = {}
    for A in ("n21", "n12"):
        tvec = np.array(P95_TSTAR(A), dtype=np.int64) % 7
        Ares = {}
        for v in (-1, 0, 1):
            vec = (int(v) * tvec) % 7
            code = int(M.encode7(vec.reshape(1, -1))[0])
            m = M.get_coset_metrics(cache, engines[A], A, code, prec=PREC)
            rows, wt = engines[A].coset_from_code(code)
            cnt, pm, s2 = ND.coord_stats_rows(rows, wt, m["Z"], PREC)
            Ares[v] = {"code": code, "metrics": m, "size": int(len(rows)),
                       "pm": pm, "cnt": cnt}
        nA = fac[A]["n"]
        q0, qt, qp, qm = [], [], [], []
        for k in range(nA):
            p0 = Ares[0]["pm"][k][0] + Ares[0]["pm"][k][2]
            pp = Ares[1]["pm"][k][0] + Ares[1]["pm"][k][2]
            pn = Ares[-1]["pm"][k][0] + Ares[-1]["pm"][k][2]
            q0.append(p0)
            qt.append((pp + pn) / 2)
            qp.append(pp)
            qm.append(pn)
        qex[A] = {"codes": {v: Ares[v]["code"] for v in (-1, 0, 1)},
                  "R0": Ares[0]["metrics"]["R_phi"],
                  "Rt": Ares[1]["metrics"]["R_phi"],
                  "Rm": Ares[-1]["metrics"]["R_phi"],
                  "Z0": Ares[0]["metrics"]["Z"],
                  "Zt": Ares[1]["metrics"]["Z"],
                  "Zm": Ares[-1]["metrics"]["Z"],
                  "R2_0": Ares[0]["metrics"]["R2"],
                  "R2_t": Ares[1]["metrics"]["R2"],
                  "q0": q0, "qt": qt, "qp": qp, "qm": qm,
                  "sizes": {v: Ares[v]["size"] for v in (-1, 0, 1)},
                  "cnt": {v: Ares[v]["cnt"] for v in (-1, 0, 1)}}
    cache.save()
    if verbose:
        print("[data] done", round(time.time() - t0, 1), flush=True)
    return fac, D, engines, atoms, qex, cache


def P95_TSTAR(A):
    return list(P95.TSTAR) if A == "n21" else [0, 0, 0, 5]


# ---------------------------------------------------------------------------
# float recurrence
# ---------------------------------------------------------------------------
def q_float(qex):
    out = {}
    for A in ("n21", "n12"):
        out[A] = (
            np.array([float(x) for x in qex[A]["q0"]]),
            np.array([float(x) for x in qex[A]["qt"]]),
        )
    return out


def H_A_float(A, p, qf):
    q0, qt = qf[A]
    v = (1.0 - p) * q0 + p * qt
    k = int(np.argmax(v))
    return max(float(p), float(v[k])), k


def R_A0_delta(qex):
    R0 = {A: float(qex[A]["R0"]) for A in qex}
    delta = {A: float(qex[A]["R0"] - qex[A]["Rt"]) for A in qex}
    return R0, delta


def H_A_dec(A, p, qex, prec=PREC):
    old = getcontext().prec
    getcontext().prec = prec + 25
    try:
        q0, qt = qex[A]["q0"], qex[A]["qt"]
        vmax = None
        argk = -1
        for k in range(len(q0)):
            v = (Decimal(1) - p) * q0[k] + p * qt[k]
            if vmax is None or v > vmax:
                vmax, argk = v, k
        if p >= vmax:
            return +p, -1
        return +vmax, argk
    finally:
        getcontext().prec = old


def fixed_point_dec(A, qex, prec=PREC):
    old = getcontext().prec
    getcontext().prec = prec + 25
    try:
        best = Decimal(0)
        argk = -1
        for k, (q0, qt) in enumerate(zip(qex[A]["q0"], qex[A]["qt"])):
            v = q0 / (Decimal(1) - qt + q0)
            if v > best:
                best, argk = v, k
        return +best, argk
    finally:
        getcontext().prec = old


def pareto(cands, eps=1e-14):
    """cands list of (R, p, tree).  Keep Pareto-minimal (R,p)."""
    cands = sorted(cands, key=lambda s: (s[0], -s[1]))
    out = []
    best_p = -1.0
    for s in cands:
        if s[1] > best_p + eps:
            out.append(s)
            best_p = s[1]
    return out


def closure_dp(atoms, qf, N):
    R0, delta = R_A0_delta_from_qf(qf)
    dp = {}
    for ln, a in atoms.items():
        if ln <= N:
            dp[ln] = [(float(a["R"]), float(a["pmax"]), ("atom", ln))]
    for n in range(3, N + 1, 3):
        cands = list(dp.get(n, []))
        for a in range(3, n - 2, 3):
            b = n - a
            if a not in dp or b not in dp:
                continue
            for sa in dp[a]:
                for sb in dp[b]:
                    cands.append((sa[0] + sb[0], max(sa[1], sb[1]),
                                  ("add", a, sa[2], b, sb[2])))
        for A, nA in (("n21", 21), ("n12", 12)):
            m = n - nA
            if m not in dp:
                continue
            for sm in dp[m]:
                pnew, argk = H_A_float(A, sm[1], qf)
                R = sm[0] + R0[A] - delta[A] * sm[1]
                cands.append((R, pnew, ("f2", A, m, argk, sm[2])))
        dp[n] = pareto(cands)
    return dp


_R0_CACHE = {}


def R_A0_delta_from_qf(qf):
    return _R0_CACHE["R0"], _R0_CACHE["delta"]


def eval_exact_tree(tree, atoms, qex, prec=PREC):
    """Scalar exact evaluation of a composition tree -> (R, p)."""
    old = getcontext().prec
    getcontext().prec = prec + 30
    try:
        def ev(t):
            kind = t[0]
            if kind == "atom":
                a = atoms[t[1]]
                return Decimal(a["R"]), Decimal(a["pmax"])
            if kind == "add":
                Ra, pa = ev(t[2])
                Rb, pb = ev(t[4])
                return Ra + Rb, (pa if pa >= pb else pb)
            if kind == "f2":
                A = t[1]
                Rm, pm = ev(t[4])
                R0 = Decimal(qex[A]["R0"])
                Rt = Decimal(qex[A]["Rt"])
                delta = R0 - Rt
                Rnew = Rm + R0 - delta * pm
                pnew, _ = H_A_dec(A, pm, qex, prec)
                return Rnew, pnew
            raise ValueError(kind)
        R, p = ev(tree)
        return +R, +p
    finally:
        getcontext().prec = old


def tree_size(t):
    if t[0] == "atom":
        return 1
    if t[0] == "add":
        return tree_size(t[2]) + tree_size(t[4])
    return tree_size(t[4])


def main():
    getcontext().prec = PREC + 40
    t0 = time.time()
    fac, D, engines, atoms, qex, cache = get_data(verbose=True)
    out = {"generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}

    # ---------------- 1. atom audit ----------------
    atom_rows = {}
    for ln, a in atoms.items():
        atom_rows[str(ln)] = {"R": fmt(a["R"]), "pmax": fmt(a["pmax"]),
                              "j": a["j"], "R_float": float(a["R"]),
                              "pmax_float": float(a["pmax"])}
        print(f"[atom {ln:>2}] R={fmt(a['R'])[:48]} pmax={fmt(a['pmax'])[:28]} j={a['j']}", flush=True)
    out["atoms"] = atom_rows
    # brief atom values check
    brief = {"n3": "0.1524906629536505", "n6": "0.2968474043413578",
             "n9": "0.41896528721671098", "n12": "0.5590882802896138",
             "n15": "0.6874849560509863", "n18": "0.8201487036600246",
             "n21": "0.9468978101681192"}
    bcheck = {}
    for name, v in brief.items():
        ln = int(name[1:])
        bcheck[name] = abs(float(atoms[ln]["R"]) - float(v))
    out["atom_R_vs_brief_absdiff"] = bcheck
    chk("atoms_R_match_brief", all(x < 1e-14 for x in bcheck.values()), bcheck)

    # ---------------- 2. exact Z(s) constancy over all syndromes ----------------
    zc = {}
    for name in ("n12", "n21"):
        K = np.array(fac[name]["K_rref"], dtype=np.int64) % 7
        triple, mx, all_eq = M.z_triple_dp(K)
        zc[name] = {"constant": bool(all_eq), "max_abs_coeff": int(mx),
                    "triple": None if triple is None else [int(x) for x in triple],
                    "n_syndromes": int(7 ** K.shape[0])}
        print(f"[Z exact {name}] all_equal={all_eq} max={mx} syndromes={7**K.shape[0]}", flush=True)
    out["Z_constancy_exact"] = zc
    chk("Z_constancy_all_syndromes_n12_n21",
        all(v["constant"] for v in zc.values()), {k: v["constant"] for k, v in zc.items()})

    # ---------------- 3. q vectors / symmetry / Z precision ----------------
    qrows = {}
    for A in ("n21", "n12"):
        q0 = qex[A]["q0"]
        qt = qex[A]["qt"]
        qp = qex[A]["qp"]
        qm = qex[A]["qm"]
        sym = max(abs(float(a) - float(b)) for a, b in zip(qp, qm))
        zspread = abs(qex[A]["Z0"] - qex[A]["Zt"])
        qrows[A] = {
            "q0_float": [float(x) for x in q0],
            "qt_float": [float(x) for x in qt],
            "max_q0": max(float(x) for x in q0),
            "max_qt": max(float(x) for x in qt),
            "sym_plus_minus_maxdiff": sym,
            "Z0": fmt(qex[A]["Z0"]), "Zt": fmt(qex[A]["Zt"]),
            "Z_spread": fmt(zspread),
            "R0": fmt(qex[A]["R0"]),
            "Rt": fmt(qex[A]["Rt"]),
            "Rm": fmt(qex[A]["Rm"]),
            "delta": fmt(qex[A]["R0"] - qex[A]["Rt"]),
            "R0_minus_Rm": fmt(qex[A]["R0"] - qex[A]["Rm"]),
            "sizes": {str(k): v for k, v in qex[A]["sizes"].items()},
        }
        print(f"[q {A}] R0={fmt(qex[A]['R0'])[:42]} delta={fmt(qex[A]['R0']-qex[A]['Rt'])[:28]} maxq0={qrows[A]['max_q0']:.15f} maxqt={qrows[A]['max_qt']:.15f} sym={sym:.2e}", flush=True)
        # symmetry / Z constancy checks
        chk(f"q_symmetry_{A}", sym < Decimal(10) ** (-(PREC - 20)), sym)
        chk(f"Z0_eq_Zt_{A}", zspread < Decimal(10) ** (-(PREC - 20)), fmt(zspread))
    out["q_vectors"] = qrows
    # atom pmax should equal max q0 of its own coset, and pmax for n21,n12
    for A in ("n21", "n12"):
        ln = int(A[1:])
        chk(f"atom_pmax_eq_max_q0_{A}",
            abs(float(atoms[ln]["pmax"]) - qrows[A]["max_q0"]) < 1e-14,
            (float(atoms[ln]["pmax"]), qrows[A]["max_q0"]))
        chk(f"atom_R_eq_coset0_R_{A}", atoms[ln]["R"] == qex[A]["R0"])

    # ---------------- 4. H map and fixed points ----------------
    fixed = {}
    for A in ("n21", "n12"):
        pstar, argk = fixed_point_dec(A, qex)
        fixed[A] = {"p_star": fmt(pstar), "p_star_float": float(pstar),
                    "argmax_k": int(argk),
                    "V_at_pstar_minus_p": fmt(max(
                        (Decimal(1) - pstar) * qex[A]["q0"][k] +
                        pstar * qex[A]["qt"][k] for k in range(len(qex[A]["q0"]))) - pstar)}
        # iterate scalar H from each atom pmax
        iters = {}
        for ln, a in atoms.items():
            p = a["pmax"]
            seq = []
            for it in range(4000):
                pn, _ = H_A_dec(A, p, qex)
                seq.append(float(pn))
                if abs(float(pn) - float(p)) < 1e-18:
                    p = pn
                    break
                p = pn
            iters[str(ln)] = {"start": float(a["pmax"]),
                              "iters_to_1e-18": len(seq),
                              "final": float(p),
                              "gap_to_pstar": float(pstar) - float(p)}
        fixed[A]["iteration_from_atoms"] = iters
        # sample H values
        fixed[A]["H_samples"] = [
            {"p": p, "H_float": H_A_float(A, p, q_float(qex))[0],
             "H_dec": fmt(H_A_dec(A, Decimal(str(p)), qex)[0])}
            for p in (0.2547493210370669, 0.38613105376323537, 0.45388848535858317,
                      0.481911802090259, 0.4968534945908336, 0.5227389042557564,
                      float(pstar), 0.6)]
        print(f"[fixed {A}] p*={fmt(pstar)[:40]} argmax_k={argk}", flush=True)
        for ln in ("3", "6", "9", "12", "15", "18", "21"):
            print(f"   from n{ln}: final={iters[ln]['final']:.17f} iters={iters[ln]['iters_to_1e-18']} gap={iters[ln]['gap_to_pstar']:.3e}", flush=True)
    out["fixed_points"] = fixed
    chk("H_n21_fixedpoint_bracket",
        H_A_float("n21", fixed["n21"]["p_star_float"], q_float(qex))[0] <= fixed["n21"]["p_star_float"] + 1e-15)
    chk("H_n12_fixedpoint_bracket",
        H_A_float("n12", fixed["n12"]["p_star_float"], q_float(qex))[0] <= fixed["n12"]["p_star_float"] + 1e-15)

    # asymptotic rates at fixed point
    def rate(A, p):
        R0 = qex[A]["R0"]
        delta = R0 - qex[A]["Rt"]
        nA = int(A[1:])
        return (R0 - delta * p) / Decimal(nA)
    rates = {}
    for A in ("n21", "n12"):
        ps = Decimal(fixed[A]["p_star"])
        rates[A] = {"p_star": fmt(ps), "rate_at_pstar": fmt(rate(A, ps)),
                    "rate_at_pstar_float": float(rate(A, ps)),
                    "rate_at_p0": fmt(rate(A, Decimal("0.2547493210370669")))}
        print(f"[rate {A}] at p*: {fmt(rate(A, ps))[:44]}", flush=True)
    # additive atom rates
    rates["atom_rates"] = {str(ln): float(atoms[ln]["R"]) / ln for ln in atoms}
    out["asymptotic_rates"] = rates

    # ---------------- 5. independent Pareto DP ----------------
    qf = q_float(qex)
    R0f = {A: float(qex[A]["R0"]) for A in qex}
    deltaf = {A: float(qex[A]["R0"] - qex[A]["Rt"]) for A in qex}
    _R0_CACHE["R0"] = R0f
    _R0_CACHE["delta"] = deltaf
    N_MAIN = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    N_EXT = int(sys.argv[2]) if len(sys.argv) > 2 else 1200
    t1 = time.time()
    dp = closure_dp(atoms, qf, N_EXT)
    print(f"[DP] computed to N={N_EXT} in {time.time()-t1:.1f}s; frontier sizes max={max(len(dp[n]) for n in dp)}", flush=True)
    # compare with w1 Phase96 closure
    w1_path = P96_ROOT / "members/c7-e-w1/outputs/05_nested_closure.json"
    w1 = json.loads(w1_path.read_text())
    w1rows = {int(r["n"]): r for r in w1["closure"]}
    comp_max = 0.0
    mism = []
    for n, r in sorted(w1rows.items()):
        best = min(dp[n], key=lambda s: s[0])
        diff = abs(best[0] - r["R_new"])
        comp_max = max(comp_max, diff)
        if diff > 1e-12:
            mism.append((n, best[0], r["R_new"], diff))
    chk("DP_reproduces_w1_closure_best_R_all_100", not mism,
        f"maxdiff={comp_max:.3e} mism={mism[:5]}")
    print(f"[DP vs w1 05] maxdiff={comp_max:.3e} mismatches={len(mism)}", flush=True)
    # compare improved exact values
    ex_w1 = w1.get("exact", {})
    ex_mism = []
    ex_maxdiff = 0.0
    for k, v in ex_w1.items():
        if "error" in v:
            ex_mism.append((k, "error", v["error"][:80]))
            continue
        n = int(k)
        Rdec, pdec = eval_exact_tree(min(dp[n], key=lambda s: s[0])[2], atoms, qex)
        d = abs(float(Rdec) - float(v["Rphi"]))
        ex_maxdiff = max(ex_maxdiff, d)
        if d > 1e-11:
            ex_mism.append((n, str(Rdec)[:40], str(v["Rphi"])[:40]))
        # also compare high-digit prefix (first 100 digits)
        if fmt(Rdec)[:100] != v["Rphi"][:100]:
            ex_mism.append((n, "prefix100", fmt(Rdec)[:50], v["Rphi"][:50]))
    chk("exact_replay_matches_w1_exact_84", not ex_mism,
        f"maxdiff={ex_maxdiff:.3e} n_mism={len(ex_mism)} first={ex_mism[:3]}")
    print(f"[exact w1] entries={len(ex_w1)} maxdiff={ex_maxdiff:.3e} prefix mism={len(ex_mism)}", flush=True)

    # exact replay of all best records at N_MAIN (and extension candidates)
    best_records = {}
    for n in range(3, N_EXT + 1, 3):
        st = min(dp[n], key=lambda s: s[0])
        best_records[n] = st

    # extension records: beyond 300, strict lower than Phase96 best per n
    # Phase96 baseline = min(w1 closure R_new, w2 propagation new) per n (300 only)
    w2_path = P96_ROOT / "members/c7-e-w2/outputs/06_propagation.json"
    w2 = json.loads(w2_path.read_text()) if w2_path.exists() else None

    ext = []
    for n in range(303, N_EXT + 1, 3):
        st = best_records[n]
        Rdec, pdec = eval_exact_tree(st[2], atoms, qex)
        ext.append({"n": n, "R_float": st[0], "pmax_float": st[1],
                    "R_decimal": fmt(Rdec), "pmax_decimal": fmt(pdec),
                    "tree_size": tree_size(st[2]),
                    "tree": str(st[2])[:1500]})
    out["DP"] = {
        "N": N_EXT,
        "frontier_sizes": {str(n): len(dp[n]) for n in dp},
        "max_frontier": max(len(dp[n]) for n in dp),
        "best_R_float": {str(n): best_records[n][0] for n in range(3, N_EXT + 1, 3)},
        "best_pmax_float": {str(n): best_records[n][1] for n in range(3, N_EXT + 1, 3)},
        "best_comp": {str(n): str(best_records[n][2])[:800] for n in range(3, N_EXT + 1, 3)},
        "w1_closure_comparison": {"maxdiff": comp_max, "mismatches": mism},
        "exact_vs_w1_maxdiff": ex_maxdiff,
        "exact_vs_w1_prefix_mismatches": ex_mism[:20],
    }
    # rate table at selected lengths
    rate_tab = []
    for n in [3, 6, 9, 12, 15, 18, 21, 24, 30, 45, 60, 75, 90, 120, 150, 180,
              210, 240, 270, 300, 360, 450, 600, 750, 900, 1050, 1200, 1500, 1800,
              2100, 2400, 2700, 3000, 3600, 4500, 6000, 7500, 9000, 10500, 12000]:
        if n in best_records:
            rate_tab.append({"n": n, "R": best_records[n][0],
                             "R_over_n": best_records[n][0] / n,
                             "pmax": best_records[n][1]})
    out["rate_table"] = rate_tab
    out["extension_R_records"] = ext

    # look at pmax convergence and rate
    ps = [best_records[n][1] for n in sorted(best_records)]
    out["pmax_limits"] = {
        "pstar_n21": fixed["n21"]["p_star_float"],
        "pstar_n12": fixed["n12"]["p_star_float"],
        "last_pmax": ps[-5:],
        "tail_rate_last5": [best_records[n][0] / n for n in sorted(best_records)[-5:]],
    }

    # exact check of a small sample of best records at new n
    chk("all_best_R_positive", all(best_records[n][0] > 0 for n in best_records))
    chk("DP_extension_has_300", 300 in best_records and 303 in best_records)

    fail = [c for c in CHECKS if not c["pass"]]
    out["checks"] = CHECKS
    out["verdict"] = "PASS" if not fail else "FAIL"
    out["elapsed_sec"] = round(time.time() - t0, 1)
    (OUT / "ptc_phase97_recurrence_audit.json").write_text(json.dumps(out, indent=1))
    print(f"\nRECURRENCE AUDIT: {out['verdict']} {len(CHECKS)-len(fail)}/{len(CHECKS)} elapsed={out['elapsed_sec']}s", flush=True)
    for c in fail:
        print("  FAIL:", c["check"], c["detail"][:300], flush=True)
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
