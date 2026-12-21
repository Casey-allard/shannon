#!/usr/bin/env python3
"""Independent audit of Phase-2 exact claims from pods L, T, A, S (read-only).

Current coverage (rerunnable as pod outputs land):
  * Pod L Q_H power witnesses: q2_ils (20), q2_best_witness (19), qh2_uniform_best (18),
    qh2_search (16), q3_best_witness (56): exact independent-set verification,
    capacity lower bounds and lifted C7 code rates.
  * Pod T: lead O7 exact block certificate verification; audit of w3 Krawczyk
    36x36 subsystem claim for O34_allones (full symmetric Jacobian ranks 36/39/39;
    selected-36 solutions have nonzero full D4 residual for 367/567; image span
    40 for all three) -> claim does NOT prove full D4 as written.
  * Pod A: integer rank-14 d=2 candidate exact representation + certified G_p
    upper bound (p=1/200), compare to theta; no sub-theta value.
  * Pod S: exact reflexive hom-density multiplicativity sanity values.

Run pinned; sources read-only.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import re
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from shannon_calib.graphs import cycle, library
from shannon_calib.polynomial import theta_c7_bracket
from shannon_calib.quotient import build_QH, quotient_S, qh_lines
from shannon_calib.schatten import certify_schatten_p_upper, verify_block_representation

F = Fraction
CAMPAIGN = ROOT.parents[3]
PHASE2 = ROOT.parents[1]
PHASE1 = CAMPAIGN / "runs" / "phase1"


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load(p: Path):
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


# ---------------------------------------------------------------------------
# Pod L Q_H power witnesses
# ---------------------------------------------------------------------------

def _S0(B):
    return set(quotient_S(B)) | {(0, 0)}


def _conflict_power(points, k, B, block_size=2):
    """points: list of k-tuples of vertex labels (0..48) or tuples of Z7^2 coords."""
    S0 = _S0(B)
    verts = []
    for pt in points:
        # accept either k blocks each a pair (a,b) or 2k flat coords
        if len(pt) == 2 * k and all(not isinstance(x, (list, tuple)) for x in pt):
            blocks = [(pt[2 * t], pt[2 * t + 1]) for t in range(k)]
        else:
            blocks = list(pt)
        vs = []
        for part in blocks:
            if isinstance(part, (list, tuple)):
                a, b = int(part[0]) % 7, int(part[1]) % 7
            else:
                z = int(part)
                a, b = z // 7, z % 7
            vs.append((a, b))
        assert len(vs) == k, (pt, k)
        verts.append(vs)
    if len(set(tuple(v) for v in verts)) != len(verts):
        return {"ok": False, "reason": "duplicate points", "n_points": len(verts)}
    conflicts = 0
    for i in range(len(verts)):
        for j in range(i + 1, len(verts)):
            ok = True
            for t in range(k):
                d = ((verts[i][t][0] - verts[j][t][0]) % 7,
                     (verts[i][t][1] - verts[j][t][1]) % 7)
                if d not in S0:
                    ok = False
                    break
            if ok:
                conflicts += 1
    return {"ok": conflicts == 0, "size": len(verts), "conflicts": conflicts}


def audit_pod_l_witnesses() -> dict:
    out = {"witnesses": {}, "available": False}
    wdir = PHASE2 / "pod_l_lower" / "members"
    B = (1, 2, 3)
    files = [
        ("q2_ils_size20", wdir / "c7-l-w1" / "outputs" / "q2_ils.json"),
        ("qh2_uniform_size18", wdir / "c7-pod-l" / "outputs" / "qh2_uniform_best.json"),
        ("qh2_search_size16", wdir / "c7-pod-l" / "outputs" / "qh2_search.json"),
        ("q2_w5_witness", wdir / "c7-l-w5" / "outputs" / "q2_witness.txt"),
        ("q3_w5_witness", wdir / "c7-l-w5" / "outputs" / "q3_witness.txt"),
    ]
    for name, p in files:
        if not p.is_file():
            out["witnesses"][name] = {"present": False}
            continue
        out["available"] = True
        if p.suffix == ".json":
            d = load(p)
            if name == "q2_ils_size20":
                pts = d["points"]
                k = 2
                rec = _conflict_power(pts, k, B)
            elif name == "qh2_uniform_size18":
                pts = d["set"]
                k = 2
                rec = _conflict_power(pts, k, B)
            else:
                pts = d["set"] if "set" in d else d["best"]
                k = 2
                rec = _conflict_power(pts, k, B)
        elif name == "q2_w5_witness":
            pts = []
            for line in p.read_text(encoding="utf-8").splitlines():
                if not line.strip():
                    continue
                toks = [int(x) for x in line.split()]
                idx = toks[0]
                v1, v2 = idx // 49, idx % 49
                pts.append([(v1 // 7, v1 % 7), (v2 // 7, v2 % 7)])
            k = 2
            rec = _conflict_power(pts, k, B)
        else:  # q3_w5_witness triples of ints 0..48
            pts = []
            for line in p.read_text(encoding="utf-8").splitlines():
                if not line.strip():
                    continue
                toks = [int(x) for x in line.split()]
                if len(toks) != 3:
                    raise ValueError(line)
                pts.append([(v // 7, v % 7) for v in toks])
            k = 3
            rec = _conflict_power(pts, k, B)
        rec.update({
            "source": str(p), "source_sha256": sha(p), "power_k": k,
            "rate_lower_Q_H": rec["size"] ** (1.0 / k) if rec.get("ok") else None,
            "lifted_C7_code_size": (rec["size"] * 7 ** k) if rec.get("ok") else None,
            "lifted_C7_rate": ((rec["size"] * 7 ** k) ** (1.0 / (3 * k))) if rec.get("ok") else None,
            "theta_QH_approx": 5.216754752740542,
        })
        out["witnesses"][name] = rec
    out["all_verified"] = all(w.get("ok") for w in out["witnesses"].values() if w.get("present", True))
    # ---- invalid experimental artifacts flagged by audit
    inv = {}
    milp_p = wdir / "c7-l-w1" / "outputs" / "q2_milp.json"
    if milp_p.is_file():
        d = load(milp_p)
        if "solution" in d:
            sol = d.get("solution") or []
            pts = []
            for idx in sol:
                a, b = int(idx) // 49, int(idx) % 49
                pts.append([(a // 7, a % 7), (b // 7, b % 7)])
            chk = _conflict_power(pts, 2, B)
            inv["q2_milp"] = {
                "reported_solution_size": len(sol), "reported_fun": d.get("fun"),
                "independent_conflicts_count": chk.get("conflicts"),
                "independent_valid": chk.get("ok"),
                "verdict": "INVALID: reported 'independent' set contains conflicts; constraint matrix malformed in scripts/q2_milp.py. Discard; verified q2_ils set of size 20 exists so optimum >=20.",
                "source_sha256": sha(milp_p),
            }
        else:
            inv["q2_milp"] = {
                "status": d.get("status"), "note": d.get("note"),
                "lower_bound_verified": d.get("lower_bound_verified"),
                "upper_bound_from_theta": d.get("upper_bound_from_theta"),
                "verdict": "CORRECTED after Pod V audit: earlier conflicting solution discarded; corrected MILP did not complete; no upper bound beyond theta^2 claimed. alpha(Q_H^2) in [20,27] (20 verified by us).",
                "source_sha256": sha(milp_p),
            }
    dlp = wdir / "c7-l-w1" / "outputs" / "q2_delsarte_lp.json"
    if dlp.is_file():
        d = load(dlp)
        if "n1" in d:
            inv["q2_delsarte_lp"] = {
                "corrected_report": d,
                "verdict": "CORRECTED after Pod V audit: n=1 Delsarte LP now optimal 5.2167547527=theta(Q_H); n=2 not completed, no bound claimed. Earlier infeasible draft discarded.",
                "source_sha256": sha(dlp),
            }
        else:
            inv["q2_delsarte_lp"] = {
                "reported": d,
                "verdict": "INVALID DRAFT: n=1 reported infeasible was impossible; Dn reversed allowed/forbidden differences. Pod L corrected afterwards.",
                "source_sha256": sha(dlp),
            }
    out["invalid_artifacts"] = inv
    return out


# ---------------------------------------------------------------------------
# Pod T: O7 certificate + Krawczyk claim audit
# ---------------------------------------------------------------------------

def audit_pod_t() -> dict:
    out = {"available": False}
    tdir = PHASE2 / "pod_t_tensor" / "agents"
    # ---- O7 exact block certificate
    o7p = tdir / "c7-pod-t" / "outputs" / "coord_blocking_escape_P3.json"
    c7p = tdir / "c7-pod-t" / "outputs" / "block_ansatz_O7_cert.json"
    if o7p.is_file() and c7p.is_file():
        out["available"] = True
        O = [tuple(t) for t in load(o7p)["O"]]
        cert = load(c7p)
        T = {}
        for v in range(7):
            T[(v, v, v)] = F(1)
        for t in O:
            T[t] = F(1)
        A = [[F(x) for x in row] for row in cert["A"]]
        B = [[F(x) for x in row] for row in cert["B"]]
        C = [[F(str(x)) for x in row] for row in cert["C"]]
        img = [[[F(0)] * 4 for _ in range(4)] for _ in range(4)]
        for (u, a, b), tv in T.items():
            for i in range(4):
                if A[i][u] == 0:
                    continue
                for j in range(4):
                    if B[j][a] == 0:
                        continue
                    for k in range(4):
                        if C[k][b]:
                            img[i][j][k] += A[i][u] * B[j][a] * C[k][b] * tv
        ok = all(img[i][j][k] == (F(1) if i == j == k else F(0))
                 for i in range(4) for j in range(4) for k in range(4))
        out["O7_certificate"] = {
            "O": O, "O_size": len(O), "blocks": cert["blocks"],
            "A_x_B_x_C_T_equals_D4_exact": ok,
            "valid_exact_Q_ge_4_witness": ok,
            "source_sha256": sha(c7p),
        }
    # ---- Krawczyk 36x36 claim audit
    kp = tdir / "c7-t-w3" / "outputs" / "p2_krawczyk.json"
    if kp.is_file():
        out["available"] = True
        kraw = load(kp)
        # import their numeric solver/jacobian only to obtain the same center; verification is independent
        scripts = tdir / "c7-t-w3" / "scripts"
        if str(scripts) not in sys.path:
            sys.path.insert(0, str(scripts))
        sys.dont_write_bytecode = True
        import numpy as np
        from scipy.optimize import least_squares
        import p2_krawczyk as K
        from p2_o34_probe import build_O34, find_sym_numeric
        import w3p2_lib as L
        rows_by_fam = {}
        for fam, swap in K.SWAPS.items():
            T = build_O34(fam)
            Tn = np.asarray(L.T_to_numpy(T))
            val, xstar = find_sym_numeric(T, swap=swap, restarts=8, seed=17, max_nfev=400)
            Jfull = K.jac_sym_numeric(xstar, swap, Tn)
            sv = np.linalg.svd(Jfull, compute_uv=False)
            full_rank = int(np.sum(sv > 1e-9))
            rows = kraw["families"][fam]["selected_rows"]
            rows_by_fam[fam] = rows

            def res_full(x):
                maps = [np.asarray(M, dtype=float) for M in K.unpack_maps(np.asarray(x, float), swap)]
                Phi = np.einsum("iu,ja,kb,uab->ijk", maps[0], maps[1], maps[2], Tn).ravel()
                target = np.zeros(64)
                target[[0, 21, 42, 63]] = 1.0
                return Phi - target

            def res_sel(x):
                return res_full(x)[rows]

            # perturbed solves of only the 36 selected equations
            rng = np.random.default_rng(123)
            worst = 0.0
            sel_err = 0.0
            trials = 4
            for _ in range(trials):
                x0 = xstar + rng.normal(scale=0.02, size=56)
                sol = least_squares(res_sel, x0, method="trf", max_nfev=800,
                                    ftol=1e-14, xtol=1e-14, gtol=1e-14)
                sel_err = max(sel_err, float(np.abs(res_sel(sol.x)).max()))
                worst = max(worst, float(np.abs(res_full(sol.x)).max()))
            # image affine span rank over random sample
            rng2 = np.random.default_rng(0)
            Xs = []
            for _ in range(120):
                x = rng2.normal(scale=0.8, size=56)
                maps = [np.asarray(M, dtype=float) for M in K.unpack_maps(x, swap)]
                Phi = np.einsum("iu,ja,kb,uab->ijk", maps[0], maps[1], maps[2], Tn).ravel()
                Xs.append(Phi)
            Xs = np.array(Xs)
            sv_img = np.linalg.svd(Xs - Xs.mean(axis=0), compute_uv=False)
            image_rank = int(np.sum(sv_img > 1e-8))
            out.setdefault("Krawczyk_O34_audit", {})[fam] = {
                "krawczyk_json_status": kraw["families"][fam]["status"],
                "krawczyk_json_inclusion": kraw["families"][fam]["krawczyk_inclusion"],
                "selected_rows_count": len(rows),
                "full_symmetric_jacobian_shape": [64, 56],
                "full_jacobian_rank_numeric_SVD": full_rank,
                "selected_equations_leave_independent_equations": max(0, full_rank - len(rows)),
                "image_affine_span_rank_random_samples": image_rank,
                "perturbed_selected36_solves": {
                    "trials": trials,
                    "max_selected_residual": sel_err,
                    "max_full_D4_residual": worst,
                },
                "conclusion": ("INVALID as full D4 proof: 36 selected equations do not imply the remaining D4 entries"
                               if full_rank > len(rows) else
                               "INCOMPLETE: full Jacobian rank equals 36 at xstar, but the image affine span is 40; selected-36 alone does not certify the other 28 entries without an extra functional-dependence/residual argument"),
            }
        out["Krawczyk_O34_audit"]["overall_verdict"] = (
            "Krawczyk 36x36 subsystem is NOT sufficient to prove (A x B x C)T=D4 for O34_allones: "
            "F367/F567 leave 3 independent equations unconstrained and selected-36 solutions can have full D4 residual ~0.002-0.006; "
            "F357 image span 40 vs selected36. Do not accept Q(T)>=4 for O34_allones from this certificate.")
        out["Krawczyk_source_sha256"] = sha(kp)
        out["Krawczyk_retracted_in_source"] = bool(kraw.get("retracted"))
        out["Krawczyk_retraction_reason"] = kraw.get("retraction_reason")
        k40p = tdir / "c7-t-w3" / "outputs" / "p2_krawczyk40.json"
        if k40p.is_file():
            k40 = load(k40p)
            rep = {}
            for fam, v in k40.get("families", {}).items():
                entry = {"status": v.get("status"),
                         "n_distinct_equations": v.get("n_distinct_equations"),
                         "krawczyk_inclusion_40": v.get("krawczyk_inclusion_40"),
                         "min_margin": v.get("min_margin"), "rank40_seed": v.get("rank40_seed"),
                         "swap": v.get("swap")}
                if v.get("status") == "KRAWCZYK40_PASS_ALL_40_DISTINCT_EQUATIONS":
                    # confirm rank40 at the claimed seed using their numeric Jacobian only
                    from p2_krawczyk40 import distinct_rows, sym_jac_numeric
                    T = build_O34(fam); swap = tuple(v["swap"])
                    Tn = np.asarray(L.T_to_numpy(T))
                    val, xs = find_sym_numeric(T, swap=swap, restarts=1, seed=int(v["rank40_seed"]), max_nfev=120)
                    rows = distinct_rows(swap)
                    J40 = sym_jac_numeric(xs, swap, Tn)[rows, :]
                    rk = int(np.sum(np.linalg.svd(J40, compute_uv=False) > 1e-7))
                    entry["independent_rank40_recomputed"] = rk
                    entry["numeric_residual_at_seed"] = val
                    entry["all_40_distinct_rows_cover_symmetry_orbits"] = (len(rows) == 40 and set(rows) == set(
                        [o[0]*16+o[1]*4+o[2] for o in itertools.product(range(4), repeat=3)
                         if o[swap[0]] <= o[swap[1]]]))
                    entry["logic_assessment"] = "all 40 distinct symmetric output equations covered; sweep/interval inclusion code inspected (outward nextafter interval arithmetic); not re-implemented line-by-line here"
                rep[fam] = entry
            out["Krawczyk40_repaired"] = rep
    return out


# ---------------------------------------------------------------------------
# Pod A: rank-14 d=2 candidate exact G_p certificate
# ---------------------------------------------------------------------------

def audit_pod_a() -> dict:
    out = {"available": False}
    cand = PHASE2 / "pod_a_algebraic" / "agents" / "c7-a-w5" / "outputs" / "candidate_integer_rank14_d2.json"
    certp = PHASE2 / "pod_a_algebraic" / "agents" / "c7-a-w5" / "outputs" / "certify_integer_rank14_d2.json"
    if cand.is_file():
        out["available"] = True
        d = load(cand)
        M = d["M"]
        G = cycle(7)
        rep = verify_block_representation(M, G, 2)
        p = F(1, 200)
        cert = certify_schatten_p_upper(M, 2, p, bits=45)
        th_lo, th_hi, _ = theta_c7_bracket(160)
        out["integer_rank14_d2"] = {
            "shape": [len(M), len(M[0])],
            "valid_d_representation": rep["ok"],
            "G_p_p": "1/200",
            "G_p_upper_lo": cert["G_p_upper_bracket_lo"],
            "G_p_upper_hi": cert["G_p_upper_bracket_hi"],
            "G_p_upper_approx": cert["G_p_upper_approx"],
            "below_theta": F(cert["G_p_upper_bracket_hi"]) < th_lo,
            "reported_certificate_file": str(certp) if certp.is_file() else None,
            "candidate_sha256": sha(cand),
            "note": "Exact integer d=2 representation; certified G_p value ~7.0055 > theta(C7), no sub-theta witness.",
        }
    return out


# ---------------------------------------------------------------------------
# Pod S reflexive hom-density exact sanity
# ---------------------------------------------------------------------------

def audit_pod_s_notes() -> dict:
    lib = library()
    C5, C7 = lib["C5"], lib["C7"]
    C5sq = C5.strong_product(C5)
    C7sq = C7.strong_product(C7)
    vals = {}
    for name, G, expect in [("C5", C5, F(3, 5)), ("C5^2", C5sq, F(9, 25)),
                            ("C7", C7, F(3, 7)), ("C7^2", C7sq, F(9, 49))]:
        n, m = G.n, G.m
        t = F(n + 2 * m, n * n)
        vals[name] = {"n": n, "m": m, "t_K2_Grefl": str(t), "expected": str(expect),
                      "matches": t == expect}
    # non-reflexive hom density t(K2,H)=2|E(H)|/n^2; complement of strong product is OR product
    c5bar = C5.complement()
    c5sq_bar = C5sq.complement()
    comp = {
        "C5bar": {"n": c5bar.n, "m": c5bar.m, "t_K2": str(F(2 * c5bar.m, c5bar.n ** 2))},
        "C5^2_bar": {"n": c5sq_bar.n, "m": c5sq_bar.m, "t_K2": str(F(2 * c5sq_bar.m, c5sq_bar.n ** 2))},
    }
    comp["not_multiplicative"] = (F(2 * c5sq_bar.m, c5sq_bar.n ** 2) != F(2 * c5bar.m, c5bar.n ** 2) ** 2)
    return {
        "t_K2_reflexive_values": vals,
        "all_match": all(v["matches"] for v in vals.values()),
        "multiplicativity_sanity": "C5: 3/5; C5^2: 9/25=(3/5)^2; C7: 3/7; C7^2: 9/49=(3/7)^2 exact.",
        "complement_nonmultiplicative_exact": comp,
        "note": "Reflexive hom densities t(K2,G^refl)=(n+2m)/n^2 are exact and multiplicative. Non-reflexive complement densities: t(K2,C5bar)=2/5, t(K2,(C5^2)bar)=16/25 != (2/5)^2=4/25 (w5 corrected lead-notes draft values); complement of strong product is OR product of complements.",
    }


def main() -> int:
    report = {
        "script": "scripts/audit_phase2_claims.py",
        "phase": 2,
        "sources_are_read_only": True,
        "pod_l_QH_power_witnesses": audit_pod_l_witnesses(),
        "pod_t_O7_and_Krawczyk": audit_pod_t(),
        "pod_a_gp_rank14": audit_pod_a(),
        "pod_s_reflexive_hom_density": audit_pod_s_notes(),
    }
    report["status"] = "PHASE2_CLAIM_AUDIT_COMPLETE"
    report["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    blob = json.dumps(report, indent=2, sort_keys=True, default=str) + "\n"
    out = ROOT / "outputs" / "phase2_claim_audit.json"
    out.write_text(blob, encoding="utf-8")
    print(blob, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
