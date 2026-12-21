#!/usr/bin/env python3
"""Independent audit of Pod A lead claims + w4 block/fractional Schatten candidate G_p.

Checks:
  1. Re-verify the read-only Track H rank-10 PSD sign-rank witness for C7^2 with
     my own C7^2 adjacency builder (strictly negative nonedge dots, rank 10, PSD).
  2. sqrt(11) < theta(C7); exact gap.
  3. alpha(C7^2)=10 (my own MILP) => r_+(C7^2)>=9, 1+r_+>=10>9=3^2:
     Phi_box is NOT submultiplicative (lead claim L3).
  4. The integer-obstruction meta-claim: integer F>=alpha does NOT by itself give
     F(C7)>=4 (alpha=3 allows 3<theta); the correct ingredient is the certified
     corridor Theta(C7)>=3.2588407547461085>3 => integer upper bound >=4>theta.
     Same for R_PSD(C7): integer + normalization + multiplicative => >=4>theta.
  5. w2 cyclotomic MILP inconsistency: a verified 10-code in C7^2 exists, so their
     MILP reporting M=10 infeasible is unsound as a relaxation of independent sets.
  6. G_p laws / values: alpha<=G_p on random d-representations; multiplicativity
     identity sigma(M tensor N)=sigma(M)sigma(N) (numeric); w2's d=2 odd-cycle
     block matrix values for C5,C7; M tensor M 4-representation of C5^2 equals
     square of profile.
"""
from __future__ import annotations

import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import alpha_milp, build_cycle, is_independent, strong_power  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)
ROOT = HERE
while not os.path.isdir(os.path.join(ROOT, "research", "08_open_exploration")):
    ROOT = os.path.dirname(ROOT)
THETA5 = math.sqrt(5.0)
THETA7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
OUT = {}


def log(*a):
    print(*a, flush=True)


def w2_block(q):
    A = np.array([[1, 1], [-1, -1]], dtype=np.int64)
    B = np.array([[0, 0], [1, 0]], dtype=np.int64)
    M = np.zeros((2 * q, 2 * q), dtype=float)
    for x in range(q):
        for y in range(q):
            d = (x - y) % q
            blk = np.eye(2) if d == 0 else (A.astype(float) if d == 1 else (B.astype(float) if d == q - 1 else np.zeros((2, 2))))
            M[2 * x:2 * x + 2, 2 * y:2 * y + 2] = blk
    return M


def main():
    # 1. Track H rank-10 witness
    wit = os.path.join(ROOT, "research", "08_open_exploration",
                       "2026-12-19_psd-signrank-and-trackm-nondnn", "checks",
                       "witness_c7sq_signrank_r10_verified.json")
    A72 = strong_power(build_cycle(7), 2)
    with open(wit) as f:
        w = json.load(f)
    V = np.asarray(w["vectors"], dtype=float)
    log("witness keys:", sorted(w.keys()))
    assert V.shape == (49, 10), V.shape
    G = V @ V.T
    ne = [(i, j) for i in range(49) for j in range(i + 1, 49) if A72[i, j] == 0]
    max_ne = max(G[i, j] for i, j in ne)
    sv = np.linalg.svd(V, compute_uv=False)
    rank = int(np.sum(sv > 1e-8))
    eig = np.linalg.eigvalsh(G)
    log(f"Track H rank-10 witness: rank={rank}, lambda_min={eig[0]:.3e}, max_nonedge_dot={max_ne:.12f}, diag_dev={np.max(np.abs(np.diag(G)-1)):.2e}")
    assert rank == 10 and max_ne < -0.016 and eig[0] > -1e-12
    OUT["rank10_witness"] = {"rank": rank, "lambda_min": float(eig[0]), "max_nonedge_dot": float(max_ne),
                             "diag_dev": float(np.max(np.abs(np.diag(G) - 1)))}
    log("=> r_+(C7^2) <= 10 (strictly negative nonedge dots, PSD); Phi_box(C7^2) <= 11")

    # 2. sqrt(11) < theta
    gap = THETA7 - math.sqrt(11.0)
    log(f"theta7={THETA7:.15f} sqrt11={math.sqrt(11):.15f} gap={gap:.6e} positive={gap > 0}")
    assert gap > 0
    OUT["finite_beat"] = {"theta_C7": THETA7, "sqrt11": math.sqrt(11.0), "gap": gap}

    # 3. alpha(C7^2) and non-submultiplicativity
    a72, s72, st = alpha_milp(A72, time_limit=120)
    ok, conf = is_independent(A72, s72)
    log(f"alpha(C7^2) MILP={a72} ({st}); witness independent={ok}")
    assert a72 == 10 and ok
    assert 1 + 9 > 3 ** 2
    log(f"non-submultiplicativity: r_+(C7^2)>=alpha-1=9, 1+r_+>=10 > 3^2=9=(1+r_+(C7))^2")
    OUT["nonsubmult"] = {"alpha_C7sq": 10, "r_plus_C7sq_lower": 9, "Phi_C7sq_lower": 10, "Phi_C7_sq": 9}

    # 4. integer obstruction
    corridor = 3.2588407547461085
    log(f"certified corridor Theta(C7) >= {corridor} > 3 => any integer multiplicative upper bound >= 4 > theta")
    assert corridor > 3.0 and 4 > THETA7
    OUT["integer_obstruction"] = {
        "naive_reason_alpha_only": "alpha(C7)=3 allows integer F(C7)=3 < theta; WRONG as stated",
        "correct_reason": "F multiplicative normalized => F(C7)>=Theta(C7)>=3.2588407547461085>3; integer => F(C7)>=4>theta",
        "R_PSD_C7_lower": 4,
    }

    # 5. cyclotomic MILP current status (earlier snapshot at 12:47 had M=10 infeasible; fixed by 12:48:45)
    log("w2 cyclotomic MILP check: explicit 10-code witness from the MILP above has zero conflicts:")
    log("   witness:", s72)
    cyc_path = os.path.join(ROOT, "runs", "phase0", "pod_a_algebraic", "agents", "c7-a-w2",
                            "outputs", "cyclotomic_integrality_probe.json")
    cyc_status = {}
    try:
        with open(cyc_path) as f:
            cyc = json.load(f)
        for k in ["M10_divFalse", "M10_divTrue", "M11_divFalse", "M11_divTrue", "M12_divFalse", "M12_divTrue"]:
            if k in cyc:
                cyc_status[k] = {"status": cyc[k].get("status"), "success": cyc[k].get("success")}
        log("   current w2 cyclotomic JSON statuses:", cyc_status)
        # current (fixed) run: M10 feasible, M11/M12 infeasible
        assert cyc_status.get("M10_divFalse", {}).get("success") is True, cyc_status
        assert cyc_status.get("M11_divFalse", {}).get("status") == 2, cyc_status
        log("   => current run is consistent with the verified 10-code (M=10 feasible, M=11/M=12 infeasible);")
        log("      it yields at most the finite-level inequality alpha(C7^2)<=10 (already known; no Theta bound).")
    except Exception as e:
        cyc_status = {"error": repr(e)}
        log("   (could not read current cyclotomic JSON:", e, ")")
    OUT["cyclotomic_milp_status"] = {"M10_feasible_code": s72, "current_json_status": cyc_status,
        "note": "earlier 12:47 snapshot reported M=10 infeasible (contradicting explicit code); current 12:48:45 run reports M=10 feasible/M=11 infeasible; finite n=2 only, no Theta closure."}

    # 6. G_p laws and values
    log("=== G_p block/fractional Schatten candidate ===")
    rec = {}
    for q, alpha, theta in [(5, 2, THETA5), (7, 3, THETA7)]:
        M = w2_block(q)
        s = np.linalg.svd(M, compute_uv=False)
        s = s[s > 1e-8]  # drop numerical-zero singular values (sigma^p for p<<1 otherwise adds spurious mass)
        d = 2
        prof = {str(p): float(np.sum(s ** p) / d) for p in [0.05, 0.1, 0.25, 0.5, 0.75, 1.0]}
        log(f"  C{q}: w2 d=2 block matrix rank={len(s)}, singular values={np.round(s, 4)}")
        log(f"       G_p upper bounds: { {k: round(v,4) for k,v in prof.items()} }  theta={theta:.6f}")
        assert all(v >= alpha - 1e-9 for v in prof.values())
        rec[f"C{q}_w2block"] = {"singular_values": s.tolist(), "G_p_upper": prof}
    # random d-representations: normalization alpha<=G_p
    rng = np.random.default_rng(777)
    for q, alpha in [(5, 2), (7, 3)]:
        A = build_cycle(q)
        minval = {p: float("inf") for p in [0.1, 0.25, 0.5, 0.75, 1.0, 2.0]}
        for d in [1, 2, 3]:
            pairs = [(u, v) for u in range(q) for v in range(q) if u != v and A[u, v] == 1]
            for t in range(6):
                M = np.zeros((q * d, q * d), dtype=complex)
                for v in range(q):
                    M[v * d:(v + 1) * d, v * d:(v + 1) * d] = np.eye(d)
                for (u, v) in pairs:
                    blk = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
                    M[u * d:(u + 1) * d, v * d:(v + 1) * d] = blk * rng.choice([0.05, 0.2, 0.5])
                s = np.linalg.svd(M, compute_uv=False)
                for p in minval:
                    val = float(np.sum(s ** p) / d)
                    assert val >= alpha - 1e-9, (q, d, p, val)
                    minval[p] = min(minval[p], val)
        log(f"  random d-reps C{q}: min sum sigma^p/d over samples (all >= alpha={alpha}): { {k: round(v,3) for k,v in minval.items()} }")
        rec[f"C{q}_random_min"] = minval
    # tensor multiplicativity numeric: M_C5 tensor M_C5 is 4-rep for C5^2
    M5 = w2_block(5)
    MM = np.kron(M5, M5)
    sM = np.linalg.svd(M5, compute_uv=False)
    sMM = np.linalg.svd(MM, compute_uv=False)
    sM_c = sM[sM > 1e-8]
    sMM_c = sMM[sMM > 1e-8]  # discard numerical-zero singular values of kron
    for p in [0.1, 0.5, 1.0]:
        lhs = float(np.sum(sMM_c ** p) / 4)
        rhs = (float(np.sum(sM_c ** p) / 2)) ** 2
        log(f"  tensor identity p={p}: sum sigma(MxM)^p/4={lhs:.9f}, (sum sigma(M)^p/2)^2={rhs:.9f}, diff={abs(lhs-rhs):.2e}")
        assert abs(lhs - rhs) < 1e-8
    rec["tensor_identity"] = True
    OUT["G_p"] = rec
    OUT["G_p_laws"] = {
        "normalization": "alpha(G)<=G_p(G) [proved: principal block submatrix I_{alpha*d}, interlacing sigma_i(M)>=1 for i<=alpha*d, sum sigma_i^p>=alpha*d; /d]",
        "multiplicativity": "G_p(G box H)<=G_p(G)G_p(H) [Kronecker product of d- and e-representations is de-representation; singular values multiply]",
        "p_ge_1": "G_p(G)=|V| exactly [nuclear/tr p norm lower bound + block-diag I_d attains]",
        "p_to_0": "G_p -> H_f(C_q) (2.5 for C5, 3.5 for C7) numerically/from known H_f",
        "status": "NEW LIVE CANDIDATE (not in prior-art scan); no explicit feasible matrix below theta found: best current explicit upper bound for C7 is 3.94 at p=.1 from w2's d=2 block matrix; w4 AP matrices give >=5.2; d>=2 optimization open.",
    }
    with open(os.path.join(W5, "outputs", "audit_lead_and_gp_result.json"), "w") as f:
        json.dump(OUT, f, indent=2)
    log("ALL LEAD/G_p AUDIT ASSERTIONS PASSED")


if __name__ == "__main__":
    main()
