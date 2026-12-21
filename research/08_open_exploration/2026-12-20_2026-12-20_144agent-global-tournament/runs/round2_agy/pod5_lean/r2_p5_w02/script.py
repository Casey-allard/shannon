#!/opt/homebrew/opt/python@3.15/bin/python3
"""Independent exact-arithmetic verifier and Lean 4.32.2 certification runner
for r2_p5_w02: P_6 <=> Kbar_3 exact co-homomorphism equivalence and exact
Gate v7/v8 kills of P2-W22 (201/61 > 3) and p2_w11 (3.266140 > 3).
"""
from __future__ import annotations

import itertools
import json
import re
import subprocess
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE.parent / "staging" / "P6EquivKbar3.lean"
LOG_FILE = HERE / "compile_axiom.log"
OUT_FILE = HERE / "output.json"
LEAN_BIN = Path("/opt/homebrew/bin/lean")

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def adj_p6(u: int, v: int) -> bool:
    return abs(u - v) == 1


def adj_kbar3(u: int, v: int) -> bool:
    return False


def adj_c7(u: int, v: int) -> bool:
    return (u - v) % 7 in (1, 6)


def is_cohom(n_g: int, adj_g, adj_h, f: tuple[int, ...]) -> bool:
    for u in range(n_g):
        for v in range(n_g):
            if u != v and not adj_g(u, v):
                if f[u] == f[v] or adj_h(f[u], f[v]):
                    return False
    return True


def verify_cohom() -> dict:
    f_fwd = (0, 0, 1, 1, 2, 2)
    f_fwd_alt = (0, 0, 2, 2, 1, 1)
    g_bwd = (0, 2, 4)
    f_p6_c7 = (0, 0, 2, 2, 4, 4)
    f_p6_c7_alt = (0, 0, 4, 4, 2, 2)
    g_kbar3_c7 = (0, 2, 4)

    assert is_cohom(6, adj_p6, adj_kbar3, f_fwd)
    assert is_cohom(6, adj_p6, adj_kbar3, f_fwd_alt)
    assert is_cohom(3, adj_kbar3, adj_p6, g_bwd)
    assert is_cohom(6, adj_p6, adj_c7, f_p6_c7)
    assert is_cohom(6, adj_p6, adj_c7, f_p6_c7_alt)
    assert is_cohom(3, adj_kbar3, adj_c7, g_kbar3_c7)

    # Full enumeration of all 3^6 = 729 maps P_6 -> Kbar_3
    all_fwd = [
        f for f in itertools.product(range(3), repeat=6)
        if is_cohom(6, adj_p6, adj_kbar3, f)
    ]
    assert len(all_fwd) == 6
    for f in all_fwd:
        assert f[0] == f[1] and f[2] == f[3] and f[4] == f[5]
        assert len({f[0], f[2], f[4]}) == 3

    # Full enumeration of all 6^3 = 216 maps Kbar_3 -> P_6
    all_bwd = [
        g for g in itertools.product(range(6), repeat=3)
        if is_cohom(3, adj_kbar3, adj_p6, g)
    ]
    assert len(all_bwd) == 24
    indep_sets = sorted({tuple(sorted(g)) for g in all_bwd})
    assert indep_sets == [(0, 2, 4), (0, 2, 5), (0, 3, 5), (1, 3, 5)]

    return {
        "P6_to_Kbar3_witness": list(f_fwd),
        "P6_to_Kbar3_alt": list(f_fwd_alt),
        "Kbar3_to_P6_witness": list(g_bwd),
        "P6_to_C7_witness": list(f_p6_c7),
        "P6_to_C7_alt": list(f_p6_c7_alt),
        "Kbar3_to_C7_witness": list(g_kbar3_c7),
        "count_P6_to_Kbar3": len(all_fwd),
        "count_Kbar3_to_P6": len(all_bwd),
        "max_indep_sets_P6": [list(s) for s in indep_sets],
    }


def verify_p2_w22() -> dict:
    c = Fraction(4, 7)
    x_star = [Fraction(v, 201) for v in (61, 0, 49, 21, 21, 49)]
    y_star = [Fraction(v, 201) for v in (49, 21, 21, 49, 0, 61)]
    assert sum(x_star) == 1 and sum(y_star) == 1

    def eval_q(x):
        return sum(v * v for v in x) + 2 * c * sum(x[i] * x[i + 1] for i in range(5))

    def grad(x):
        out = []
        for i in range(6):
            nb = (x[i - 1] if i > 0 else Fraction(0)) + (x[i + 1] if i < 5 else Fraction(0))
            out.append(x[i] + c * nb)
        return out

    qx = eval_q(x_star)
    qy = eval_q(y_star)
    gx = grad(x_star)
    assert qx == Fraction(61, 201)
    assert qy == Fraction(61, 201)
    assert gx == [
        Fraction(61, 201),
        Fraction(440, 1407),
        Fraction(61, 201),
        Fraction(61, 201),
        Fraction(61, 201),
        Fraction(61, 201),
    ]
    assert gx[1] - qx == Fraction(13, 1407)

    # Exact rank-4 centrosymmetric (2+2) SOS matrix identity check (all 36 entries)
    M = [
        [Fraction(1 if i == j else 0) + (c if abs(i - j) == 1 else Fraction(0)) for j in range(6)]
        for i in range(6)
    ]
    sos_terms = [
        (Fraction(5, 118188), (-7, 60, -7, -7, 60, -7)),
        (Fraction(469, 118188), (7, 0, -11, -11, 0, 7)),
        (Fraction(1206, 118188), (7, 4, 0, 0, -4, -7)),
        (Fraction(2814, 118188), (0, 4, 3, -3, -4, 0)),
    ]
    for i in range(6):
        for j in range(6):
            lhs = M[i][j] - Fraction(61, 201)
            rhs = sum(w * vec[i] * vec[j] for w, vec in sos_terms)
            if (i, j) in ((1, 4), (4, 1)):
                rhs += Fraction(13, 147)
            assert lhs == rhs, f"SOS mismatch at ({i},{j}): {lhs} != {rhs}"

    phi_p6 = Fraction(1, 1) / qx
    assert phi_p6 == Fraction(201, 61)
    assert phi_p6 - 3 == Fraction(18, 61)

    return {
        "matrix_def": "M_G = I + (4/7) A_G",
        "Kbar3_q_min": "1/3",
        "Kbar3_phi": "3",
        "P6_witness_primary": [str(v) for v in x_star],
        "P6_witness_mirror": [str(v) for v in y_star],
        "P6_kkt_gradient": [str(v) for v in gx],
        "P6_kkt_dual_gap_v1": str(gx[1] - qx),
        "P6_q_min_exact": str(qx),
        "P6_phi_exact": str(phi_p6),
        "P6_phi_float": float(phi_p6),
        "gap_above_3_exact": str(phi_p6 - 3),
        "sos_common_denominator": 118188,
        "sos_rank": 4,
        "sos_nonneg_term": "20904 * x1 * x4 (13/147 * 2 * x1 * x4)",
        "sos_all_36_entries_exact": True,
    }


def verify_p2_w11() -> dict:
    a = Fraction(7, 4)

    def eval_t(x):
        return sum(v ** 3 for v in x) + a * sum(
            x[i] ** 2 * x[i + 1] + x[i] * x[i + 1] ** 2 for i in range(5)
        )

    x_tiny = [Fraction(v, 6) for v in (2, 0, 1, 1, 0, 2)]
    x_sharp = [Fraction(v, 734) for v in (198, 44, 125, 125, 44, 198)]
    assert sum(x_tiny) == 1 and sum(x_sharp) == 1

    t_tiny = eval_t(x_tiny)
    t_sharp = eval_t(x_sharp)
    bound_sq = Fraction(1000000, 3266140) ** 2

    assert t_tiny == Fraction(43, 432)
    assert t_tiny < Fraction(1, 9)
    assert t_sharp == Fraction(74139307, 790893808)
    assert t_sharp < bound_sq < Fraction(1, 9)

    return {
        "tensor_def": "T_G(7/4): T[i,i,i]=1, T[i,i,j]=T[i,j,i]=T[j,i,i]=(7/4)/3 on E(G)",
        "Kbar3_T_min": "1/9",
        "Kbar3_phi": "3",
        "tiny_witness": "1/6 * (2, 0, 1, 1, 0, 2)",
        "tiny_T_exact": str(t_tiny),
        "tiny_T_float": float(t_tiny),
        "tiny_phi_lb": float(t_tiny) ** (-0.5),
        "sharp_witness": "1/734 * (198, 44, 125, 125, 44, 198)",
        "sharp_T_exact": str(t_sharp),
        "sharp_T_float": float(t_sharp),
        "sharp_threshold_sq_exact": str(bound_sq),
        "sharp_phi_lb_certified": "3.266140",
        "sharp_phi_lb_float": float(t_sharp) ** (-0.5),
        "strictly_gt_3_266140": True,
        "strictly_gt_3": True,
    }


def verify_lean() -> dict:
    src = LEAN_FILE.read_text(encoding="utf-8")
    # Check code tokens excluding comments/docstrings
    code_only = re.sub(r"/-.*?-/", "", src, flags=re.S)
    code_only = re.sub(r"--.*", "", code_only)
    banned_hits = [
        tok for tok in ("sorry", "admit", "native_decide", "axiom ", "unsafe ")
        if re.search(rf"\b{tok.strip()}\b", code_only)
    ]
    assert not banned_hits, f"Banned tokens found in Lean code: {banned_hits}"

    t0 = time.monotonic()
    proc = subprocess.run(
        [str(LEAN_BIN), str(LEAN_FILE)],
        capture_output=True,
        text=True,
        check=False,
    )
    elapsed = time.monotonic() - t0
    combined = (proc.stdout + proc.stderr).strip()
    LOG_FILE.write_text(
        f"$ {LEAN_BIN} {LEAN_FILE}\n"
        f"exit_code={proc.returncode}\n"
        f"elapsed_seconds={elapsed:.3f}\n\n"
        f"{combined}\n",
        encoding="utf-8",
    )
    assert proc.returncode == 0, f"Lean compile failed:\n{combined}"

    axioms_map: dict[str, list[str]] = {}
    for line in proc.stdout.splitlines():
        m1 = re.match(r"'([^']+)' depends on axioms: \[(.*)\]", line.strip())
        m2 = re.match(r"'([^']+)' does not depend on any axioms", line.strip())
        if m1:
            axs = [a.strip() for a in m1.group(2).split(",") if a.strip()]
            axioms_map[m1.group(1)] = axs
            assert set(axs) <= ALLOWED_AXIOMS, f"Non-standard axiom in {m1.group(1)}: {axs}"
        elif m2:
            axioms_map[m2.group(1)] = []

    assert len(axioms_map) == 15, f"Expected 15 #print axioms lines, got {len(axioms_map)}"
    return {
        "lean_file": str(LEAN_FILE.relative_to(HERE.parent.parent.parent.parent.parent.parent)),
        "lean_exit_code": proc.returncode,
        "elapsed_seconds": round(elapsed, 3),
        "warnings": proc.stderr.count("warning:") + proc.stdout.count("warning:"),
        "banned_tokens": banned_hits,
        "theorem_axioms": axioms_map,
    }


def main() -> None:
    cohom = verify_cohom()
    w22 = verify_p2_w22()
    w11 = verify_p2_w11()
    lean = verify_lean()
    result = {
        "agent": "r2_p5_w02",
        "pod": "pod5_lean",
        "status": "proved (Lean)",
        "cohom": cohom,
        "P2_W22": w22,
        "p2_w11": w11,
        "lean": lean,
    }
    OUT_FILE.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
