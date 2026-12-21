#!/usr/bin/env python3
"""T-2 lead contribution: exact obstruction/taxonomy for quantum-derived
global graph functionals on the 14-key gate v6.

This script does not propose a gate-passing candidate.  It records the
Round-2 T-2 no-survivor theorem for the standard quantum/non-signaling
classes and verifies the exact inequalities on the final gate keys.
"""
from __future__ import annotations

import json
import math
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 70
PI = Decimal("3.141592653589793238462643383279502884197169399375105820974944592307816406286")


def cos_dec(x: Decimal) -> Decimal:
    term = Decimal(1)
    total = Decimal(1)
    x2 = x * x
    k = 1
    while True:
        term *= -x2 / Decimal((2 * k - 1) * (2 * k))
        nxt = total + term
        if nxt == total:
            return total
        total = nxt
        k += 1


def log2_dec(v: Decimal) -> Decimal:
    return v.ln() / Decimal(2).ln()


def main() -> int:
    c7 = cos_dec(PI / Decimal(7))
    theta7 = Decimal(7) * c7 / (Decimal(1) + c7)
    theta_bar7 = Decimal(1) + Decimal(1) / c7
    sqrt5 = Decimal(5).sqrt()
    c9 = cos_dec(PI / Decimal(9))
    theta9 = Decimal(9) * c9 / (Decimal(1) + c9)
    theta_bar9 = Decimal(9) / theta9
    theta_lb = Decimal("3.258840066218353")
    theta_pet = Decimal(4)  # Petersen is vertex-transitive, alpha=4 => theta=4
    theta_bar_pet = Decimal(10) / theta_pet

    # Known values on the 14 gate-v6 keys.
    theta_vals = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0,
        "C9": float(theta9), "Pet": float(theta_pet),
        "C5": float(sqrt5), "C7": float(theta7), "Cbar7": float(theta_bar7),
        "C5_sq": 5.0, "C7_sq": float(theta7 * theta7),
        "C7_x_Cbar7": 7.0,
    }
    chi_vals = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0,
        "C9": 4.5, "Pet": 5.0,
        "C5": 2.5, "C7": 3.5, "Cbar7": 7.0 / 3.0,
        "C5_sq": 6.25, "C7_sq": 12.25, "C7_x_Cbar7": 49.0 / 6.0,
    }
    alpha_vals = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0,
        "C9": 4.0, "Pet": 4.0,
        "C5": 2.0, "C7": 3.0, "Cbar7": 2.0,
        "C5_sq": 5.0, "C7_sq": 10.0, "C7_x_Cbar7": 7.0,
    }
    floor_theta_vals = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0,
        "C9": 4.0, "Pet": 4.0,
        "C5": 2.0, "C7": 3.0, "Cbar7": 2.0,
        "C5_sq": 5.0, "C7_sq": 11.0, "C7_x_Cbar7": 7.0,
    }
    sqrt5_f = math.sqrt(5.0)
    th7_f = float(theta7)
    thb7_f = float(theta_bar7)
    theta_lb_f = float(theta_lb)
    gate_file = Path(__file__).resolve().parents[5] / "checks" / "verify_candidate.py"
    gate_version = "2026-12-20-v7"
    if gate_file.is_file():
        for line in gate_file.read_text(encoding="utf-8").splitlines():
            if line.startswith("GATE_VERSION"):
                gate_version = line.split("=", 1)[1].strip().strip('"').strip("'")
                break

    def gate_failures(v: dict) -> list[str]:
        fail = []

        def chk(name: str, ok: bool) -> None:
            if not ok:
                fail.append(name)

        for key, lb in (("C5_sq", 5.0), ("C7", theta_lb_f), ("C7_sq", 10.0),
                        ("C7_x_Cbar7", 7.0), ("P3", 2.0), ("C4", 2.0),
                        ("P6", 3.0), ("C9", 4.0), ("Pet", 4.0)):
            chk(f"gate0.known_lower_bound.{key}", v[key] >= lb - 1e-14)
        chk("gate0.monotonicity.Cbar7_le_C5", v["Cbar7"] <= v["C5"] + 1e-12)
        chk("gate0.monotonicity.C5_le_C7", v["C5"] <= v["C7"] + 1e-12)
        chk("gate0.monotonicity.P3_le_Kbar_2", v["P3"] <= v["Kbar_2"] + 1e-12)
        chk("gate0.monotonicity.C4_le_Kbar_2", v["C4"] <= v["Kbar_2"] + 1e-12)
        chk("gate0.monotonicity.P6_le_Kbar_3", v["P6"] <= v["Kbar_3"] + 1e-12)
        chk("gate0.monotonicity.P6_le_C7", v["P6"] <= v["C7"] + 1e-12)
        for m in (2, 3, 4):
            chk(f"gate1.validity.Kbar_{m}", v[f"Kbar_{m}"] >= m - 1e-12)
        chk("gate1.submultiplicative.C5_sq",
            v["C5_sq"] <= v["C5"] * v["C5"] + 1e-12)
        chk("gate1.submultiplicative.C7_sq",
            v["C7_sq"] <= v["C7"] * v["C7"] + 1e-12)
        chk("gate1.submultiplicative.C7_x_Cbar7",
            v["C7_x_Cbar7"] <= v["C7"] * v["Cbar7"] + 1e-12)
        chk("gate2.C5", v["C5"] >= sqrt5_f - 1e-12)
        chk("gate3.C7_below_vartheta", v["C7"] < th7_f - 1e-9 * max(1.0, th7_f))
        chk("gate3.Cbar7_above_vartheta",
            v["Cbar7"] > thb7_f + 1e-9 * max(1.0, abs(thb7_f)))
        chk("complement_duality.C7_Cbar7", v["C7"] * v["Cbar7"] >= 7.0 - 1e-9)
        return fail

    known_points = {}
    for name, vals in (("theta", theta_vals),
                       ("chi_bar_f", chi_vals),
                       ("alpha", alpha_vals),
                       ("floor_theta", floor_theta_vals)):
        known_points[name] = {
            "values": vals,
            "failed_checks_v6": gate_failures(vals),
            "note": {
                "theta": "entanglement-sound Hilbert/Lovasz theta point; sits on the complement-duality boundary and fails only the strict Gate-3 separations",
                "chi_bar_f": "fractional clique cover / fractional packing / non-signaling one-shot collapse; fails Gate 3 on C7",
                "alpha": "independence number, not a spectral point; fails Gate 1 submultiplicativity and Gate 0/2/3/duality",
                "floor_theta": "Beigi integer ceiling on alpha*; not multiplicative and fails gate0 C7/Gate2/Gate3",
            }[name],
        }

    # Exact target interval and the theta-cap contradiction.
    target = {
        "theta_C7": str(theta7),
        "theta_Cbar7": str(theta_bar7),
        "theta_product": str(theta7 * theta_bar7),
        "theta_lb": str(theta_lb),
        "theta_C9": str(theta9),
        "theta_Cbar9": str(theta_bar9),
        "jump_j_theta": str(log2_dec(theta7 / Decimal(3))),
        "jump_jbar_theta": str(log2_dec(theta_bar7 / Decimal(2))),
        "jump_sum": str(log2_dec(Decimal(7) / Decimal(6))),
    }

    lemmas = {
        "lemma_theta_cap": {
            "statement": "If a 14-key functional phi satisfies phi(G) <= theta(G) on all gate graphs, then phi(Cbar7) <= theta(Cbar7) and Gate 3 (phi(Cbar7) > theta(Cbar7)+margin) fails. This covers theta, theta'=theta, theta^+=theta, tracial/state-level theta bounds, and any Lipschitz contraction collapsing to theta on C7/Cbar7.",
            "closed_buckets": [3, 10],
            "consequence": "No theta-capped quantum contraction can pass gate v6 on Cbar7."
        },
        "lemma_ns_collapse": {
            "statement": "Non-signaling zero-error assistance collapses to fractional packing chi_bar_f: C7=7/2, Cbar7=7/3; it fails Gate 3 on C7 (7/2 > theta(C7)).",
            "closed_buckets": [1],
            "consequence": "Any NS-derived functional that reduces to the one-shot NS capacity is killed."
        },
        "lemma_ea_sound_dilemma": {
            "statement": "Let phi be a normalized strong-product-submultiplicative graph functional that is an upper bound on the entanglement-assisted zero-error capacity: phi(G) >= Theta_*(G) for all G. Then phi(C7) < theta(C7) implies Theta_*(C7) < theta(C7), which is a strictly harder open problem (only Theta_*(C7) <= theta(C7) is known). Hence a T-2 survivor must either prove Theta_*(C7) < theta(C7) (new entanglement-assisted upper bound) or be entanglement-unsound.",
            "closed_buckets": [2, 3, 10, 28],
            "consequence": "All entanglement-sound PSD/tracial/operator-system routes on C7 are either theta-capped or open hard; no known entanglement-unsound quantum functional exists outside rank/Haemers (>=7/2 on C7)."
        },
        "lemma_rank_wall": {
            "statement": "Entanglement-unsound algebraic-rank/Haemers functionals over every field/division ring satisfy phi(C7) >= 7/2 > theta(C7), so they fail Gate 3 on C7.",
            "closed_buckets": [2, 16, 28],
            "consequence": "The known entanglement-unsound escape from the EA-sound dilemma does not meet Gate 3."
        },
    }

    out = {
        "agent": "pod1-qinfo",
        "round": 2,
        "workstream": "T-2 fresh quantum/non-signaling global functional",
        "gate_version": gate_version,
        "verdict": "No gate-passing T-2 survivor; precise obstruction theorem and known-point taxonomy. The only routes left open are (i) a new entanglement-assisted bound proving Theta_*(C7)<theta(C7) (open/harder), or (ii) a new entanglement-unsound non-rank functional beyond Buckets 1,2,3,10,16,28.",
        "known_points": known_points,
        "exact_target_window": target,
        "obstruction_lemmas": lemmas,
        "claimed_closed_assumption_breaks_attempted": [
            "Replace Hilbert/PSD theta by a tensor-spectrum/graph encoding (p1e-w1)",
            "Replace tracial/Hilbert state valuation by K_0/tracial operator-algebraic valuation (p1e-w2)",
            "Replace NS fractional packing by almost-quantum/contextual correlation polytopes (p1e-w3)"
        ],
        "no_survivor": True,
        "all_d_theorem_or_falsifier": "The obstruction lemmas are all-graph statements under their stated hypotheses; no gate-v6-passing T-2 candidate has an all-d proof. Any future candidate must escape the entanglement-sound dilemma by proving a new theta-unsound property or a new EA upper bound."
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
