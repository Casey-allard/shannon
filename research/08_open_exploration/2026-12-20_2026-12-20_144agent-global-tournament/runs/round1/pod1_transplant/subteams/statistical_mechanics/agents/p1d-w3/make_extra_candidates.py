#!/usr/bin/env python3
"""Generate the four secondary killed candidate directories under candidates/."""
from __future__ import annotations

import json
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAND = HERE / "candidates"

POLYS_TEXT = '''POLYS = {
    "Kbar_2": [1, 2, 1],
    "Kbar_3": [1, 3, 3, 1],
    "Kbar_4": [1, 4, 6, 4, 1],
    "P3": [1, 3, 1],
    "C4": [1, 4, 2],
    "P6": [1, 6, 10, 4],
    "C9": [1, 9, 27, 30, 9],
    "Pet": [1, 10, 30, 30, 5],
    "C5": [1, 5, 5],
    "C7": [1, 7, 14, 7],
    "Cbar7": [1, 7, 7],
    "C5_sq": [1, 25, 200, 600, 575, 10],
    "C7_sq": [1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980],
    "C7_x_Cbar7": [1, 49, 833, 6027, 19257, 25823, 11515, 14],
}
KEYS = ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
        "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")
'''

HEAD = '#!/usr/bin/env python3\n"""Secondary killed Species-2 candidate evaluator (deterministic, stdlib only)."""\nfrom __future__ import annotations\n\nimport json\nimport math\n\n'
TAIL = '\n\nif __name__ == "__main__":\n    raise SystemExit(main())\n'


def write_candidate(name, manifest, eval_body):
    d = CAND / name
    d.mkdir(parents=True, exist_ok=True)
    (d / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    (d / "evaluate.py").write_text(eval_body, encoding="utf-8")


def main():
    # ---------------- theta-HC mixture ----------------
    body = HEAD + POLYS_TEXT + '''

def independence_value(poly, lam):
    out = 0
    for c in reversed(poly):
        out = out * lam + c
    return out


def fhc(poly, lam=500.0):
    return math.log(independence_value(poly, lam)) / math.log(1.0 + lam)


THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA = {
    "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
    "P3": 2.0, "C4": 2.0, "P6": 3.0,
    "C9": 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0)),
    "Pet": 4.0,
    "C5": math.sqrt(5.0), "C7": THETA7, "Cbar7": 7.0 / THETA7,
    "C5_sq": 5.0, "C7_sq": THETA7 ** 2, "C7_x_Cbar7": 7.0,
}


def main():
    s = 0.5
    values = {k: THETA[k] ** (1.0 - s) * fhc(POLYS[k], 500.0) ** s for k in KEYS}
    out = {"species": "species2", "candidate_id": "P1D-W3-THETA-HC-MIX-S05", "values": values,
           "diagnostics": {"s": s, "lambda": 500.0, "theta_values": THETA,
                           "defect_C5_sq": values["C5_sq"] - values["C5"] ** 2,
                           "defect_C7_sq": values["C7_sq"] - values["C7"] ** 2,
                           "defect_cross": values["C7_x_Cbar7"] - values["C7"] * values["Cbar7"]}}
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0
''' + TAIL
    write_candidate(
        "theta_hc_mixture",
        {
            "candidate_id": "P1D-W3-THETA-HC-MIX-S05",
            "species": "species2",
            "claim": "The controlled deformation phi_s(G)=theta(G)^{1-s} F_HC(G;500)^s at s=1/2 (geometric mixture of Lovasz theta and the hard-core free energy) passes Kbar_m, C5>=sqrt5, C7<theta(C7), Cbar7>theta(Cbar7) and complement product>=7, but its Kronecker submultiplicativity defect is identically that of F_HC (theta cancels); it fails on C5^2 and C7^2 and is killed.",
            "definitions": "For s in [0,1] and lambda>0 define phi_s(G)=theta(G)^{1-s} F_lambda(G)^s, where theta is the Lovasz theta number (multiplicative on the vertex-transitive graphs here) and F_lambda(G)=log I_G(lambda)/log(1+lambda). Both theta and F equal m on Kbar_m, so phi_s(Kbar_m)=m. theta values: theta(C5)=sqrt5, theta(C7)=7cos(pi/7)/(1+cos(pi/7))=3.3176672073940954, theta(Cbar7)=7/theta(C7)=2.109916264174742, theta(C5^2)=5, theta(C7^2)=theta(C7)^2, theta(C7 x Cbar7)=7.",
            "script": "evaluate.py",
            "source": {"pod": "pod1_transplant", "agent": "p1d-w3"},
            "novelty": {
                "closest_buckets": [3, 28, 1],
                "why_not_any_closed_bucket": "It is a nonlinear geometric mixture of the Lovasz theta point (bucket 3) with the hard-core log-partition free energy (bucket 28/1), not a fixed-level SDP, Hilbert/PSD norm, field/submodular Haemers rank, degree-2 RLT/Shor LP, or scalar 3-tensor functor. At s=0 it is the theta boundary point; s>0 is a controlled deformation. The theta-cancellation lemma shows every s>0 inherits the F_HC submultiplicativity defect, so it is killed.",
                "prior_art_queries": [
                    "Galois-twisted Lovasz candidate F_c geometric mean theta conjugate",
                    "hard-core pressure independence polynomial F_HC",
                    "Vrana asymptotic spectrum convex corner interpolation",
                    "W32.3 theta complement sacrifice window"
                ]
            }
        },
        body,
    )

    # ---------------- cluster truncation K=3 ----------------
    body = HEAD + POLYS_TEXT + '''

def kappas(poly, K):
    a = list(poly) + [0.0] * (K + 1)
    kap = [0.0] * (K + 1)
    kap[1] = a[1]
    for k in range(2, K + 1):
        acc = 0.0
        for j in range(1, k):
            acc += j * kap[j] * a[k - j]
        kap[k] = (k * a[k] - acc) / k
    return kap


def phi(poly, lam=0.1, K=3):
    kap = kappas(poly, K)
    return sum(kap[k] * lam ** k for k in range(1, K + 1)) / math.log(1.0 + lam)


def main():
    values = {k: phi(POLYS[k], 0.1, 3) for k in KEYS}
    out = {"species": "species2", "candidate_id": "P1D-W3-CLUSTER-TRUNC3-LAM01", "values": values,
           "diagnostics": {"lambda": 0.1, "order": 3,
                           "kappas": {k: kappas(POLYS[k], 3) for k in KEYS}}}
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0
''' + TAIL
    write_candidate(
        "cluster_trunc3",
        {
            "candidate_id": "P1D-W3-CLUSTER-TRUNC3-LAM01",
            "species": "species2",
            "claim": "The third-order Mayer/Ursell cluster truncation phi(G)=[kappa_1 lambda+kappa_2 lambda^2+kappa_3 lambda^3]/log(1+lambda) of log I_G(lambda) at lambda=0.1 passes Kbar_m validity and C5>=sqrt5 but gives phi(C7)=6.4876 far above theta(C7), failing Gate 3 and all three submultiplicativity checks; killed.",
            "definitions": "Expand log I_G(lambda)=sum_{k>=1} kappa_k(G) lambda^k (Ursell/Mayer cluster coefficients, formal-series recurrence k kappa_k = k a_k - sum_{j=1}^{k-1} j kappa_j a_{k-j} from I_G=sum a_k lambda^k). Define phi(G;lambda)=sum_{k=1}^3 kappa_k(G) lambda^k / log(1+lambda) at lambda=0.1. On Kbar_m, kappa_k=m(-1)^{k-1}/k, so phi(Kbar_m)=m(lambda-lambda^2/2+lambda^3/3)/log(1+lambda) >= m for 0<lambda<=1.",
            "script": "evaluate.py",
            "source": {"pod": "pod1_transplant", "agent": "p1d-w3"},
            "novelty": {
                "closest_buckets": [28, 1],
                "why_not_any_closed_bucket": "It is a truncated cluster/Mayer expansion of the hard-core log-partition function (nonlinear polynomial in the exact independence-polynomial coefficients), not a fixed-level Lasserre/Terwilliger SDP, Hilbert/PSD norm, field/submodular Haemers rank, degree-2 RLT/Shor LP, or scalar 3-tensor functor. It is killed on the nine-graph gate: C7 is far above theta and all three submultiplicativity defects are positive.",
                "prior_art_queries": [
                    "Mayer expansion virial hard-core independence polynomial",
                    "cluster expansion log partition function graph capacity",
                    "Ursell coefficients independence polynomial",
                    "F19-C1 hard-core pressure divergence"
                ]
            }
        },
        body,
    )

    # ---------------- Lee-Yang radius ----------------
    body = HEAD + POLYS_TEXT + '''

def durand_kerner(coeffs_low_to_high):
    """Roots of polynomial with real coefficients given low-to-high; machine precision."""
    coeffs = list(reversed(coeffs_low_to_high))
    n = len(coeffs) - 1
    a = [complex(c) / coeffs[0] for c in coeffs]
    R = 1.0 + max(abs(c) for c in a[1:])
    z = [R * complex(math.cos(2 * math.pi * (k + 0.37) / n), math.sin(2 * math.pi * (k + 0.37) / n)) for k in range(n)]
    for _ in range(4000):
        new = z[:]
        maxstep = 0.0
        for i in range(n):
            num = 0j
            for c in a:
                num = num * z[i] + c
            den = 1 + 0j
            for j in range(n):
                if j != i:
                    den *= z[i] - z[j]
            if abs(den) == 0.0:
                continue
            step = num / den
            new[i] = z[i] - step
            maxstep = max(maxstep, abs(step))
        z = new
        if maxstep < 1e-15:
            break
    return z


def leeyang_phi(poly):
    alpha = max(i for i, c in enumerate(poly) if c != 0)
    roots = durand_kerner([float(c) for c in poly[: alpha + 1]])
    r = min(abs(x) for x in roots)
    return alpha / r, alpha, r


def main():
    values = {}
    radii = {}
    for k in KEYS:
        v, alpha, r = leeyang_phi(POLYS[k])
        values[k] = v
        radii[k] = r
    out = {"species": "species2", "candidate_id": "P1D-W3-LEEYANG-RADIUS", "values": values,
           "diagnostics": {"lee_yang_radii": radii,
                           "definitions": "phi(G)=alpha(G)/r(G), r(G)=min modulus zero of I_G"}}
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0
''' + TAIL
    write_candidate(
        "leeyang_radius",
        {
            "candidate_id": "P1D-W3-LEEYANG-RADIUS",
            "species": "species2",
            "claim": "The Lee-Yang radius functional phi(G)=alpha(G)/r(G), where r(G) is the smallest modulus of a zero of the independence polynomial, passes Kbar_m and C5>=sqrt5 but gives phi(C7)=11.4058 far above theta(C7)=3.3177 and fails submultiplicativity; killed.",
            "definitions": "For a finite graph G let I_G(z)=sum_k i_k z^k. Define r(G)=min{|z|: I_G(z)=0} (Lee-Yang / independence-polynomial zero radius) and phi(G)=alpha(G)/r(G), where alpha(G)=deg I_G is the independence number. For Kbar_m, I=(1+z)^m so r=1 and phi=m. Zeros of the exact integer polynomials are computed to machine precision by Durand-Kerner iteration.",
            "script": "evaluate.py",
            "source": {"pod": "pod1_transplant", "agent": "p1d-w3"},
            "novelty": {
                "closest_buckets": [28, 1],
                "why_not_any_closed_bucket": "It is a Lee-Yang zero-radius scalar functional of the hard-core independence polynomial (bucket 28 Lee-Yang zeros), not a fixed-level SDP, Hilbert/PSD norm, field/submodular Haemers rank, degree-2 RLT/Shor LP, or scalar 3-tensor functor. Killed because r(C7)=0.26302377 makes phi(C7)=11.4058 far above theta and the zero radius is not submultiplicative.",
                "prior_art_queries": [
                    "Lee-Yang zeros independence polynomial radius C7",
                    "real-rooted independence polynomial zero radius",
                    "Shearer Lee-Yang radius hard-core",
                    "W1-STAT-03 Lee-Yang Newton degree test"
                ]
            }
        },
        body,
    )

    # ---------------- first Mayer virial ----------------
    body = HEAD + POLYS_TEXT + '''

NV = {"Kbar_2": 2, "Kbar_3": 3, "Kbar_4": 4, "P3": 3, "C4": 4, "P6": 6, "C9": 9, "Pet": 10,
      "C5": 5, "C7": 7, "Cbar7": 7, "C5_sq": 25, "C7_sq": 49, "C7_x_Cbar7": 49}
EDGES = {"Kbar_2": 0, "Kbar_3": 0, "Kbar_4": 0, "P3": 2, "C4": 4, "P6": 5, "C9": 9, "Pet": 15,
         "C5": 5, "C7": 7, "Cbar7": 14, "C5_sq": 100, "C7_sq": 196, "C7_x_Cbar7": 343}


def phi(nv, ne, lam=0.5):
    return nv - ne * (lam / (1.0 + lam)) ** 2 / math.log(1.0 + lam)


def main():
    lam = 0.5
    values = {k: phi(NV[k], EDGES[k], lam) for k in KEYS}
    out = {"species": "species2", "candidate_id": "P1D-W3-MAYER-VIRIAL1-LAM05", "values": values,
           "diagnostics": {"lambda": lam, "nV": NV, "nE": EDGES,
                           "definitions": "phi(G)=|V|-|E|(lambda/(1+lambda))^2/log(1+lambda)"}}
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0
''' + TAIL
    write_candidate(
        "mayer_virial1",
        {
            "candidate_id": "P1D-W3-MAYER-VIRIAL1-LAM05",
            "species": "species2",
            "claim": "The first-order Mayer/virial (low-density cluster) approximation phi(G)=|V(G)|-|E(G)|(lambda/(1+lambda))^2/log(1+lambda) at lambda=0.5 passes Kbar_m, C5>=sqrt5, Cbar7>theta(Cbar7), complement product and formal submultiplicativity only because it becomes negative on products; it gives phi(C7)=5.0818>theta(C7) and is killed at Gate 3 (C7 below theta).",
            "definitions": "Using log I_G(lambda)=|V|log(1+lambda)-|E|(lambda/(1+lambda))^2+O(lambda^3) for the hard-core gas and dividing by log(1+lambda) gives phi(G)=|V(G)|-|E(G)|(lambda/(1+lambda))^2/log(1+lambda) at lambda=0.5. Edge counts: C5^2 100, C7^2 196, C7 x Cbar7 343 (|E(G x H)|=n_G e_H+n_H e_G+2 e_G e_H).",
            "script": "evaluate.py",
            "source": {"pod": "pod1_transplant", "agent": "p1d-w3"},
            "novelty": {
                "closest_buckets": [1, 28],
                "why_not_any_closed_bucket": "It is a first-order Mayer/virial cluster approximation from statistical mechanics, not a fixed-level Lasserre/Terwilliger SDP, Hilbert/PSD norm, field/submodular Haemers rank, degree-2 RLT/Shor LP, or scalar 3-tensor functor. Killed at Gate 3: phi(C7)=5.0818>theta(C7); the formal submultiplicativity inequalities hold only because phi becomes negative on C5^2, C7^2 and C7 x Cbar7.",
                "prior_art_queries": [
                    "Mayer expansion virial hard-core graph",
                    "cluster expansion virial coefficients independence polynomial",
                    "first-order virial approximation hard-core lattice gas"
                ]
            }
        },
        body,
    )
    print("wrote extra candidates:")
    for p in sorted(CAND.iterdir()):
        print(" ", p.name)


if __name__ == "__main__":
    main()
