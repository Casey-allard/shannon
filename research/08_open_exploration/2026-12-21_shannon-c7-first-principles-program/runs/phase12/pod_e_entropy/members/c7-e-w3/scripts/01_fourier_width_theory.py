#!/usr/bin/env python3
"""Phase 12 (c7-e-w3): Rényi-2 uncertainty vs false Fourier-width lemma.

Conventions: unnormalized DFT hat p(xi)=sum_x p_x zeta^{xi.x}; N=7^n;
q_xi=|hat p(xi)|^2 / ||hat p||_2^2, where ||hat p||_2^2=N||p||_2^2.
Then:
  H2(p)+H2(q) >= ln N                          (Rényi-2 uncertainty)
  <=> sum_xi |hat p(xi)|^4 <= N ||p||_2^2      (upper quartic; probability sum=1).
Fourier-width (FW): H2(q) <= (n/3) ln7
  <=> sum |hat p|^4 >= N^{5/3} ||p||_2^4       (lower quartic).
Rényi + FW would imply ||p||^2<=N^{-2/3}=7^{-2n/3}.
But FW is FALSE on p∈P_n: p1, p2, p1^2, p1^3, p1⊗p2, p1^4, p2^2.
Tensor factorization: q_{p⊗r}=q_p⊗q_r, H2(q) additive, Σq^2 multiplicative;
so p1^{⊗n} violates FW for every n with H2(q)=n H2(q_p1).
Outputs outputs/01_fourier_width_theory.json.
"""
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)
LN7 = math.log(7.0)


def analyze(name, p, n):
    p = np.asarray(p, dtype=float)
    N = Q ** n
    F = np.fft.fftn(p.reshape((Q,) * n))
    mag2 = np.abs(F) ** 2
    normF2 = float(np.sum(mag2))
    normp2 = float(np.sum(p * p))
    assert abs(normF2 - N * normp2) < 1e-9 * max(1.0, normF2)
    q = mag2 / normF2
    H2p = -math.log(normp2)
    H2q = -math.log(float(np.sum(q * q)))
    sumq2 = float(np.sum(q * q))
    slack = H2p + H2q - n * LN7
    excess = H2q - (n / 3.0) * LN7
    margin = H2p - (2.0 / 3.0) * n * LN7
    lhs4 = float(np.sum(np.abs(F) ** 4))
    wild_rhs = (N ** (5.0 / 3.0)) * (normp2 ** 2)
    renyi_upper = N * normp2
    return dict(name=name, n=n, N=N, normp2=normp2, H2p=H2p, H2q=H2q,
                sumq2=sumq2, q_support=int(np.sum(q > 1e-12)),
                q_max=float(q.max()), q_min_positive=float(q[q > 1e-12].min()),
                uncertainty_sum=H2p + H2q, uncertainty_slack=slack,
                target_q=(n / 3.0) * LN7, q_excess=excess,
                target_p=(2.0 / 3.0) * n * LN7, p_margin=margin,
                slack_minus_excess=slack - excess,
                quartic_lhs=lhs4, renyi_upper=renyi_upper,
                wildcard_rhs=wild_rhs, quartic_ratio=lhs4 / wild_rhs,
                renyi_upper_ok=bool(lhs4 <= renyi_upper + 1e-9 * renyi_upper),
                fourier_width_holds=bool(H2q <= (n / 3.0) * LN7 + 1e-10),
                collision_holds=bool(normp2 <= 7.0 ** (-2.0 * n / 3.0) + 1e-12),
                factor_ratio=sumq2 / (7.0 ** (-n / 3.0)))


# p1 n1
su = U1
den = 5.0 - su - su * su
a = 1.0 / den; b = (1.0 - su) / den; c = (1.0 + su - su * su) / den
p1 = np.zeros(7); p1[[0, 1, 2, 3, 5]] = [a, b, b, a, c]
# p2 n2 from phase0 w1
with open(CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json") as f:
    n2rows = json.load(f)
p2 = np.array([r for r in n2rows if abs(r["s"] - U1) < 1e-12][0]["p"], dtype=float); p2 /= p2.sum()
# H n3
Hidx = np.array([x0 * 49 + x1 * 7 + x2 for x0 in range(7) for x1 in range(7) for x2 in range(7)
                 if (x0 + 2 * x1 + 3 * x2) % 7 == 0])
pH = np.zeros(343); pH[Hidx] = 1.0 / 49.0

points = [
    ("p1_n1", p1, 1),
    ("p2_n2", p2, 2),
    ("p1^2_n2", np.kron(p1, p1), 2),
    ("p1^3_n3", np.kron(np.kron(p1, p1), p1), 3),
    ("p1xp2_n3", np.kron(p1, p2), 3),
    ("H_n3", pH, 3),
    ("uniform_n1", np.ones(7) / 7.0, 1),
    ("uniform_n3", np.ones(343) / 343.0, 3),
    ("p1^4_n4", np.kron(np.kron(np.kron(p1, p1), p1), p1), 4),
    ("p2^2_n4", np.kron(p2, p2), 4),
]
rows = []
for nm, p, n in points:
    r = analyze(nm, p, n)
    rows.append(r)
    print("%-12s n%d H2p %.6f H2q %.6f sum %.6f slack %.6f excess %.6f margin %.6f norm2 %.7f bound %.7f FW %s ratio %.5f" % (
        nm, n, r["H2p"], r["H2q"], r["uncertainty_sum"], r["uncertainty_slack"], r["q_excess"],
        r["p_margin"], r["normp2"], 7.0 ** (-2.0 * n / 3.0), r["fourier_width_holds"], r["quartic_ratio"]))
    print("   q support %d qmax %.5f qsum2 %.7f wild_rhs %.6f lhs4 %.6f renyi_upper %.6f upper_ok %s" % (
        r["q_support"], r["q_max"], r["sumq2"], r["wildcard_rhs"], r["quartic_lhs"], r["renyi_upper"], r["renyi_upper_ok"]))

# tensor factorization checks
by = {r["name"]: r for r in rows}
checks = dict(
    H2q_p1p2=(by["p1xp2_n3"]["H2q"], by["p1_n1"]["H2q"] + by["p2_n2"]["H2q"]),
    H2q_p1_3=(by["p1^3_n3"]["H2q"], 3 * by["p1_n1"]["H2q"]),
    sumq2_p1p2=(by["p1xp2_n3"]["sumq2"], by["p1_n1"]["sumq2"] * by["p2_n2"]["sumq2"]),
    sumq2_p1_3=(by["p1^3_n3"]["sumq2"], by["p1_n1"]["sumq2"] ** 3),
    ratio_p1_n=(by["p1_n1"]["factor_ratio"], by["p1^2_n2"]["factor_ratio"], by["p1^3_n3"]["factor_ratio"], by["p1^4_n4"]["factor_ratio"]),
)
# p1^2 etc ratios should be r1^n
r1 = by["p1_n1"]["factor_ratio"]
checks["ratio_p1_power_check"] = [by["p1^2_n2"]["factor_ratio"] - r1 ** 2,
                                  by["p1^3_n3"]["factor_ratio"] - r1 ** 3,
                                  by["p1^4_n4"]["factor_ratio"] - r1 ** 4]

out = dict(constants=dict(u1=U1, theta=TH, ln7=LN7,
                          target_n1=LN7 / 3.0, target_n2=2 * LN7 / 3.0, target_n3=LN7,
                          p1_H2q=by["p1_n1"]["H2q"], p1_excess=by["p1_n1"]["q_excess"],
                          p1_H2p_margin=by["p1_n1"]["p_margin"], p1_uncertainty_slack=by["p1_n1"]["uncertainty_slack"]),
           rows=rows, tensor_checks=checks,
           theory=dict(
               renyi_uncertainty="H2(p)+H2(q)>=ln N; equivalently sum|hat p|^4 <= N ||p||_2^2 (probability sum=1)",
               fourier_width="H2(q)<=(n/3)ln7; equivalently sum|hat p|^4 >= N^{5/3} ||p||_2^4",
               decomposition="M_p:=H2(p)-(2/3)nln7 = S - E_q, where S=H2(p)+H2(q)-nln7>=0 and E_q=H2(q)-(n/3)ln7",
               one_way="FW (E_q<=0) => collision (M_p>=0) via S>=0. Converse false: p1 has E_q>0 but S>E_q.",
               tensor="q_{p⊗r}=q_p⊗q_r; H2(q_{p⊗r})=H2(q_p)+H2(q_r); sum q^2 multiplicative; so p1^{⊗n} violates FW for every n and ratio to target is r1^n."))
with open(OUT / "01_fourier_width_theory.json", "w") as f:
    json.dump(out, f, indent=1)
print("p1 factor ratio r1 =", r1)
print("tensor checks:", checks)
