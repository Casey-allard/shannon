# Seat: basecases (exact small cases and structure)

**Answer.** n = 1 is positive at every KKT point, by a two-line proof. n = 2 has no C1 ≤ 0 point at any of eight s values, so SPC(n = 2) holds without its threshold. The smallest n = 2 value, C1 = 0.029, comes from a translation-invariant lattice just above m₁². Its n = 3 analogue, the plane **L = {z = 2x + 3y}**, is a strict local minimiser with **C1 ≈ −0.95**. L sits **2.9e-7 above the SPC line at s = 0.555** and touches the line at u₁. SPC survives L, but barely.

**Prior art.** Searches run: "C1 n=2 local minimiser KKT enumerate", "m1 31/101 all supports n=1", "C1 negative n=2 strict local minimiser", "conditional covariance adjacency indicators", "golden ratio 1/phi P4 switch", "K0 null". What they turned up:
- `phase5/lc-proof` §3(c) has Θ = 2V_h + Σe_i² − 2Σ_{i<j}Cov_q(a_i,a_j), with n = 1 called "trivial" at three points.
- `stage18/round4` Thm 4B.1 and `../2026-12-18_golden-convergents/` (this session) cover the switch at 1/φ.
- `C1_N2_CERTIFICATE.md` covers the S20/S21 branch only.
- W5_C1 §7.2 has a non-KKT K0 null.
- W6_SP §2 has the face M_n at u₁.

None classifies n = 1, maps n = 2, or contains L.

## Results

**R1 (proved).** Var_q(a) − E = E_q[a(a−1)] − E², and a(a−1) = 2Σ_{i<j}a_ia_j since a_i ∈ {0,1}. The law of total covariance then gives
  **C1 = Θ + 2Γ,  Θ = V_h + Σ_i (Var_p h_i + e_i²) − κ,  κ = Σ_{i≠j} E_p[Cov_q(a_i,a_j | X)]**,
with h_i = E_q[a_i|X], e_i = E_q[a_i] and Γ = ½E_q[(h(X)−h(Y))²].
- κ is the only term that can be negative, and κ = 0 at products.
- At n = 1, C1 = 2V_h + 2Γ + E² ≥ E² > 0 at every KKT point, of any inertia, for all s ∈ (0,1). Every KKT support has an edge, because C₇ is odd and s < 1.

**R2 (exact; `n1_symbolic.py`, independently `n1_rational.py`).** All of n = 1 on (0,1): 17 dihedral orbits, polynomials in s, exact root isolation. Each regime has a single strict orbit, which is therefore global.

| s | strict local minimiser | m₁ | C1 | saddles |
|---|---|---|---|---|
| (0, u₁) | uniform | (1+2s)/7 | 0–0.277 | — |
| (u₁, 1/φ) | P4+K1 | (1+s−s²)/(5−s−s²) | 0.199–0.215 | uniform, P6 |
| (1/φ, 1) | P2+2K1 | (1+s)/(4+2s) | 0.090–0.14 | uniform, P4+K1 |

There are 15 KKT points at each of 19 rational s. C1 drops from 0.2148 to 0.0902 across 1/φ.

**R3 (search; exact signs; `n2_search.py`, `n2_exact.py`, `n2_summary.py`).** 4,000–20,000 multistarts, full single-swap closure, kicks, then closure again. Every class (up to 392 symmetries) was re-solved in rationals: weights > 0, strict complementarity, tangent pivots > 0.

| s | classes | m < m₁² | m = m₁² | min C1 | min C1, m ≤ m₁² | min Θ |
|---|---:|---:|---:|---:|---:|---:|
| 0.58 | 257 | 1 | 6 | 0.0291 | 0.2697 | 0.0231 |
| 0.60 | 232 | 37 | 6 | 0.1086 | 0.1086 | 0.0433 |
| 0.615 | 277 | 37 | 6 | 0.1170 | 0.1170 | 0.0480 |
| 0.65 | 438 | 59 | 51 | 0.1170 | 0.1184 | 0.0744 |
| 0.70 | 423 | 4 | 57 | 0.1235 | 0.1235 | 0.0867 |
| 0.80 | 188 | 5 | 59 | 0.0765 | 0.0765 | 0.0765 |
| 0.90 | 213 | 5 | 59 | 0.0838 | 0.0838 | 0.0838 |
| 0.97 | 213 | 5 | 59 | 0.0882 | 0.0882 | 0.0882 |

- **No C1 ≤ 0 anywhere; Θ > 0.** Descent over all KKT points, saddles included (`n2_kkt_descent.py`, about 10⁴ points at each of 3/5 and 0.58), finds min C1 0.109 / 0.029 at minimisers and ≥ 0.145 at saddles.
- **The minimum is a lattice:** {(x, 3x+j) : j = 0,1,2}.
  - C1 = 0.0291 at 0.58, κ/(positive part) = 0.88.
  - Strict only on (u₁, ≈0.582); `n2_lattice.py` checks all 889 lattice supports.
  - m/m₁² = 1.00001–1.0057, so it sits just above the line, as the witness does.
- **Non-products attain the line.** At 3/5, six classes have m = m₁² exactly; two of them have C1 ≠ 2C1(p₁).

**R4 (proved; exact checks in `lattice_L_exact.py`).** The lattice scan (`n3_lattice_probe.py`; 14,560 supports) finds only copies of L. Its 49 states are joined only by the moves ±(1,−1,−1), so W_LL is seven copies of I + s³A(C₇). Hence:
- **Strict local minimiser on (u₁, u₁^{1/3} ≈ 0.822).** p is uniform and m(L) = (1+2s³)/49. All 294 outside slacks equal (−s³+2s²+s−1)/49, which is > 0 iff s > u₁. The tangent form is PD iff s³ < u₁.
- **C1(L) = 3q(3q−2) < 0**, with q = 2s³/(1+2s³). For example, C1 = −31752/32041 at 3/5.
- **Barely above the line.** m(L) − m₁m₂ > 0 exactly at 7 rational s: 2.94e-7 at 0.555 (where W6-G2 certified m₂), 4.0e-5 at 0.56, 6.0e-4 at 3/5. Near u₁ the margin is ≈ 0.0070(s − u₁). The reason: d log m/ds = E/s on KKT branches, and at u₁, E(L) = 0.764 > E(p₁) + E(p₂) = 0.622.
- **At s = u₁, L is a global minimiser.** m(L) = ϑ⁻³ = m₃(u₁), since (1+2u₁)³ = 7(1+2u₁³), and there C1 = −0.944. So "C1 ≥ 0 at every global minimiser" fails at that endpoint. F6 should use (u₁, 0.6], or choose minimisers within the u₁ face.
- **Isolated.** At 7 values of s, its full single-move neighbourhood contains no other strict local minimiser (`lattice_L_neighbourhood.py`). Support-swap search cannot reach it.

**R5 (exact in ℚ(√5); `golden_exact.py`, `golden_n3_exact.py`).**
- The n = 2 branch S20 sheds {2,3}² exactly at 1/φ: four weights are exactly 0 there.
- The S65 branch ends at 1/φ with W_SS singular (rank 58/59).
- The 57-state basin and p* (rank 81/87) reproduce the golden-convergents results.

**R6 (numerical; `budget.py`, `kappa_pool.py`).** On the marginals seat's 3,301-point pool:
- Below T, κ/pos ≤ 0.58 (S59, which is not in the pool, has 0.78).
- The witness has κ/pos = 1.006 (κ = 0.360, versus 0.055 at p*).
- corr(κ, C1) = −0.84.

## What this rules in and out
- **Out: induction on n.** Levels 1 and 2 are positive, yet level 3 has L and the W6 witness. The line T must enter the argument.
- **Out: products and additivity.** The failures are non-products with κ ≈ positive part, and non-products also attain the line.
- **Out: a uniform gap m − T at C1 < 0 points.** L's gap → 0 at u₁.
- **In: one scalar.** Prove that m ≤ T implies κ < V_h + Σ(Var h_i + e_i²) + 2Γ. Near u₁, for branches leaving the face M₃, this reduces to comparing E with E(p₁) + E(p₂); L exceeds it by 0.142.
- **Next:** test face points near u₁ with E close to 0.622 (mixed-J planes, perturbations of L). This is the most dangerous region found for SPC.

| id | claim | status |
|---|---|---|
| basecases-1 | κ identity; n = 1 has C1 ≥ E² > 0 at every KKT point | proved |
| basecases-2 | n = 1 classification on (0,1) | computer-assisted (exact) |
| basecases-3 | no n = 2 strict local minimiser with C1 ≤ 0 (eight s) | numerical; signs exact |
| basecases-4 | L strict on (u₁, u₁^{1/3}), C1 < 0, m(L) > T at 7 rational s | proved; exact |
| basecases-5 | m(L) − T ≈ 0.0070(s − u₁); L ∈ Argmin m₃(u₁) with C1 = −0.944 | numerical; proved |
| basecases-6 | non-products at m = m₁² exactly | computer-assisted (exact) |
| basecases-7 | S20 and S65 degenerate exactly at 1/φ | computer-assisted (exact) |
| basecases-8 | κ figures | numerical |
