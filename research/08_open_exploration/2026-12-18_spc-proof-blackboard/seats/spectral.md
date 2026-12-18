# Seat: spectral. What makes C1 negative, and what m ≤ T can reach

n = 3, s = 3/5 (0.615 as a stress test). Code and data: `checks/spectral/`. Corridor unchanged.

**Prior art** (`archive_search`, 8 queries): C1 = 2V_h(2−x−y) (W4_C1N3 §3); the spectral form and Θ via covariances (`phase5/lc-proof`); Θ = V_h − E_p[d] and CSB, tested only at n = 2 (discovery lab FP-1); W5_C1 §7; W6_C1 §4; the DNN bound 0.0273843 (W6_B3). Cross-seat: `seats/marginals.md` (S59; q(111)). The rest is new.

## 1. The witness

C1 = A − D, with A = 2⟨u,(2I−K)u⟩_p and D = Var_q(a) − E. Equivalently C1 = 2V_h(2−x−y), with x = ⟨u,Ku⟩_p/V_h ∈ [0,1] and y = D/(2V_h).

| point | (m−T)/T | A | D | V_h | x | y | q(a=3) | C1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| witness S62 | +0.394% | 0.2946 | 0.2967 | 0.102 | 0.560 | **1.450** | 0.070 | −0.0020 |
| S65 | +0.496% | 0.3163 | 0.2963 | 0.110 | 0.559 | 1.350 | 0.076 | +0.0199 |
| p* | −0.648% | 0.4538 | 0.0579 | 0.167 | 0.642 | 0.173 | 0.010 | +0.3959 |
| S59 (marginals seat) | −0.103% | 0.3142 | 0.2368 | 0.119 | 0.676 | 0.998 | 0.051 | +0.0774 |
| 19 below-line points | <0 | 0.314–0.463 | 0.058–0.266 | 0.119–0.183 | **0.521–0.762** | **0.173–0.998** | 0.010–0.051 | 0.077–0.396 |

The 19 below-line points are p*, B, the 16 C1-adversarial SPC chain ends and S59.

K_T's spectrum does not distinguish the witness:

| | witness | below the line |
|---|---:|---:|
| λ_min | 1.4e-3 | 2e-4 to 1e-2 |
| share of V_h at λ ≥ 0.98 | 0.30 | 0.22–0.62 |
| share of V_h at λ < 0.05 | 0.12 | 0.02–0.17 |

Of the two shape factors, only y is out of range; with the witness's x, every below-line y gives C1 > 0. At s = 0.615 the basin has y = 1.58–1.61, against y ≤ 0.97 below the line. **The sign comes from D, not from where u sits in the spectrum.**

## 2. What D consists of

Exact identities (checked by `verify_exact.py`):
- D = 2q(a=2) + 6q(a=3) − E² = −Σμᵢ² + 2Σ_{i<j}Cov_q(aᵢ,aⱼ) (the second form is lc-proof §3(c));
- D = V_h + E_p[d], where d(x) = Var_q(a|x) − E_q(a|x);
- hence **C1 = E_p[u² + g − d]**, where g(x) = Σ_y K_xy(h(x)−h(y))².

At the witness 6q(a=3) = 0.419 dominates D, and E_p[d] = +0.194 (p*: −0.109; at most +0.118 below the line). The deficit sits on **diagonal states**, whose q-neighbours differ in all three coordinates. Their conditional law of a is ≈ (0.83, 0, 0, 0.17), giving d ≈ 0.75 with u ≈ g ≈ 0. The p-mass with K(a=3|x) ≥ 0.1 is 0.39–0.43 in the basin and at most 0.26 below the line. This is the same object as the marginals seat's q(111).

## 3. What m ≤ T can reach

- **(a) Trace (proved).** K_xx = p_x/m, so tr K_T = 1/m − 1: m ≤ T is exactly tr K_T ≥ 1/T − 1. It constrains only the eigenvalue sum; D is not spectral.
- **(b) Fibres and marginals (numerical).** q(x_J = y_J) = Σ(fibre energies)/m, and each fibre energy is at least m_{3−|J|}·mass²; this is the only route I found from m ≤ T into the conflict law. It is slack by 1.41–2.78× everywhere, with the witness inside that range. The own-marginal ratio is 0.940 at the witness and 0.929–0.943 below the line, which agrees with marginals R1–R3.
- **(c) Derivatives in s (proved).** C1 = −s²f''(0) for the single test curve f(δ) = log m_{p(1−δu/s)}(s+δ). The s-envelope gives only E and Φ ≥ C1 (Φ − C1 = 1.749 at the witness).
- **(d) Precision.** SPC at (3, 3/5) is equivalent to "m > T for every strict local KKT minimiser with C1 ≤ 0". The exact witness has (m−T)/T = +0.394%, so a proof needs lower bounds on m accurate to 0.39% on that class. In the translation-invariant DNN relaxation (an LP), adding q(a=3) ≥ c raises the bound from 0.0273843 (c = 0, reproducing W6_B3) to only 0.02773 at c = 0.06, 3.1% below T. It reaches T only at c ≈ 0.21. **So the plain DNN cannot prove the marginals seat's step "m ≤ T ⟹ q(111) < 0.06".**

## 4. The spectral term carries the below-line margin

C1 = Θ + 2Γ, with Θ = 2V_h(1−y) and 2Γ = 2V_h(1−x) ≥ 0. My Θ-descents confined below the line stopped at Θ = 0.0765 (s = 3/5) and 0.0088 (s = 0.615; an exact point with C1 = 0.105, below the SPC record of 0.117). Both missed S59, which is reached only by crossing the line from above. Replayed exactly here by two independent routes, S59 has m < T, **Θ = +5.59e-4** and C1 = +0.0774. There C1 rests almost entirely on 2Γ = 0.077. The Θ-only route is therefore nearly sharp: any proof of SPC must control x + y jointly. At the witness x + y = 2.010; at S59 it is 1.674.

## 5. A pointwise target at global minimisers

- **FP-1's CSB, d(x) ≤ u(x)², fails at n = 3:** exactly at p* (state (5,4,5), d − u² = +0.0616), at p*⊗p₂, and on 17–46% of the mass at the adversarial below-line points.
- **CSB1, d(x) ≤ u(x)² + g(x)** (its average is C1), holds exactly at p* and B (margin 0.128 at every state), and numerically at the record points for n = 1–5 (margin ≥ 0.053) and at p*⊗p*, p₂^⊗3 and p*^⊗3. It is asymptotically tensor-stable: the excess of a product is Σ(dᵢ−wᵢ) − (Σuᵢ)² − (Σvᵢ)², and a balanced LP is negative for p₁, p₂ and p*.
- **CSB1 fails on 13–36% of the mass at every adversarial below-line minimiser,** including S59 (32%). It marks the deep basin, not the product line.

## Claims

| id | claim | status |
|---|---|---|
| spectral-1 | witness: A, D, x, y and (m−T)/T as in §1 | computer-assisted (exact) |
| spectral-2 | x and the K_T profile of the basin lie inside the below-line ranges; y does not | numerical |
| spectral-3 | D = 2q(a=2)+6q(a=3)−E² = V_h+E_p[d]; C1 = E_p[u²+g−d] | proved |
| spectral-4 | m ≤ T ⟺ tr K_T ≥ 1/T−1 | proved |
| spectral-5 | the fibre and marginal channels are slack and do not separate | numerical |
| spectral-6 | C1 = −s²f''(0) for one test curve; the s-envelope gives only E and Φ | proved |
| spectral-7 | SPC ⟺ m > T on {strict local minima, C1 ≤ 0}; needs 0.39% precision | proved |
| spectral-8 | DNN plus q(a=3) ≥ c: 3.1% below T at c = 0.06; reaches T at c ≈ 0.21 | numerical |
| spectral-9 | S59 replay: Θ = +5.59e-4, C1 = 0.0774, so the margin comes from 2Γ | computer-assisted (exact) |
| spectral-10 | s = 0.615: exact below-line KKT point, Θ = +0.0088, C1 = +0.1046 | computer-assisted (exact) |
| spectral-11 | CSB fails at n = 3 (exactly at p*) | refuted |
| spectral-12 | CSB1 holds at global minimisers | conjecture |

## Next

1. Target the full x + y < 2 below the line, not Θ.
2. Relaxations must carry KKT- or C1-structure; the plain DNN cannot see diagonal mass.
3. Test CSB1 at other s in [u₁, 0.6] and on the n = 4 cluster just above p₂⊗p₂.
