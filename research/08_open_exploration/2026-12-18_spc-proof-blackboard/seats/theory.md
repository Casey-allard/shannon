# Theory seat: SPC through the literature lens

Scripts and data: `checks/theory/`. Corridor unchanged. No commit.

## Bottom line

1. **The obstruction is the over-dispersion of the replica conflict count.** At every KKT point, C1 = R − D_o:
   - R = 2⟨u,(2I−K)u⟩_p ≥ 2V_h ≥ 0;
   - D_o = Var_q(a) − E_q(a) = X − Σ_i E_i², with X = 2Σ_{i<j} Cov_q(a_i, a_j).

   The single-coordinate part, −Σ_i E_i², always helps, so C1 < 0 needs conflicts that are correlated across coordinates. At the witness these come from pairs adjacent in all three coordinates: q(a=3) = 0.070, against 0.010 at p*. This mass is spread over all four diagonal directions.
2. **No known inequality supplies SPC.** A new exact point squeezes the two-lemma split I proposed into a window of width 0.0013, so in practice it is dead. The two-point half cannot come from energy or Delsarte information; it needs the KKT structure.
3. **A new exact below-line point weakens the evidence for SPC.** It has support 57, m/T = 0.99779, is a strict local minimiser, and has C1 = +0.0697 exactly. The previous record below T was 0.180. On its branch C1 falls to 0.0116 at s = 0.6225, and the branch stays below T(s) for s ∈ [0.585, 0.625].

## 1. Prior art (`archive_search.py`)

Queries: Motzkin Straus; standard quadratic program; copositive KKT local minimiser; tensorization variance Efron Stein; Poincaré spectral gap product; Brascamp Lieb; product of own marginals; marginal collision bound; replica two-point; Bomze.

Hits used:
- `phase5/lc-proof`: its form (c), Θ = 2V_h + Σμ_i² − 2Σ_{i<j}Cov_q(a_i,a_j); Poincaré, Brascamp–Lieb and log-Sobolev routes closed.
- W4–W6: pencil and SOS routes closed; the pair-law version of C1 is false (C1 = −3/4); same-support global minimality is exactly K_T ⪰ 0; one-state copositivity cuts do not separate.
- W6_SP: the transform screen.
- stage19: a KKT-complementarity MILP for standard quadratic programs.
- `golden_check.py`: m₁ has a kink at s = 1/φ.

The split in item 1 is form (c) plus one line of algebra. What is new is its numerical behaviour, the real-rootedness link and the Lagrangian test.

## 2. Literature map

| Family | What it gives | Status here |
| :--- | :--- | :--- |
| Standard quadratic programs / ESS (Bomze 1997, 1998) | strict local min ⟺ K_T ≻ 0; global min ⟺ W − mJ copositive (co-NP-complete to test, Murty–Kabadi 1987) | only K_T (W6 §4.1) |
| Motzkin–Straus (1965) and regularisations (Bomze 1997; Hungerford–Rinaldi 2019) | at s = 1, local optima correspond to maximal independent sets | C1 ≡ 0 at s = 1; nothing reaches s = 0.6 |
| Efron–Stein (1981) | X = 0 at products of n = 1 points | C1 > 0 there; the optima are not such products |
| Approximate tensorisation / spectral independence (Marton 2019; Anari–Liu–Oveis Gharan 2020) | X ≤ (λ_max(Corr) − 1)·Σ_i Var(a_i) | O(1) constants: λ_max = 1.91 at the witness, 1.78 in the pool |
| Negative association (Joag-Dev–Proschan 1983; Borcea–Brändén–Liggett 2009) | would give X ≤ 0 | false: X = 0.108 at p*, 0.061 at p₁⊗p₂ |
| Real zeros / Poisson-binomial (Pitman 1997) | proposition below | misses p*: D_o(p*) = +0.0579 exactly |
| Delsarte two-point LP | X and m are two-point quantities | blind: m = T and X = 0.96 jointly feasible |

**Proposition (proved).** Let p be a KKT point and suppose z ↦ pᵀ(I+zA)^{⊗n}p has only real zeros. Then the q-law of a is Poisson-binomial, so D_o = −Σπ_j² and C1 ≥ 2V_h + Σπ_j² > 0.

## 3. Proposed architecture and tests (s = 3/5)

**Architecture.** SPC would follow from two lemmas with d* < r*:
- **Lemma A (over-dispersion cap):** m ≤ T ⇒ D_o ≤ d*.
- **Lemma B (response floor):** m ≤ T ⇒ R ≥ r*.

**Inequality offered for Lemma A (proved, weak duality).** Let μ = min over the simplex of pᵀ[W − λ(s²W″ − 2e₀sW′)]p. If μ > 0, then every p with m(p) ≤ T satisfies
D_o ≤ (1 − μ/T)/λ + e₀².

**Tests.**
- **Pool and adversarial search.** The pool has 3,265 strict local minimisers, 123 of them below T. Write S_self = R + ΣE_i². Below T in the pool: max X = 0.282, min S_self = 0.443. Adversarial descents below T: max X = 0.310, min S_self = 0.419. On 29 known below-T points: max D_o = 0.266, min R = 0.351. The two lemmas looked separated.
- **Lagrangian bound.** With μ found numerically, the best bound is 0.403. Maximising D_o by SLSQP over all p (no KKT condition) with m = T reaches 0.397. So even exact global values cannot cap D_o below 0.351. **Energy alone fails.**
- **The split is squeezed out.** The minimisers of the modified problems lie below T with D_o up to 0.375. Moving them to strict local minimisers of the original problem gave the support-57 point, with D_o = 0.3495 (exact) and R = 0.4192. Together with the float R floor of 0.3508, constants can only exist in the window 0.3495 ≤ d* < r* ≤ 0.3508. In practice only the coupled statement D_o < R, which is SPC itself, survives.
- **At s = 0.615**, on the C1-descent endpoints: max X = 0.337 against min S_self = 0.353.

## 4. The new exact point (s = 3/5)

Support, 0-based base-7: [9, 14, 22, 26, 39, 45, 49, 54, 60, 69, 73, 83, 85, 89, 90, 96, 100, 113, 123, 127, 136, 151, 160, 164, 173, 174, 176, 187, 189, 202, 204, 214, 218, 225, 227, 231, 240, 254, 255, 256, 265, 267, 272, 278, 291, 293, 301, 305, 306, 318, 320, 322, 325, 328, 331, 337, 342].

`exact_point_verify.py` checks, in exact rational arithmetic:
- every weight is positive;
- all 286 off-support slacks are positive;
- the tangent form is positive definite (56 positive Bareiss pivots);
- m < (31/101)·m₂(S20);
- C1 = +0.0696807863.

Kicked descents below T do not go lower: 0.0697 at s = 0.6, 0.0116 at s = 0.6225. Along the branch, m/T is smallest at s ≈ 1/φ only because T(s) kinks there.

## 5. Recommendations

- **The threshold is not structural.** Below T, C1 now reaches 0.07 at s = 0.6, while the witness sits 0.4% above T. A proof at n = 3 would need an exact finite classification of the aligned-conflict basins below T.
- **Hunter seat.** Seed searches with minimisers of W − λ(s²W″ − 2e₀sW′), λ ≈ 0.03–0.05 and e₀ ≈ 0.5–0.6. These seeds found what random multistart missed. Follow the branch over s ∈ [0.62, 0.63].
- **Spectral seat.** R is the spectral half; any proof must couple R with D_o.
- **Marginals seat.** Comparing p with the product of its own marginals does not separate: the ratio is 1.063 at the witness and 1.049–1.076 below T.
- **F6.** At global minimisers, certify the Argmin (W7-03) and evaluate C1 there (0.396 at p*), rather than routing through SPC.

## Claims

| id | Statement | Status |
| :--- | :--- | :--- |
| theory-1 | C1 = R − D_o, with R ≥ 2V_h ≥ 0 at every KKT point | proved; exact at S62, S87, S57 |
| theory-2 | Real zeros of the conflict polynomial ⇒ C1 > 0 | proved; p* not covered |
| theory-3 | Witness: D_o = 0.29667 > R = 0.29462 | computer-assisted (exact) |
| theory-4 | X, driven by q(a=3), separates the witness | numerical |
| theory-5 | Delsarte relaxation is blind | numerical (LP) |
| theory-6 | Lagrangian cap holds but reaches only 0.403; energy alone allows 0.397 | proved + numerical |
| theory-7 | Strict local minimiser with m < T and C1 = +0.0697 | computer-assisted (exact) |
| theory-8 | Its branch stays below T on [0.585, 0.625], with C1 ≥ 0.0116 | numerical |
| theory-9 | The two-lemma split survives only for 0.3495 ≤ d* < r* ≤ 0.3508 | numerical |
