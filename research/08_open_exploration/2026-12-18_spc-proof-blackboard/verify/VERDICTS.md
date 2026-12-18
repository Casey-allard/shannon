# Adversarial verification of the SPC proof blackboard (2026-12-18)

Scope: the 54 claims of the five seats (marginals, spectral, basecases, hunter, theory). Every check below was rerun or reimplemented with my own code. It shares no code with any seat: `vlib.py` does its own integer Bareiss elimination and exact Fractions, `v_golden.py` has its own Q(√5) field, and the LPs and searches are new. Seat code was read only to recover definitions and supports. Run everything as
`PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch /home/callard/shannon/.venv/bin/python -B -W error <script>` from this folder. CPU only; nothing was committed.

Corridor: unchanged. SPC at s = 3/5 is **not** refuted. Several conclusions drawn from it are.

## 1. Cross-seat findings (the important part)

1. **Θ < 0 below the line, exactly.** Theory's S57 (s = 3/5, support 57) is an exact strict local KKT minimiser. It has m − T = −6.316e-5, C1 = +0.0696807863, **Θ = −0.0064413 (exact sign −)** and y = D/(2V_h) = 1.0188. Points on its branch are also exact strict minimisers below T(best-known m₂), with Θ < 0:
   - s = 123/200: C1 = 0.035686, Θ = −0.0280;
   - s = 31/50: C1 = 0.015463, Θ = −0.0396 (support 54);
   - s = 249/400: C1 = 0.011617, Θ = −0.0428 (support 51).

   (`v_points_s35.py`, `v_s615.py`.) Hence "Θ ≥ 0 below the line" (marginals-9) is false, and the "Θ-only route" (spectral-9, spectral key insight) is not "nearly sharp" but impossible. Below the line, C1 > 0 rests on 2Γ.
2. **The Lemma A / Lemma B split is dead, not squeezed.** D_o(S57) = 0.3494911 and R(S59) = 0.3142246 are both exact, and both points are strict minimisers below T. So no constants satisfy d* < r*. The window 0.3495 ≤ d* < r* ≤ 0.3508 in theory-10 is empty.
3. **X (= CC) does not separate, even on exact points.** X(S63) = 0.385200 and X(S57) = 0.418535, both below T, against X(witness) = 0.382089. This refutes theory-4's "on all known points the separating statistic is X" and strengthens marginals-6.
4. **Record below-line C1 at 3/5 is S57 (0.06968), not S59 (0.07738).** Both were verified exactly. The below-line C1 falls along the S57 branch to 0.0116 at s = 0.6225, crossing 1/φ (supports 57 → 54 → 51). So hunter-7's explanation (the decline is only the approach to the 1/φ fold) does not hold. Hunter-4's "lowest found" 0.0907 at s = 0.62 is a search result; the S57 branch gives 0.0155 there, exactly.
5. **q(111) < 0.06 (marginals-7) survives but is close.** Known exact below-line maxima are 0.05643 (S57, s = 3/5) and 0.05763 (S57 branch, s = 0.615). Both exceed the seat's own "adversarial maxima" 0.0529 and 0.0539. Spectral-10's point also reaches 0.0542. My kicked local search found nothing higher: 85 and 100 strict minima around S57 and its 0.615 branch point, none below the line with C1 ≤ 0 (`v_local_search.py`).
6. **y still separates, with a narrower gap.** S57 has y = 1.019 at 3/5 and its branch has 1.083 at 0.615, against the basin's 1.35–1.45 and 1.58–1.61. The x-factor does not separate (S57: x = 0.778).
7. **The plane L of basecases is the purest K0-null realisation.** Its q lives on a ∈ {0, 3} only. It is the cleanest strict-local KKT version of what marginals-11 attributes to the witness, and theory-2's real-root test fails on it (1 + 2z³ has complex roots).
8. **CSB had already been refuted** (discovery lab K-02 / T-02, n = 5 plateaus and n = 3 33-code branch). spectral.md's prior-art line "tested only at n = 2" is inaccurate. spectral-11 is an exact re-refutation at p*.

## 2. Verdict table

| id | seat status | verdict | reason (short) |
|---|---|---|---|
| marginals-1 | refuted | confirmed | exact: witness strict, C1 < 0, all gains > 0, below both half-intrinsic lines |
| marginals-2 | exact | confirmed | all six brackets BLK < witness < p* hold exactly; logic correct |
| marginals-3 | numerical | **refuted** | at s = 0.615 a C1<0 point has min MI_q(blocks) = 1.9407 > below-line max 1.9243 (own recomputation; also "mixed" in seat's separation.json) |
| marginals-4 | proved | confirmed | (i)–(iii) re-derived and exact at the witness for all 3 splits; (iv) residual ≤ 1.3e-15 by own quadrature |
| marginals-5 | exact | confirmed | d_k, marginal energies exact; "optimal" m₂ is best-known, not certified |
| marginals-6 | refuted | confirmed | S63 exact; S57 (X = 0.4185) refutes "CC separates" even more strongly |
| marginals-7 | conjecture | unverified | not refuted; known exact below-line max now 0.0564 / 0.0576, above the quoted maxima |
| marginals-8 | numerical | confirmed | both endpoints exact (S59; s = 0.615 point C1 = 0.026757, above the line, q111 = 0.0553) |
| marginals-9 | exact | **refuted** | S59 data exact, but "Θ ≥ 0 below the line holds only by 5.6e-4" is false (S57: Θ = −0.00644) and S57 has lower C1 |
| marginals-10 | numerical | confirmed | own recomputation: min gain −3.5e-17 / −1.0e-17, 3 zero-gain points per s |
| marginals-11 | exact | confirmed | q111 0.0699 / 0.0101 / 0.0122, diagonal mass 0.7011 / 0.7056, identity exact at all five points |
| spectral-1 | exact | confirmed | A, D, x, y, T, (m−T)/T reproduced exactly |
| spectral-2 | numerical | confirmed | true for the stated 19-point set; S57 (y = 1.019) and its branch (1.083) exceed the quoted maxima; y still separates |
| spectral-3 | proved | confirmed | identities re-derived and asserted exactly at 8 points; witness values reproduced |
| spectral-4 | proved | confirmed | trivial trace identity; x ∈ [0,1] at local minimisers |
| spectral-5 | numerical | confirmed | witness fibre slacks 1.641–2.063; p*, S63, S59, S57 in 1.66–2.55; split ratio 0.940 |
| spectral-6 | proved | confirmed (erratum) | C1 = −s²f''(0) holds exactly; but the displayed δ² coefficient is wrong (needs +E²/2) |
| spectral-7 | proved | confirmed | contrapositive plus exact gap +0.3939% |
| spectral-8 | numerical | confirmed | own LP (HiGHS and GLOP): v(0) = 0.0273842934, v(0.06) = 0.0277315916, T reached at c ≈ 0.207 |
| spectral-9 | exact | **refuted** | S59 replay exact, but "Θ-only route nearly sharp" is false: Θ < 0 below the line at S57 |
| spectral-10 | exact | confirmed | exact, and strictness now exact too (W_SS PD by Sylvester) |
| spectral-11 | refuted | confirmed | exact CSB failure at p* state (5,4,5), +0.061554; not the first refutation (K-02/T-02) |
| spectral-12 | conjecture | unverified | exact margins at p* (0.128404) and B (0.128595) and p1^⊗3 (−0.2748) reproduced; S57 violates on 42% of its mass |
| basecases-1 | proved | confirmed | identity re-derived; exact at 8 n = 3 points; n = 1 argument correct |
| basecases-2 | exact | confirmed | own symbolic classification of all 127 supports on (0,1) agrees; C1 ranges [0.1990, 0.2149], [0.0902, 0.1389] |
| basecases-3 | numerical | confirmed | own 6,000-start search at all 8 s gives the same minima and no C1 ≤ 0; 232 classes exact; saddle part not rerun |
| basecases-4 | proved | confirmed | hand proof re-derived; exact at 7 s: uniform weights, 294 equal slacks, C1 = 3q(3q−2) |
| basecases-5 | exact | confirmed | own n = 2 points: gaps +2.938e-7 … +4.09e-3, all exact sign + |
| basecases-6 | proved | confirmed | polynomial identity; m(L) = ϑ⁻³ = convex global value at u₁; C1 = −0.94442 |
| basecases-7 | numerical | confirmed | E(L) 0.7642, E(p₁)+E(p₂) 0.6222, slope 0.00701 vs observed 0.00702 |
| basecases-8 | numerical | confirmed | own probe: at 0.56 every move returns to L; at 0.6, 57 strict minima, none below the line |
| basecases-9 | numerical | **refuted** | second strict lattice orbit {(x,3x+j): j∈{0,2,4}} (exact strict at 0.5551–0.575; not in A's 28-element orbit); min-C1 part holds |
| basecases-10 | exact | confirmed | six classes at m₁², four with C1 = 2C1(p₁), two at 0.426852 and 0.428134 |
| basecases-11 | exact | confirmed | own Q(√5) arithmetic reproduces all four facts |
| basecases-12 | numerical | confirmed | pool κ/pos ≤ 0.576 below T, witness 1.0057, corr −0.838; n = 2 max 0.6403 |
| hunter-1 | exact | confirmed | own symbolic slacks: KKT exactly on (√2/2, 1); closed forms equal exact solve; 4 rational s below m₁m₂(q) |
| hunter-2 | refuted | unverified | rests on uncertified global m₂(s); own 20,000-start search agrees; "refuted" overclaims |
| hunter-3 | exact | confirmed | 37-state point exact: strict, C1 = −0.012325, m − m₁m₂(q) = −2.437e-4 |
| hunter-4 | numerical | confirmed | all ten listed minima exact; but the S57 branch at 0.62 has C1 = 0.0155 below the line |
| hunter-5 | proved | confirmed | formula re-derived; c_d and the 37-state value reproduced by hand |
| hunter-6 | proved | confirmed | bordered-inertia argument checked; no forbidden lines in 35 recorded minimisers |
| hunter-7 | numerical | **refuted** | data facts hold (22/35 at 0.618; 0.108), but the fold explanation is contradicted by the S57 branch |
| hunter-8 | exact | confirmed | own BFS of 20,000 codes; descent argument correct; (3040/91)^{1/3} = 3.2207 (not 3.2204) |
| theory-1 | proved | confirmed | identity exact at 8 points; S_self ≥ 0 always, > 0 whenever E > 0 |
| theory-2 | proved | confirmed | proof checked; p* Z(z) has complex roots; p₁^⊗3 gives D = −3E₁² exactly; S20 D_o = +0.0163 |
| theory-3 | exact | confirmed | all six numbers reproduced exactly |
| theory-4 | numerical | **refuted** | S63 (0.3852) and S57 (0.4185) are below T with X above the witness's 0.3821 |
| theory-5 | numerical | confirmed | own LP: m = T allows X = 0.960 (0.984 on a finer E-grid), q(a=3) = 0.200; m = m* allows X = 0.873 |
| theory-6 | proved | confirmed | two-line proof checked; identity to 2e-17 |
| theory-7 | numerical | confirmed | conclusion confirmed with an exact p (m ≤ T, D_o = 0.3706); 0.397 and 0.403 not reproduced |
| theory-8 | exact | confirmed | S57 exact strict minimiser, m/T = 0.99779330, C1 = +0.0696807863 |
| theory-9 | numerical | confirmed | branch points at 0.6, 0.615, 0.62, 0.6225 exact (best-known T); kicked searches agree |
| theory-10 | numerical | **refuted** | window empty: D_o(S57) = 0.34949 > R(S59) = 0.31422 |
| theory-11 | conjecture | unverified | meta-claim; consistent with everything found |

## 3. Details by claim

### marginals
- **m-1 confirmed.** Exact (`v_points_s35.py`): S62 is a strict local KKT minimiser (62 positive weights, min slack 3.544e-5, W_SS PD with 62 positive leading minors). m − T = +1.127584e-4. Gains are 1.81803, 1.83779, 1.85191 ×10⁻³ (relative 0.05950–0.06054). m < m₁·m(p_rest) and m < m(p_k)·m₂ in every split, and C1 < 0, so the conjecture is refuted.
- **m-2 confirmed.** BLK (m = T exactly; 100 states; strict; C1 = 0.47144) and p* (strict; C1 = 0.39592) bracket the witness strictly in all six statistics, exactly. The argument (a valid lemma would have to exclude BLK or p*) is correct.
- **m-3 refuted.** Own float recomputation of both pools (`v_pools.py`): 3,301 and 3,248 points, all strict; 141 and 143 below the line. At s = 0.6 the witness is strictly inside all 19 ranges. At s = 0.615 the C1<0 point with C1 = −0.04148 has min MI_q(blocks) = 1.9407, above the below-line maximum 1.92432; the seat's own separation.json marks this "mixed". So the literal claim that every C1<0 point lies strictly inside every range is false. The weaker statement survives: no single statistic separates all C1<0 points. The hull-test numbers were not rechecked.
- **m-4 confirmed.** (i) and (ii) are elementary; (ii) holds for any p, not only KKT points. (iii) bilinear expansion re-derived. All three hold exactly at the witness for every split. (iv): G = Sep − F has mixed partial −Cov_{q_t}(a_k, a_rest), and the integrand is bounded near σ = 0. Own 60×60 Gauss–Legendre gives residuals ≤ 1.3e-15 at the witness and p*, with I = 0.104–0.119 at the witness (claim 0.10–0.12).
- **m-5 confirmed.** d_k = 1.93079, 1.95055, 1.96467 ×10⁻³ (witness) and 1.94052e-3 (p*). Marginal energies match. Caveat: m₂ = m₂(S20) is best-known, not certified optimal.
- **m-6 confirmed.** S63 is exact: strict (min slack 1.196e-5), m − T = −5.905e-6, X = 0.385200 > 0.382089, C1 = 0.206243, 2V_h = 0.398793 against 0.204657. The s = 0.615 value 0.3976 is from the seat's ascent output. S57 (X = 0.418535) is a second exact counterexample.
- **m-7 unverified (conjecture, not refuted).** The pool maxima 0.0398 and 0.0527 are reproduced. The known exact below-line maxima are now 0.05643 (S57) and 0.05763 (S57 branch at 0.615), so the margin to 0.06 is 0.0036 and 0.0024. My kicked search found nothing higher.
- **m-8 confirmed.** At s = 0.6 the endpoint is S59 (exact). At s = 0.615 the endpoint (62 states) is exact: strict, C1 = 0.026757, m − T = +2.40e-4, q111 = 0.05529.
- **m-9 refuted.** S59's data are confirmed exactly: m − T = −2.953073e-5, C1 = 0.0773789, Θ = +5.592e-4, min slack 1.255e-4, λ_min 4.38e-3. But "Θ ≥ 0 below the line holds only by 5.6e-4" is false: S57 has Θ = −0.00644 exactly, and so do the branch points. S57 (C1 = 0.06968) also undercuts S59 as the record.
- **m-10 confirmed.** Own recomputation: min gain −3.5e-17 (0.6) and −1.0e-17 (0.615); exactly 3 points per s have zero gain.
- **m-11 confirmed.** Exact values as stated, and the identity Θ = 2V_h + ΣE_i² − X is exact at all eight points. Interpretive note: the K0 null is realised exactly by basecases' L.

### spectral
- **s-1 confirmed.** Exact: A = 0.294619731642, D = 0.296668771455, x = 0.560423420, y = 1.449588637. T = 4436224/154985611; (m−T)/T = +0.003939.
- **s-2 confirmed (for the stated set).** Caveat: S57 (y = 1.0188, x = 0.778) and the S57 branch (y = 1.0834 at 0.615) are exact below-line points outside the quoted y-ranges. Separation by y still holds.
- **s-3 confirmed.** All identities are asserted exactly in `vlib.stats`. Witness: q(a=3) = 0.069900, E_p[d] = 0.19434. p*: 0.010098 and −0.10924. The witness has 4 diagonal states (mass 0.104) with P(a=0|x) in 0.83–0.97.
- **s-4 confirmed.**
- **s-5 confirmed.** Witness F1 slacks 1.641–1.771 and F2 1.915–2.063. p*, S63, S59 and S57 fall in 1.657–2.547. Witness split ratio 0.9395.
- **s-6 confirmed, with an erratum.** Exact δ-expansion at the witness (`v_identities.py`): the δ² coefficient of m_{p_δ}(s+δ) is m((D + E²)/2 − 2V_h + ⟨u,Ku⟩)/s², not m(D/2 − 2V_h + ⟨u,Ku⟩)/s² as printed (the printed version is off by m E²/(2s²)). With the correct coefficient, −s²f''(0) = C1 exactly. With the printed one it would give 0.2527 instead of −0.00205. The headline identity and Φ ≥ C1 stand; the displayed formula must be corrected.
- **s-7 confirmed.**
- **s-8 confirmed.** Own Delsarte/DNN LP over symmetric D with D ≥ 0 and D̂ ≥ 0 (`v_lp.py`, `v_lp2.py`). HiGHS and GLOP agree to 10 digits. T is reached at c = 0.2074.
- **s-9 refuted.** The exact replay of S59 is correct (x = 0.6764, y = 0.9976, C1 ≈ 2Γ). The conclusion "the Θ-only route is nearly sharp" is overturned: below-line Θ < 0 occurs exactly at S57 and its branch, so the Θ route is impossible.
- **s-10 confirmed.** Exact strict local minimiser at s = 123/200 (61 states; W_SS PD exactly, which upgrades the float strictness). m − T = −1.7107e-5, C1 = 0.104626, Θ = 0.008804. Caveat: at the same s the S57 branch has C1 = 0.035686 below the line.
- **s-11 confirmed.** Exact: one violating state, 278 = (5,4,5), with d − u² = +0.0615539 and mass 0.0166. Prior art K-02 / T-02 had already refuted CSB numerically.
- **s-12 unverified (conjecture).** Exact margins at p* (0.128404) and B (0.128595) reproduced; p₁^⊗3 gives −0.2748 exactly. CSB1-violating mass: S59 0.322, S63 0.282, S57 0.419, witness 0.462. The tensor LP was not rechecked.

### basecases
- **b-1 confirmed.** Θ = V_h + Σ(Var h_i + e_i²) − κ is re-derived and asserted exactly at 8 points. At n = 1 an independent support has an outside vertex with at most one support neighbour, by counting for odd C₇, so it cannot be KKT for s < 1.
- **b-2 confirmed.** `v_n1.py` isolates the breakpoints of all 127 supports exactly. Below u₁ only the uniform point is KKT. On (u₁, 1/φ) and (1/φ, 1) there are 15 KKT points with one strict orbit each. The m formulas are confirmed symbolically.
- **b-3 confirmed.** All 232 classes are re-verified exactly (37 below m₁², 6 equal; min C1 0.108629; min Θ 0.043286). My independent search reproduces the minimum C1 at all 8 s and finds no C1 ≤ 0. The saddle descent was not rerun.
- **b-4 confirmed.**
- **b-5 confirmed.** At 7/10 my 13-state n = 2 point gives the gap +4.09e-3.
- **b-6 confirmed.**
- **b-7 confirmed.**
- **b-8 confirmed (numerical, own probe).**
- **b-9 refuted.** The orbit of A = {(x,3x+j): j = 0,1,2} has 28 members (brute force over 392 automorphisms). The seat's own scan reports 56 strict supports at s ≤ 0.575. B = {(x,3x+j): j ∈ {0,2,4}} is an exact strict local minimiser at s = 5551/10000, 14/25, 57/100 and 23/40, and is not in A's orbit. B has C1 = 0.067–0.090, so A's minimum and its strictness interval (u₁, ≈0.582) stand.
- **b-10 confirmed.**
- **b-11 confirmed.**
- **b-12 confirmed.** Note that κ/pos < 1 is equivalent to C1 > 0, so "κ separates" is a restatement of C1's sign.

### hunter
- **h-1 confirmed.**
- **h-2 unverified.** The exact parts hold. The statement "SPC is false on (1/√2, 0.8017)" needs m₂(s)_global ≥ m/m₁, which is 1.75–4.45 % below the best-known value, and is checked only on a grid. My own 20,000-start multistart reproduces m₂ = 0.0964138772, 49/505 and 0.0977080820 at 0.7075, 3/4 and 4/5. That is numerical support, not a certificate. If T is defined with the best-known product (as in the original SPC statement at 3/5), the four rational points are exact counterexamples.
- **h-3 confirmed.**
- **h-4 confirmed.** Includes the 0.705 dual-chain point (43 states, C1 = 0.046329). Caveat: the listed values are search results, not landscape minima.
- **h-5 confirmed.**
- **h-6 confirmed.**
- **h-7 refuted (explanatory part).**
- **h-8 confirmed.** The certified witness code has 3 unique-neighbour outside states at distance 1. My BFS found 20,000 plateau codes, none without such a state. Numerical slip: (3040/91)^{1/3} = 3.22065, not 3.2204; the comparison with 3.21883 still holds.

### theory
- **t-1 confirmed.**
- **t-2 confirmed.**
- **t-3 confirmed.**
- **t-4 refuted.** The per-direction split at the witness is 0.0198 / 0.0171 / 0.0182 / 0.0148, spread over all four directions as stated. The ratio statement is fine. The separation claim fails.
- **t-5 confirmed.** At m* the maximiser I found has q(a=3) = 0.177, not 0.20. LP optima are not unique, and this does not affect the conclusion.
- **t-6 confirmed.**
- **t-7 confirmed (conclusion).** My SLSQP was unreliable. Projected-gradient ascent (`v_theory7.py`) gives a rounded rational p with m ≤ T exactly and D_o = 0.3706. That is above the 0.351 floor quoted in the claim, and above S59's R = 0.314. The specific values 0.397 and 0.403 were not reproduced; the seat's SLSQP endpoint was not stored and ended at m/T = 1 + 2.6e-13.
- **t-8 confirmed.** Min slack 2.015e-4, λ_min 0.01139, 57 positive leading minors of W_SS.
- **t-9 confirmed.** Four points exact; beyond 1/φ, T uses the best-known 16-state m₂ (exact KKT, not certified global).
- **t-10 refuted.** The conclusion "only the coupled statement survives" is strengthened, not weakened.
- **t-11 unverified.**

## 4. Files

`vlib.py` (core) · `v_points_s35_supports.py` · `v_points_s35.py` · `v_s615.py` · `v_n1.py` · `v_n2.py` · `v_lattice2_orbits.py` · `v_lattice3.py` · `v_golden.py` · `v_hunter.py` · `v_m2_lines.py` · `v_lp.py` · `v_lp2.py` · `v_identities.py` · `v_theory7.py` · `v_pools.py` · `v_misc.py` · `v_misc2.py` · `v_local_search.py`.

Each script has a `.log` and a `.json` output next to it, and `v_theory7_best_p.npy` holds the D_o witness. The local searches write `v_ls_*.json/.log`; the C1free runs from L used an approximate T at 14/25, which is immaterial because only L itself was seen.

**Open item** that would settle hunter-2: a certified lower bound m₂(s) ≥ m/m₁ on [0.71, 0.80]. The DNN gives only ϑ⁻² = 0.0909 there.
