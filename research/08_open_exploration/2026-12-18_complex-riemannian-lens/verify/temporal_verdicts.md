# TEMPORAL seat: adversarial verdicts

Campaign `2026-12-18_complex-riemannian-lens`, verifier pass of 2026-12-18 on `seats/temporal.md`.
Corridor unchanged: 3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) ≈ 3.3176672073940954. Nothing here decides Θ < ϑ or Θ = ϑ.

## How this was checked

The scripts are `verify/temporal_adv_*.py`. Each one has its output next to it as `.out.txt`, plus `.json` where
there is data. They share only my helper `verify/temporal_adv_lib.py`, which I wrote for this pass. No code was
imported or copied from `checks/temporal_*.py`. Every script runs with
`PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch CUDA_VISIBLE_DEVICES= .venv/bin/python -B -W error`,
CPU only, in under 4 minutes each.

Where the seat's method could be avoided, it was:

| seat | this verifier |
| :--- | :--- |
| SymPy symbolic algebra | own polynomial arithmetic over Q; determinants by exact elimination at integer points plus Newton interpolation; brute-force bitmask enumeration of matchings and independent sets; 60-digit mpmath |
| Bareiss leading minors | exact symmetric elimination with 2×2 pivots, giving the full inertia (n₊, n₋, n₀) |
| SymPy `QQ<sqrt5>` | own number-field class Q[t]/(f), with exact zero test and a rigorous sign test (rational root enclosure of width 2⁻⁴⁰⁰); used for Q(√5), Q(√2), Q(α) |
| seat's lists for derived points | rebuilt by my own active-set tracking and a new monotone primal active-set descent, then compared with the seat's lists |
| seat's lowest-branch multistart | my own multistart (random Dirichlet starts plus monotone descent) |
| — | original supports read from their sources: `c1_exact_check.py` lists, and `W4_C1N3.md` Appendices A and B |
| seat's polyplet census | own enumeration; Sturm isolation over Q; minimal-polynomial degrees cross-checked by 250-digit PSLQ |

Literature checked with the reference-lookup tool:
- Haynsworth, Linear Algebra Appl. 1 (1968), DOI 10.1016/0024-3795(68)90050-5: verified.
- Godsil and Gutman, J. Graph Theory 5 (1981), DOI 10.1002/jgt.3190050203: verified.
- OEIS A030222, fetched as text on 2026-12-18: "Number of n-polyplets (polyominoes connected at edges or corners); may
  contain holes", 1, 2, 5, 22, 94, 524, 3031, …: verified.

## Verdict table

| id | verdict | short reason | script |
| :--- | :--- | :--- | :--- |
| TMP-1 | confirmed | every identity re-derived independently, k ≤ 16 | `temporal_adv_paths.py` |
| TMP-2 | confirmed (note) | proof correct; the inertia formula needs "off resonance", as in Prop 2(v) but not in the JSON wording | `temporal_adv_paths.py` |
| TMP-4 | confirmed | exact for n = 3..12; Q(√5) value; Kronecker eigenvalue argument | `temporal_adv_paths.py` |
| TMP-5 | confirmed | explicit integer Q, exact null vector, walk counts up to t = 39 | `temporal_adv_paths.py` |
| TMP-6 | confirmed | proof checked line by line, with 585-point inertia tests; the PSD part and the extension step are Stage 27 Prop 2.2 | `temporal_adv_lemma.py` |
| TMP-7 | confirmed (scope note) | window identification exact; Corollary 4 is vacuous for n = 1, 2 | `temporal_adv_lemma.py` |
| TMP-8 | confirmed | 31 distinct named points exactly strict, 0 violations, all table entries reproduced | `temporal_adv_points.py`, `temporal_adv_lemma.py` |
| TMP-9 | confirmed (note) | exact inertia (57, 6, 0) at 34/55 and 0.6185; the six 4-runs overlap | `temporal_adv_points.py` |
| TMP-10 | confirmed | S57g found independently as the lowest of 18 descents; all exact values reproduced | `temporal_adv_points.py` |
| TMP-11 | confirmed | everything exact in Q(√5), including both one-sided slopes | `temporal_adv_points.py` |
| TMP-12 | confirmed (attribution note) | exact identities; the tip weight is also prior (Stage 18) | `temporal_adv_n2.py` |
| TMP-13 | **partially** | all mathematics exact; but the degree-6 polynomial is prior (Stage 18 Thm 4B.2), not new | `temporal_adv_n2.py` |
| TMP-15 | **partially** | upward part confirmed; "72 continuous events" is wrong: 8 events are non-simple jumps | `temporal_adv_n3branch.py` |
| TMP-16 | confirmed | exact at all three junctions, on my supports and on the seat's | `temporal_adv_n3branch.py`, `temporal_adv_points.py` |
| TMP-17 | confirmed (numerical) | C1 track reproduced to 2e-16; kink drops reproduced at exact limit points | `temporal_adv_n3branch.py`, `temporal_adv_points.py` |
| TMP-18 | confirmed | 648 / 89 / 4 + 9 + 76 / 1-8-64-3 / degrees all reproduced; family rules hold on wider families (planar) | `temporal_adv_shapes.py` |
| TMP-19 | confirmed | all binding thresholds and histograms reproduced; the degree-28 number confirmed | `temporal_adv_points.py` |
| TMP-20 | confirmed | algebraic identities proved below; 6000 + 500 + 300 numeric cases | `temporal_adv_shapes.py` |
| TMP-21 | **partially** | true for odd N only; false "in general" (even N give u₁ = 1/2) | `temporal_adv_paths.py` |
| TMP-22 | **partially** | premises verified; the "cannot decide" conclusion is a sound assessment, not a proof | `temporal_adv_lemma.py`, `temporal_adv_points.py` |
| TMP-24 | unverified | labelled speculation; its premises are checked | `temporal_adv_paths.py` |
| TMP-25 | confirmed | exact chains and zero sums; n > 3 follows by tensoring (not stated by the seat) | `temporal_adv_points.py`, `temporal_adv_n3branch.py` |

## Findings the orchestrator should act on

1. **TMP-15, the wording "72 continuous weight/slack events" is wrong.** Below 3/5 the followed branch has
   8 non-simple continuations, where m jumps downward at the same s:

   | s | m jump |
   | --: | --: |
   | 0.562875 | −4.6e-8 |
   | 0.562851 | −3.2e-9 |
   | 0.561396 | −5.0e-8 |
   | 0.558806 | −3.2e-8 |
   | 0.558442 | −1.85e-6 |
   | 0.557171 | −7.2e-7 |
   | 0.556044 | −1.7e-9 |
   | 0.555727 | tiny (−3.6e-11 here, −3.6e-9 in the seat's run) |

   My independent continuation finds the same 8 events. The seat's own `checks/temporal_kinks_n3.json` (down events)
   shows the same 8 jumps, and §5.3 of the seat mentions "8 small non-simple continuations". So the claim summary
   contradicts its own evidence. The count 72 depends on how simultaneous changes are counted: the seat uses one row
   per state, and my merged count is 65. Everything else in TMP-15 holds.
2. **TMP-13, attribution.** The degree-6 polynomial 4s⁶−4s⁵+3s⁴−s³−5s²+s+1 is not new. Stage 18 Thm 4B.2
   (`research/02_discovery_stages/stage18/round4/asymptotic_r4b.md` L71, L78) states
   w₍₀,₀₎(α) = (4α⁶−4α⁵+3α⁴−α³−5α²+α+1)/(4α⁸−4α⁵−5α⁴−α³−α²+α+1) and puts the 21 → 20 extinction at its root.
   I verified this identity exactly on S21. The seat's §5.2 table labels the polynomial "(new)". What is genuinely new
   in TMP-13:
   - the α pin, the root of s⁴−s³+s²+s−1;
   - the exact crossing 0.671462, the root of 4s³+4s²−3s−1, which corrects Stage 30's boundary 0.677. The correction
     is confirmed.
3. **TMP-21 overgeneralises.** u₁(C_N) = σ_{N−1} holds exactly when N is odd. For even N, C_N is bipartite, λ_min = −2,
   and u₁(C_N) = 1/2 ≠ σ_{N−1}. I checked N = 4, 6, 8, 10, 12. All of the seat's own tests (N = 5, 7, 9, 11) are odd.
4. **The continuations are not unique.**
   - From the 63-state saddle at 34/55, descent reaches a cluster of 18 strict 57-state minima, all subsets of S87.
     S57g is the lowest of them.
   - Past α and past 1/√2, my continuation chose supports S51 and S45 that differ from the seat's and are not images
     under any of the 16,464 symmetries of C₇³. They have identical KKT systems, with the same m(s) to 7e-18 and the same
     sorted weights. Both choices pass every exact junction test.
   - So m and the event list are well defined; "the" continuation support is a choice.
5. **Corollary 4 (TMP-7) is vacuous for n = 1, 2.** At s = 1, an outside vertex y with exactly one neighbour x in S
   gives f constant along e_y − e_x. So a strict local minimiser needs an independent set in which every outside vertex
   has at least 2 neighbours in it. CP-SAT shows that none exists for n = 1 or n = 2. One exists for n = 3: a 33-element
   set, re-checked. The corollary is true, but for n ≤ 2 every minimiser at s = 1 is non-strict.
6. **The six golden 4-runs of p* overlap.** Their union has 19 states, not 24. They are still linearly independent and
   span ker W_S87(1/φ) exactly. "One negative pivot per golden 4-run" (TMP-9) is therefore a count match (6 runs,
   Morse index 6), not a decomposition into disjoint blocks.

## Per-claim details

**TMP-1, confirmed.** Script `verify/temporal_adv_paths.py`. The proof was read: (i) expansion along the last row;
(ii) U_k parity; (iii) the forest case of Godsil–Gutman (citation verified); (iv) the Schur complement. All four are
correct. Independent recomputation:
- D_k computed directly as det T_k (interpolated from exact determinants) satisfies the recurrence and the transfer form
  (D_k, D_{k−1}) = M^k(1, 0) for k ≤ 16.
- s^kU_k(1/(2s)) from the Chebyshev recurrence agrees; the trigonometric form agrees at 8 values of s > 1/2 to 1.4e-47.
- Brute-force independent sets of P_{k−1} and matchings of P_k agree for k ≤ 12.
- Exact LDL pivots at 8 rational s, k = 12.
- The series of 1/(1 − t + s²t²), expanded as Σ_j (t − s²t²)^j, agrees through t¹⁶.
- D_k(i) = F_{k+1} for k ≤ 16, by Gaussian-integer evaluation.

**TMP-2, confirmed (with a wording note).** Script `verify/temporal_adv_paths.py`. The proof is correct:
- z₀ solves d² − d + s² = 0 with |z₀|² = s², and g′(z₀) = s²/z₀² = e^{−2iθ};
- N^q = [[U_q, −U_{q−1}], [U_{q−1}, −U_{q−2}]] at argument λ/2 = cos(π/q) equals −I, and N^j = ±I iff q | j.

Checks:
- 60-digit tests of the fixed point and derivative at 8 values of s;
- N^q = −I with no smaller power ±I, for q = 3..12;
- the smallest positive root of D_k is σ_k (exact Sturm count plus exact signs of the leading minors), k = 2..12;
- the golden pivot orbit 1, 1/φ, 1/φ², 0, exact in Q(√5);
- 1500 random (s, k) with #negative pivots = #negative eigenvalues = ⌊(k+1)θ/π⌋.

Note: the inertia formula needs the qualifier "off resonance", which Prop 2(v) has and the JSON statement drops. At
s = σ_k, ⌊(k+1)θ/π⌋ = 1, but T_k is PSD with no negative eigenvalue.

**TMP-4, confirmed.** Script `verify/temporal_adv_paths.py`.
- det(I + sA(C_n)) was interpolated from exact determinants and equals tr Mⁿ − 2(−s)ⁿ for n = 3..12, and equals
  2sⁿ(cos nθ − (−1)ⁿ) numerically.
- The factorisation (2s+1)(s³−2s²−s+1)² is exact.
- The roots are −1/2 and −1/(2cos(2πj/7)); the Sturm count on (0, 1] is 1, at u₁.
- The value at 1/φ is (47√5 − 105)/2 exactly, positive.
- At 1/φ every eigenvalue of I + sA(C₇) is nonzero (min |λ| = 0.1137). Eigenvalues of a Kronecker power are products,
  so every W_s^{⊗n} is nonsingular there.

**TMP-5, confirmed.** Script `verify/temporal_adv_paths.py`.
- det T₄ = (1−s−s²)(1+s−s²).
- Take Q = R/√2 with R the integer matrix whose columns are (0,1,1,0), (1,0,0,1), (0,1,−1,0), (−1,0,0,1). Then
  RᵀR = 2I and RᵀA(P₄)R = 2(F ⊕ −F); the F block sits on mirror-even modes.
- (1, −φ, φ, −1) is an exact null vector of T₄(1/φ) in Q(√5) and is odd under the mirror.
- (I − sF)⁻¹₁₂ = s/(1−s−s²), whose series coefficients are Fibonacci.
- σ_k = 1/ρ(A(P_k)).
- The number of walks from an end of P₄ is F_{t+1} for t ≤ 39.

**TMP-6, confirmed.** Script `verify/temporal_adv_lemma.py`. Line-by-line check of the proof:
1. KKT on S: correct.
2. f(p + tv) − f(p) = t²vᵀW_SS v, because vᵀWp = m·Σv = 0: correct.
3. Strictness gives vᵀW_SS v > 0 on T_S: correct.
4. R^S = span(p) ⊕ T_S is W-orthogonal, since pᵀWv = m·1ᵀv = 0. Hence W_SS is congruent to diag(m) ⊕ W|T_S, and
   m ≥ Σp_i² > 0 because W is entrywise nonnegative with unit diagonal (s ≥ 0): correct.
5. f(q) − f(p) = 2Σ_{y∉S} v_y·slack_y + vᵀWv holds exactly (it uses Σv = 0), and the bound gives a strict minimum
   for small v ≠ 0: correct.
6. M = D^{1/2}W_SS D^{1/2}/m is congruent to W_SS, M√p = √p, and K_T = M restricted to √p^⊥, so
   In(M) = (1, 0, 0) + In(K_T): correct.

The K_T convention matches `golden_n3.py` `lam_min`.

Numerical tests:
- At 585 face-KKT points (n = 1, 2, 3; 93 of them indefinite): In(W_SS) = (1, 0, 0) + In(W|T_S),
  n₋(K_T) = n₋(W_SS), and λ_min(K_T) > 0 iff W_SS is PD.
- The converse: at 138 strict n = 2 points, random feasible perturbations never decrease f.
- All 76 indefinite n = 1 KKT points have a feasible descent direction.

Prior art: Stage 27 Prop 2.2 (`spectrum_proposals.md` L172–175) contains the PSD statement and exactly the
step-4 extension argument. The new parts (strict ⇒ PD, the converse, the inertia equality) are elementary variants,
as the seat says.

**TMP-7, confirmed (scope note).** Script `verify/temporal_adv_lemma.py`.
- The window identification holds exactly on 6101 fibre runs of random n = 2 and n = 3 supports: each block is
  I + sA(P_k), a full fibre gives I + sA(C₇), and distinct runs are uncoupled.
- The ladder bounds follow from Lemma 2 and Prop 2(iii); the full-fibre bound uses λ_min(I + sA(C₇)) = 1 − 2s·cos(π/7).
- n = 1, exhaustive and exact over 127 supports and 60 values of s: among 420 KKT points with W_SS PD (a superset of
  the strict minimisers) there are 0 violations and 0 full fibres.
- s = 1, n = 2, exact: every support with an edge gives a flat direction; maximal independent sets carry KKT points
  with W_SS = I.
- Prior art checked: Stage 27 Prop 2.2 (P_k exclusion for k ≥ 3) and Stage 26 Thm U21-1 (`CYCLE21_UR1PP_REPORT.md`
  L23–25, edge compression when M_ab ≥ 1).
- Scope: see Finding 5. Corollary 4 is vacuous for n = 1, 2.

**TMP-8, confirmed.** Scripts `verify/temporal_adv_points.py` (n = 2, 3) and `verify/temporal_adv_lemma.py` (n = 1).
- Sources: p*, B, N85, S62 and S65 were read from their original files. The 63-state saddle, S57g and the 57-state
  basin were rebuilt by my tracking; all are identical to the seat's lists.
- Exact Fraction KKT and exact inertia at all 31 distinct named points. (The seat's "32" counts S20 at 0.6 twice.)
  All are strict local minimisers, including s = 0.6175, 0.618 and the basin, which the seat certified only in
  floating point. There are 0 ladder violations.
- m, the run histograms, C1 and the negative-pivot counts equal the seat's table. p* has runs 1:37, 2:9, 3:8, 4:2 in
  each direction.
- At n = 1 the optimum is 4-run + 1 below 1/φ, 2+1+1 on [1/φ, 1), and the independent 3-set at 1.

**TMP-9, confirmed (note).** Script `verify/temporal_adv_points.py`. My own active-set tracking of p*, with no
second-order test, reproduces the 63-state point at 34/55 and at 0.6185. It is an exact KKT point:
- weights > 0, minimum slack 9.5e-6 at 34/55 and 3.0e-5 at 0.6185;
- exact inertia (57, 6, 0) at both values, so the Morse index on the face is n₋(W|T_S) = 6;
- runs 1:37, 2:9, 4:2 in each direction, with exactly six 4-runs (two per direction).

The runs overlap (Finding 6).

**TMP-10, confirmed.** Script `verify/temporal_adv_points.py`.
- A monotone primal active-set descent from the saddle (a different method from the seat's) reaches 18 distinct strict
  57-state minima. The lowest is exactly the seat's S57g, which is a subset of S87 and of S63.
- Exact values at 34/55:
  - KKT holds, all weights > 0, minimum outside slack 5.87e-6;
  - inertia (57, 0, 0);
  - m = 5507513210011/191586074692955, identical to the geometry seat's value;
  - C1 = 0.283967668179, exact and positive;
  - the saddle lies 1.9337e-7 above it.

**TMP-11, confirmed.** Script `verify/temporal_adv_points.py`. Everything is exact in Q(√5):
- the 57 weights of S57g are positive;
- the slack is exactly 0 on the 30 states of S87 ∖ S57g and on 6 more states, (4,3,5), (4,3,6), (5,5,6), (6,3,4),
  (6,4,4), (6,5,6); no slack is negative;
- m(1/φ) = (165 − 4√5)/5429;
- W_S87(1/φ) has rank 81, and its kernel is spanned by the six golden vectors;
- W_S87 p = m1 is consistent, and every solution vanishes on the 24 non-golden dropped states;
- those 24 states are exactly the 2×2 blocks of p*'s six 8-cell slice components with det (s−1)⁴(s+1)⁴(s⁴+2s²−1)²;
- W_S57g(1/φ) is PD;
- p₀ − p_S57g lies in ker W_S87.

The exact one-sided slopes, with t = 1/φ, are:
- left (the first-order limit of the S87 branch): (1789617 − 2155452t)/29474041 = 0.0155213;
- right (S57g): (1524072 − 1788192t)/29474041 = 0.0142128.

**TMP-12, confirmed (attribution note).** Script `verify/temporal_adv_n2.py`.
- S20 has king components {6, 6, 8}, and P is C₄-invariant.
- The z_B and z_tip formulas and det W_P hold as polynomial identities. The numerators were interpolated from exact
  solves.
- In S20 exactly the four block weights vanish at 1/φ (exact, Q(√5)). Their values are 13975/6138044 at 3/5 and
  −531/77236 at 2/3.
- S20 and S16 coincide at 1/φ, with m = 5/71 + 3√5/284, and their slopes are exactly equal (C¹).
- S16 is strict at 16/25, with m = 312689/3295312.
- Note: Stage 18 Thm 4B.2 (`asymptotic_r4b.md` L73) also gives the tip weight, w₍₂,₃₎ = 1/((1−α)(1+α)²) = z_tip. So
  both formulas are prior, not only the core one.

**TMP-13, partially.** Script `verify/temporal_adv_n2.py`.

Confirmed exactly:
- the S21 → S20 identity and its root 0.563546175966717, which lies inside the G2 bracket; there is no kink there;
- S16 = 4 tips + two 6-cell staircases, each with det (s⁴−s³+s²+s−1)(s⁴+s³+s²−s−1);
- W_S16(α) has nullity 2, with zero-sum null vectors;
- my descent past α gives S14 ⊂ S16, whose exact KKT point at α lies on S16's face, so m is continuous;
- the exact slopes at α are 0.031502 → 0.024789;
- 1/m(S13) = 9 + 4/(1+s)²;
- 1/m(S14) − 1/m(S13) has the factor 4s³+4s²−3s−1, whose root is 0.671461541388585. Its discriminant is 1264, not a
  square, so the Galois group is S₃ (not cyclic). The slopes there are 0.024152 → 0.015743;
- S13 is lower at 0.673, 0.675 and 0.677; S14 reproduces Stage 30's 1/m = 10.4356 at 0.67; S14 is still strict at 0.68
  (a crossing, not an end);
- my multistart (600 starts at each of 80 values of s) found nothing below the claimed branch (max gap 4e-17);
- nothing happens at 1/√3 or 1/√2.

Wrong: the attribution in Finding 2.

**TMP-15, partially.** Script `verify/temporal_adv_n3branch.py`.

Confirmed, upward:
- On (3/5, 0.85) my continuation has exactly 3 support changes, all degeneracies, at 1/φ, α and 1/√2, with
  87 → 57 → 51 → 45. Each new support is a subset of the old one, and the longest run goes 4 → 2.
- It equals the s-profiles best m₃ at every grid point from 0.5875 to 0.8 (maximum difference 1.4e-17).
- The slopes are 0.015521 → 0.014213, 0.011587 → 0.009694, 0.008710 → 0.006137. The seat's 0.014212 is the exact
  0.0142128 truncated.
- The branch meets 1/33 at 0.806443932359 and is still a strict KKT minimiser there.

Confirmed, downward to u₁ + 6e-4:
- no degeneracy;
- longest run 4 throughout;
- nothing at 1/√3 (the nearest event is a continuous slack event at 0.577167).

Refuted: "72 continuous …" (Finding 1). Supports past α and 1/√2: see Finding 4.

**TMP-16, confirmed.** Scripts `verify/temporal_adv_n3branch.py` (α and 1/√2, own Q(α) and Q(√2)) and
`verify/temporal_adv_points.py` (1/φ). The checks were run on both my supports and the seat's. At each junction:
- S_after ⊂ S_before, and W_{S_before}(s*) has nullity exactly 6.
- The exact KKT point on S_after has all weights > 0, every dropped state tight, and no negative slack. The extra
  tight states number 6 at 1/φ, 0 at α, and 5 at 1/√2 (3 with my S45).
- W_{S_after}(s*) is PD (exact), which is stronger than "no singular block".
- S_before is consistent at the same m, so m is continuous, and the exact slope drops are concave.

Exact values:
- m(1/φ) = (165 − 4√5)/5429 and m(1/√2) = (209 + 124√2)/12929;
- the singular slice components are six 6-cell chains with det g(s)g(−s) at α, and six 4-cell chains with det exactly
  1 − 2s² at 1/√2.

**TMP-17, confirmed (numerical).** Scripts `verify/temporal_adv_n3branch.py` and `verify/temporal_adv_points.py`.
- C1 was recomputed from the W4_C1N3 §1 definitions every 0.0025 from 0.5575 to 0.85.
- It is positive everywhere, with minimum 0.148870 at 0.7075.
- It equals the seat's C1_track to 2.2e-16 for s ≥ 0.58, and to 1e-15 below 0.58. Below 0.58 the branch is
  path-dependent and is not the lowest known.
- At the exact junction limit points: 0.3450 → 0.2839 at 1/φ, 0.2946 → 0.2394 at α, 0.2504 → 0.1488 at 1/√2.

**TMP-18, confirmed.** Script `verify/temporal_adv_shapes.py`.
- Counts: 1, 2, 5, 22, 94, 524 (= A030222), 648 in total.
- There are 89 distinct thresholds below 1:
  - 4 ladder values, σ₃ to σ₆;
  - 9 values √σ_k, k = 3..11;
  - 76 new values.
- The new values fall 1, 8, 64, 3 in the claimed intervals, with none below u₁.
- Degrees of the new values: {3: 3, 4: 7, 5: 3, 6: 16, 8: 29, 10: 12, 12: 6}. Each was confirmed by 250-digit PSLQ,
  which finds no lower-degree relation.
- My values coincide with the seat's list to 1e-11.
- Family rules confirmed on wider planar families:
  - all rectangles a×b with a, b ≤ 6;
  - L-shapes with arms 1..6;
  - centred T-shapes with bars 3, 5, 7 and stems 1..6;
  - all 256 plus shapes with arms 1..4, unequal arms included;
  - 100 off-centre T-shapes, with no violation;
  - diagonal windows give √σ_k, and the torus diagonal gives √u₁.
- Caveat: these rules are planar. On the 7-torus a 7-cell line closes into C₇, so the plus of arm 3 has torus
  threshold u₁, not σ₇. This is irrelevant to the ≤ 6-cell census.

**TMP-19, confirmed.** Script `verify/temporal_adv_points.py`. Thresholds come from my own slice and component code,
by numerical bisection, with exact Sturm checks for components of ≤ 10 cells. Every binding value and every histogram
matches:
- p*, B, N85, S65 and the 29/50 point bind at 1/φ;
- p* has no component threshold in (3/5, 1/φ); its next thresholds are 0.643594 (6 components) and α (6);
- S62 binds at 0.667115 (a root of s⁶−s⁴−2s²+1) and has no 4-run;
- the 57-state basin binds at 0.693205, and S57g at α;
- the 14/25 point binds at 0.5693848806. The irreducible factor of its 19-cell component's determinant through that root
  has degree 28;
- n = 2 S20 binds at 0.643594.

**TMP-20, confirmed.** Script `verify/temporal_adv_shapes.py`. The algebra, checked by hand:
- with M = [[P, Q], [R, 0]], P = BC⁻¹, Q = −Cᵀ, R = C⁻¹, one gets MᵀJM = [[PᵀR − RᵀP, −RᵀQ], [QᵀR, 0]] = J whenever
  B = Bᵀ;
- the linear-fractional action is (PZ + Q)(RZ)⁻¹ = B − CᵀZ⁻¹C;
- for product shapes, Z_{t+1} = W_R − s²W_R(d_t W_R)⁻¹W_R = (1 − s²/d_t)W_R.

Numerical checks:
- Haynsworth additivity on 6000 of my own random block-tridiagonal supports (n = 2, 3; s in (0.3, 1.2));
- 500 symplecticity cases and 300 product-shape cases.

The count 5,176 is the seat's own test size; my test set is different.

**TMP-21, partially.** Script `verify/temporal_adv_paths.py`.
- σ₄ = 1/φ = u₁(C₅): det(I + sA(C₅)) = (2s+1)(s²+s−1)², exact.
- σ₆ = u₁(C₇), with minimal polynomial s³−2s²−s+1.
- u₁(C_N) = σ_{N−1} holds for odd N = 3..13.
- The "in general" statement is false; see Finding 3.

**TMP-22, partially.** Scripts `verify/temporal_adv_lemma.py` and `verify/temporal_adv_points.py`.

Premises verified:
- Products p₁^{⊗n} satisfy every run constraint. Their fibres are copies of S₁: runs 4+1 below 1/φ, 2+1+1 above, and
  1+1+1 at s = 1. Their Gram matrices are Kronecker powers, so they are PD.
- Every named record satisfies the constraints (TMP-8).
- Junction kinks of the lowest branch are concave, because the branch is a minimum of smooth branches.
- F_n′ = −(1/n)·m_n^{−1/n−1}·m_n′, so a concave kink of m_n is a drop in |F_n′|.

Not proved: "gives no bound / cannot decide Θ vs ϑ" is a sound informal assessment, not a theorem. At s = 1 the
constraint is exactly the Motzkin–Straus independence condition, so nothing is reduced, and necessary conditions on
Argmin give no inequality on the minimum by themselves. "Explains concave kinks" also overreaches: the n = 2 events at
0.5635 and 1/φ are restructurings with no kink. The status should be "assessment", not "proved".

**TMP-24, unverified (speculation, labelled as such).** Script `verify/temporal_adv_paths.py`. Premises confirmed:
- σ₄ = 1/φ = u₁(C₅).
- F_∞ for C₅ is constant on [1/φ, 1], because it is non-increasing with F_∞(1/φ) = ϑ(C₅) = √5 = Θ(C₅) = F_∞(1).

**TMP-25, confirmed.** Scripts `verify/temporal_adv_points.py` and `verify/temporal_adv_n3branch.py`.
- Exact determinants:
  - the (s, s², s) chain has det 1 − 2s² = det T₃, with null vector ∝ (−1, √2, −√2, 1);
  - the (s, s², s, s², s) chain has det g(s)g(−s).
- The golden, 2-domino and 3-domino kernels are one-dimensional, with null-vector sums exactly 0.
- The axis 3-run at 1/√2 and the axis 5-run at 1/√3 have nonzero sums. This is geometry Thm 2.9's "non-pins", which
  the geometry seat states at L237–245.
- The n = 3 junctions (TMP-16) show that these 2D windows degenerate inside the branch with m continuous.
- "For n ≥ 3" is demonstrated only at n = 3. It does extend: if q is a strict minimiser for n − 3, then g ⊗ q is a
  zero-sum null vector of the tensored face. The seat does not state this.
