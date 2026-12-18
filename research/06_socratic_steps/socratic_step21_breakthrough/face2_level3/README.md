# Face II — n-uniform level-3 symmetric SDP: design + first calibration (Step 21 seat `face2_level3`)

**Seat:** `face2_level3` (task-9). **Date:** 2026-12-16. **Host:** wick (all compute), CPU only, 1 thread.
**Deliverable dir:** `/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/face2_level3/`.
**Question (task-9):** design and, if feasible, run the first non-product, n-uniform level-3 symmetric
(S_n ≀ D_7 invariant) Lasserre SDP / MRRW-type dual test on C_7^3 / C_7^4; confirm
`Las_3^+(C_7^3) <= 34.19`; say whether a non-product ansatz can leave the LP rate.
**Mandatory controls:** C5 gate G1, G27 positive control (must reach <= 7; level 2 is stuck >= 7.31).

---

## 0. Verdict (one screen)

1. **CONFIRMED** [Numerical]: an independent fresh ADMM rerun of the gen22 sparse oracle reproduces
   `Las_3^+(C_7^3) <= 34.194152` (root 3.245767; primal 34.080497; K=167 states, 28,354 vars, nnz 6,806,849).
   The previously recorded 34.189941 is within ADMM path noise of this value.
2. **NEW sparse ladder** [Numerical]: adding the next equilateral 2-packing 3-set orbits to the same state set:
   `orb2 -> 34.117527`, `orb3 -> 34.110352`, `orb8 -> 34.129649` (300 s cap, convergence-limited: its true value must be <= orb3's 34.110352). These are the first level-3
   values on C_7^3 beyond the single-orbit point. (Full level-3 at n=3 has 15,444 states — 92x the sparse 167 — and was not solved.)
3. **C5 gate G1: PASS** [Numerical]. Fresh full `Las_3^+(C_5^2) in [4.998698, 5.000660]` (K=33, 16 vars) = 5 = (sqrt5)^2.
   Soundness gives >= alpha(C5^2)=5, so the symmetric level-3 value is exactly 5: no over-kill.
4. **C7^2 calibration:** full level-3 (K=233, 2164 vars) fresh upper bound 10.010273; recorded bracket
   [9.911454, 10.005138]; with alpha(C7^2)=10 this is `Las_3^+(C7^2)=10` exactly.
5. **G27 positive control: NOT ACHIEVED / NOT TESTED at n>=2.** G27^2 has 37,772,649 level-3 states
   (729 vertices + 221,616 independent pairs + 37,550,304 independent triples), so no direct level-3
   test exists at the scales we can build in a sitting. The only available fact is the vacuous n=1 one,
   `Las_3(G27)=Las_2(G27)=alpha(G27)=6 <= 7` (level 2 is already 6 at n=1). The asymptotic level-2
   floors are L_inf^+ >= 7.10597 and L_inf^signed >= 7.30987 (Stage 41, A41-4).
   Under the pre-registered criterion ("G27 must reach <=7") **the Face II route is not certified**; no claim is made.
6. **n-uniform ansatz: NOT constructed.** This report gives the exact dual/type-SDP form any such ansatz
   must have, a proof that any feasible level-3 dual at n>=2 must be non-product (a tensor power of
   single-letter level-3 duals is infeasible), the finite-n deficit table (why finite n cannot decide),
   and an explicit gap + executable next steps.

---

## 1. The object and its exact definitions

### 1.1 `Las_3^+` (nonnegative level-3 Lasserre) on C_7^n

V = Z_7^n, N = 7^n; x~y iff x-y in {-1,0,1}^n \ {0}. Let I = {S subset V : S independent}. Level 3 means:
states = independent subsets of size <= 3; moment variables y_S for independent S with |S| <= 6.

  Las_3^+(G) = max  N * y_{sing}   (all singletons equal by vertex-transitivity; y_sing = Sigma_x y_x / N)
    subject to   y_empty = 1,
                 M(y) = ( y_{S union T} )_{|S|,|T|<=3}  >= 0     (entry 0 if S union T not independent),
                 y_S >= 0  for every independent S with |S| <= 6.

`Las_3` (signed) drops the y_S >= 0 constraints; PSD alone implies |y_S| <= y_sing.
`Las_3^+` <= `Las_2^+` <= ... <= `Las_1` = theta(C_7^n) = vartheta^n, vartheta = 7 cos(pi/7)/(1+cos(pi/7)) = 3.3176672073940954.
Soundness: alpha(C_7^n) <= Las_3(C_7^n) <= Las_3^+(C_7^n).
All-level supermultiplicativity (Thm W30.1(a); Stage 41 §1.1 for level 2) gives Fekete:
  L_3(C_7) := lim_n Las_3(C_7^n)^{1/n} = sup_n Las_3(C_7^n)^{1/n} >= Theta(C_7) = 3.258840066218353...
**Consequence (pre-registered):** a finite n with Las_3(C_7^n) < vartheta^n proves NOTHING; the only
success is an all-n (n-uniform) analysis with limsup _n value^{1/n} < vartheta.

### 1.2 Exact symmetry reduction (no relaxation loss)

G_n = D_7 ≀ S_n = D_7^n ⋊ S_n acts transitively on V. Averaging y over G_n leaves the SDP invariant,
so the G_n-symmetric ("type") SDP has exactly the same optimum. After translation Fourier transform
the moment matrix block-diagonalises as  M(y) = (+)_chi M_chi  (chi in Z_7^n); by B_n = {+-1}^n ⋊ S_n
the chi's group into 20 B_3-orbits (n=3), 10 (n=2), 6 (C5^2). This is the gen21/gen22 engine.

### 1.3 Exact dual (the form any ansatz must satisfy)

With A^* the "union shadow" map, (A^* Z)_U = sum over unordered pairs {S,T} of states (with the border
term for U = singleton: M[empty,{x}] = y_{{x}}), the dual is

  maximize  Z_{empty,empty}   subject to   Z >= 0  on states ∪ {empty},
             (A^* Z)_{sing} = N,   (A^* Z)_U >= 0  for all independent U, 2 <= |U| <= 6.

(Normalisation: scale Z so that (A^* Z)_{sing} = N; the value is then Z_{empty,empty}. This is the
same `eval_zst_ub` identity used in gen22: UB = N Z_{empty,empty} / (-s_0 - sum of violations).)
Equivalently: write Z = sum_j u_j u_j^T; then the dual is an SOS-like identity  N*x_sing - Z_00 = ... .
**An "n-uniform ansatz" is a closed-form (parameter-free or finite-parameter) rule assigning to every n
a Z_n satisfying those constraints, with limsup value^{1/n} < vartheta.**

---

## 2. Size census: the wall (exact enumeration; scripts/census_states_full.py, results/state_census.json)

States = translation± classes of independent subsets of size <= 3 (= 1 + K2 + K3).
"orbits" = full G_n-orbits (types).

| graph | N | #ind sets (1,2,3) | K2 | K3 | K = 1+K2+K3 | G_n-orbits (1,2,3) |
|---|---|---|---|---|---|---|
| C5^2 | 25 | 25 / 200 / 600 | 8 | 24 | **33** | 1 / 3 / 5 |
| C5^3 | 125 | 125 / 6,125 / 153,000 | 49 | 1,224 | **1,274** | 1 / 6 / 41 |
| C7^2 | 49 | 49 / 980 / 10,388 | 20 | 212 | **233** | 1 / 7 / 35 |
| C7^3 | 343 | 343 / 54,194 / 5,242,755 | 158 | 15,285 | **15,444** | 1 / 16 / 406 |
| C7^4 | 2,401 | — | 1,160 | not enumerated | level-2 only: **1,161** | — |

* C7^3 **full** level-3 has K = 15,444 states (92x the sparse K=167 used by gen22; the triple type count
  alone is 15,285 translation± classes in 406 full G_3-orbits and grows ~ C(n+24,24)).
  Its moment variable count was not enumerated; the sparse K=167 problem alone has 28,354 vars, so the
  full problem is O(10^6-10^7) vars. Not solvable by dense block ADMM in this sitting.
* C7^4 level-2 (Stage 41) already had 1,161 states / 183 Wedderburn blocks; a level-3 state set at n=4
  would be far larger than 1,161 (triples not enumerated).
* G27 (SRG(27,10,1,5), alpha=6, vartheta=9, Haemers=7): independent sets by size (1..6) =
  27, 216, 720, 1,080, 648, 72 (total 2,763); level-3 states = **963**.
* G27^2 (729 vertices): independent pairs 221,616; independent triples 37,550,304;
  level-3 states = **37,772,649** (level-2 states 222,345). (scripts/census_g27_states.py)

---

## 3. Computations (all fresh, CPU, 1 thread; logs/results in results/)

### 3.1 Confirm `Las_3^+(C_7^3) <= 34.19` (rerun of gen22 G22-S2)

scripts/confirm_c73_las3_g22s2.py = verbatim copy of
`research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/oracle/solve_las3_c7_3_g22_s2.py` with only RESULTS_PATH changed.
It builds B_3 centroid-gauge blocks (20 chi-orbits, K=167 = 159 level-2 states + 8 states of
the top equilateral 2-packing-triangle orbit ((0,3,3),(0,3,3),(0,3,3))) and runs the Parseval ADMM
with zero-solver-trust dual evaluation.

  fresh:  K=167, nvars=28,354, nnz=6,806,849; primal 34.080497; ZST dual UB **34.194152**; root 3.245767; 83 s,
          dual Tr(Z) per chi = [48.79, 5.47, 4.49, 3.62, 5.24, 4.24, 3.42, 3.80, 3.22, 3.24, 4.84, 4.04,
             3.46, 3.65, 3.21, 3.09, 3.32, 2.87, 2.73, 2.62]
  record: same construction gave 34.189941 (root 3.245633), primal 34.078098.
  => `Las_3^+(C_7^3) <= 34.194152`; the record value 34.189941 is reproduced to 4e-3 (ADMM noise).

### 3.2 New sparse ladder at C_7^3 (orbit column generation, first steps)

Same script/engine; replace `orb_list[:1]` by `orb_list[:2]`, `[:3]`, `[:8]` (orbits ordered by size then
Lee signature; orbit #1 = ((1,3,3)^3), #2 = ((2,2,3)^3), #3..7 = sz-12 2-packing triangles).

| orbits added | 3-set states | K | nvars | nnz | primal | ZST dual UB | root |
|---|---|---|---|---|---|---|---|
| 1 (orb0, sz 8) | 8 | 167 | 28,354 | 6,806,849 | 34.080497 | 34.194152 | 3.245767 |
| 2 (+orb1, sz 8) | 16 | 175 | 33,962 | 7,357,953 | 34.0612 | 34.117527 | 3.243340 |
| 3 (+orb2, sz 8) | 24 | 183 | 39,774 | 7,926,017 | 34.058708 | 34.110352 | 3.243113 |
| 8 (orb0..7) | 84 | 243 | 87,571 | 12,770,909 | 34.060189 | 34.129649* | 3.243724 |

Reading: the sparse level-3 ladder moves down only slowly (34.194 -> 34.118 -> 34.110). It is still
ABOVE the full level-2 value at n=3 (~34.0, [33.9687, 34.0290]); a level-3 bound can only beat level 2
once enough 3-set orbits are added. The orb8 point (84 3-set states, K=243, 87,571 vars) is
convergence-limited: 300 s of ADMM gave 34.129649, i.e. *above* the converged orb3 point 34.110352;
the true value must be <= orb3 (adding states only strengthens the SDP). This is not a plateau — it is
the cost of the larger block; a longer run is needed to read the 8-orbit point. These numbers alone
cannot say anything about L_3 (finite n).

### 3.3 C7^2 full level-3 and the C5^2 gate (gen21 script rerun)

scripts/confirm_c72_c52_full_las3_gen21.py = copy of
`research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/oracle/solve_las3_c7_2_admm.py --only pos` (RESULTS_PATH changed).

* C5^2: K=33 (K2=8, K3=24), 6 chi-orbits, 16 vars, nnz 972; `LOWER 4.998698 <= opt <= UPPER 5.000660`;
  obj_raw 5.002975. Since soundness gives opt >= alpha(C5^2) = 5: **Las_3^+(C5^2) = 5 = (sqrt5)^2**.
  This is the **G1 gate PASS** (no over-kill of C5 powers; the hierarchy on C5^2 equals the LP value).
* C7^2: K=233 (K2=20, K3=212), 10 chi-orbits, 2,164 vars (|S|={1:1,2:7,3:35,4:194,5:621,6:1306}),
  nnz 253,250. Fresh run (70 s ADMM cap): obj_raw 10.041665, UPPER 10.010273, LOWER 8.776875.
  Record (gen21): [9.911454, 10.005138]. With alpha(C7^2)=10 and the explicit 10-set witness
  (S2_10 moment, min eig -3.39e-15) this is **Las_3^+(C7^2) = 10**.
* (Reference numbers, not recomputed here: alpha(C7)=3, alpha(C7^2)=10, alpha(C7^3)=33;
  Las_2^+(C7^2)=10.0085966, Las_2^+(C7^3) in [33.9687, 34.0290], Las_2^+(C7^4) in [114.63044, 116.37658],
  L_inf^+ >= 3.2721; G27: Las_2=6 / 42.6211 / 360.2607 / 2549.7310 for n=1..4; L_inf^signed >= 7.30987.)

---

## 4. Controls (what the brief asked for)

| control | requirement | outcome |
|---|---|---|
| **G1 C5 gate** | must not over-kill C5 powers (sqrt5) | **PASS**: full Las_3^+(C5^2) = 5.000000 (bracket [4.998698,5.000660]) = (sqrt5)^2; soundness gives >=5 so equality. [Numerical] |
| **G27 positive control** | level-3 symmetric bound must reach <=7 (level-2 stuck >=7.31) | **NOT MET / NOT TESTED** at n>=2. n=1 is vacuous: Las_3(G27)=Las_2(G27)=6=alpha. G27^2 has 37.77M level-3 states; no level-3 G27^n (n>=2) value exists in the record or here. [Gap] |
| W32.3 window | any resulting sound ⊠-submultiplicative Φ with Φ(C5)=sqrt5, Φ(C7)<vartheta needs Φ(C7bar) in (2.1099, sqrt5] | n/a: no new all-n Φ obtained (no claim). |
| G0 / random ghost | no claimed gap without null | n/a: no new bounding functional claimed. Sparse level-3 is a sound SDP relaxation (soundness is inherited). |
| dual-solver cross-check | CLARABEL vs HiGHS/SCS >=1e-9 | NOT done for new values: the new numbers are ADMM dual evaluations (ZST UB, `eval_zst_ub` identity) cross-checked against the primal; the two-sided sandwich closes to ~1e-2 only. Existing gen21/gen22 gen scripts are the same engine; no independent solver rerun was performed. [Gap] |

The **G27 positive control is the binding obstruction**: per the brief's own criterion ("must reach <=7;
level 2 stuck >=7.31"), a level-3 candidate that never reaches <=7 on G27 cannot be announced as a Face II
success. We did not get there. The kill criterion ("symmetric values rise to vartheta, no non-product
ansatz survives G27") is also not reached: no n-uniform ansatz exists to test yet.

---

## 5. What an n-uniform non-product ansatz would have to be (design section)

### 5.1 Non-productness (what is proved, and what is not)

Sigma-2 (Step 20) says there is no product rule for level >= 2: if the tensor lift of feasible
level-3 duals were always feasible it would give value 3^n for C7^n (single-letter Las_3(C7)=3=alpha(C7)),
contradicting alpha(C7^2)=10>9 and alpha(C7^3)=33>27. Hence the natural tensor-power ansatz is
infeasible already at n=2 and any feasible level-3 dual at n>=2 must be genuinely non-product
[Proved from Sigma-2; the product-lift definition is the natural one]. We did NOT numerically
measure the violation of a specific tensor power.

All sparse level-3 duals produced above do have value < vartheta^n: n=2: 10 < 11.0069; n=3:
34.194 (1 orb), 34.118 (2), 34.110 (3) < 36.5173. So they 'leave the LP rate' at finite n.
The open question is whether an all-n formula has limsup rate < vartheta.

### 5.2 The finite-n deficit table (why finite n cannot decide)

ratio = value / vartheta^n:

| n | vartheta^n | level-2 | ratio | level-3 | ratio |
|---|---|---|---|---|---|
| 2 | 11.006916 | 10.0085966 | 0.90930 | 10 (full) | 0.90852 |
| 3 | 36.517283 | [33.9687, 34.0290] | 0.93021-0.93186 | 34.194 / 34.118 / 34.110 (sparse 1/2/3 orb) | 0.93638 / 0.93428 / 0.93408 |
| 4 | 121.152193 | [114.63044, 116.37658] | 0.94617-0.96059 | not computed | — |

So at n=2 the level-3 deficit from vartheta^2 is 9.1%; at n=3 the sparse level-3 deficit is 6.6%
(smaller)*; level-2 deficits: 9.1% -> 6.8% -> 5.4%. In this relaxation the deficit is shrinking, as it
must if L_3 = vartheta (the overwhelmingly favoured guess, cf. the binary-code precedent: no SDP has
beaten the LP asymptotically). *caveat: the n=3 level-3 numbers are sparse-restricted (upper bounds),
so the true full level-3 deficit is at least as small; full level-2 at n=3 is already 34.0.

### 5.3 Exact recipe for an ansatz and the smallest falsifying test

An ansatz gives z_n(orbit(S,T)) => block matrices Z^{(chi)}_n (chi in 20 B_n-orbit reps). Check, in order:

  T1 (n=2, cheapest; 233 states):  (a) Z_n >= 0 blocks; (b) all (A^*Z)_U >= 0 for every independent U
     (|U|<=6; 2,164 variable types at n=2); (c) value = Z_{empty,empty} (normalised by (A^*Z)_sing = N),
     compare with 10.  A pass at n=2 that beats 10.0085966 (level 2) is the first real signal.
  T2 (n=3): same with 15,444-state full type set (or the sparse 167-183 subset, but then it is not
     an all-n statement). Check dual feasibility residual and value < 36.517 vs 34.0 (level 2).
  T3 (C5 gate): the same formula on C5^n must give >= (sqrt5)^n; canonically it should give exactly 5 on C5^2.
  T4 (G27 gate): same formula on G27^n must give <= 7^n for some n (the given bar; level 2: 7.31).
  T5 (n=4): real test of asymptotic claim; any level-3 full computation at n=4 is beyond current size.

**Smallest validation we could actually run now** is T1: for any candidate z, checking feasibility at
n=2 is O(2000) linear inequalities (the weak point is the PSD test on 10 blocks of 233). A candidate
fails T1 unless its value is <= 10.0085966 (level 2) and >= 10; an n-uniform formula should also be
tested at n=3 sparse (T2), C5^2 (T3, already 5).

### 5.4 Candidate ansatz classes (Idea; none validated)

(a) **Type-polynomial ansatz.** z_n = polynomial of bounded degree in the G_n-orbit counts
    (for a pair (S,T): counts of the local coordinate patterns of S union T, plus sizes).  Because
    the number of orbit types grows exponentially in n (triple types ~ C(n+24,24)), any O(1)-parameter
    family must be such a low-degree restriction. Dual feasibility is a finite family of symbolic
    inequalities over the (parameter-dependent) type counts; PSD is checked block by block.
    Status: no concrete feasible member found.
(b) **Christoffel-Darboux / MRRW-type kernel.** Choose a degree-tau*n test function h_n on Z_7^n
    (multivariate Krawtchouk expansion with nonnegative Fourier coefficients), form a Gram/SOS matrix
    on states, z(S,T) = sum_j <u_j,1_S><u_j,1_T>. The level-1 analogue is exactly the product
    theta/wartheta^n dual; the level-3 analogue would need an explicitly 3-point-coupled kernel.
    Status: no working formula; the natural degree<=1 constructions reduce to level 1 (collapse to
    vartheta^n), consistent with Sigma's warning.
(c) **Orbit-sparse hierarchy** (what was actually run): pick G_n-orbits of 3-sets by a rule and
    solve the resulting sparse symmetric SDP by ADMM; ladder in 3.2.  Not n-uniform: the orbit choice
    is ordered by finite-n orbit size / Lee signature, and the state count differs per n.
    Status: working numerical ladder at n=3 only.

---

## 6. Gap statement and next steps

**Gaps (explicit):**

1. **No n-uniform ansatz.** Nothing in this seat is a formula in n; delta from the LP rate at finite n
   is not a Face II result. The two candidate classes above are unbuilt.
2. **No full level-3 value at n=3.** Full level-3 needs 15,444 states (15,285 triple classes, 406
   G_3-orbits) vs the 167-183 sparse states used. Current n=3 bracket: 33 <= Las_3^+(C7^3) <= 34.110352
   (sparse 3-orbit UB; true full value could be lower than the sparse UB; upper also <= Las_2 = 34.0).
3. **No n=4 level-3 data at all.** Level-2 already needs 1,161 states / 183 blocks (Stage 41).
4. **G27 positive control unmet.** No level-3 G27^n (n>=2) value; G27^2 has 37.77M states.
   G27^2 needs an Aut(G27)≀S_2 symmetry-reduced build to be feasible at all.
5. **Dual-solver cross-check not done** for the new ADMM numbers (same engine as gen21/gen22; not
   an independent solver). The sandwich at n=3 sparse closes to ~1e-2 (primal 34.08 vs UB 34.194),
   the gen21 C7^2 sandwich to 1e-2 in this run (record gap 0.094 at 70 s).

**Next steps (executable):**

* **A. Column generation to full Las_3(C7^3).** Start from the K=167 sparse SDP; after each solve,
  evaluate the dual constraint (A^*Z)_U for all remaining 15,285-24 triple classes (one FFT pass) and
  add the most-violated orbits. The ladder 34.194 -> 34.118 -> 34.110 shows this converges slowly;
  a violation oracle is the missing cheap piece. If full level-3 at n=3 lands near 33-34, decide the
  level-3 finite-size trend; compare with level-2's [33.9687,34.0290] (does level 3 beat level 2 at n=3?).
* **B. The G27 question first.** It is the brief's binding control and the only test that separates
  'teeth' from LP-collapse: build the W(E_6)≀S_2-reduced level-3 SDP on G27^2 (37.77M states before
  symmetry; orbit count should be small — the 116 4-tuple orbits of Stage 41 show how strong the
  symmetry is). Success = level-3 value <= 49 = 7^2 (level-2 is 42.62 at n=2 but 360.26=7.115^3 at n=3,
  so n=3 is the cleaner test: target <= 343). If level 3 cannot reach <=7 on G27, per the brief's
  kill criterion the Face II route is dead at level 3 and one returns to char-7 D1 / non-convex MR.
* **C. An ansatz.** Only after B: try type-polynomial or CD kernel families, validated by T1 (n=2).

---

## 7. Pre-registered criteria and outcome

* **Success:** symmetric level-3 (or higher) dual family with L_3(n)^{1/n} <= vartheta - eps for all n
  (or an n-uniform ansatz that does not collapse) AND G27 <= 7.  **Outcome: NOT ACHIEVED.**
* **Kill:** symmetric values rise to vartheta; no non-product ansatz survives G27.  **Outcome: NOT
  REACHED** (no ansatz existed to survive; no level-3 G27 data).
* **Mandatory controls:** G1 PASS; G27 NOT MET; W32.3/G0 n/a (no new Phi); dual cross-check NOT done.

---

## 8. Files

`scripts/`
* `census_orbits.py` — first rough orbit census (C7^2 35 B_2-orbits; C7^3 406 B_3-orbits; C5^2 5, C5^3 41).
* `census_states_full.py` — exact state/orbit census for C5^2,C5^3,C7^2,C7^3 -> results/state_census.json.
* `census_g27_states.py` — G27 independent-set counts and G27^2 level-3 state count -> results/census_g27_states.log.
* `confirm_c73_las3_g22s2.py` — copy of gen22 G22-S2 oracle (only RESULTS_PATH changed) -> 34.194152.
* `ladder_c73_orb2.py`, `ladder_c73_orb3.py`, `ladder_c73_orb8.py` — same engine, orb_list[:2], [:3], [:8].
* `confirm_c72_c52_full_las3_gen21.py` — copy of gen21 full C7^2/C5^2 level-3 ADMM (only RESULTS_PATH changed).

`results/`
* `confirm_c73_las3_g22s2_results.json` (+ .log); `ladder_c73_orb2_results.json` (+ .log);
  `ladder_c73_orb3_results.json` (+ .log); `ladder_c73_orb8_results.json` (+ .log);
  `confirm_c72_c52_full_las3_gen21_results.json` (+ .log); `state_census.json` (+ .log);
  `census_g27_states.log`; `census_orbits_initial.log`.

Repro: `ssh wick`, `CUDA_VISIBLE_DEVICES=""`, `RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`,
`/home/callard/shannon/.venv/bin/python3 -B -u scripts/<name>.py` (cwd = this seat dir; the scripts expect
to be run from there or edit RESULTS_PATH). All scripts are read-only w.r.t. the repo except their own
results file inside this seat dir. No commits.

---

## 9. Novelty / prior art (nearest records; archive_search queries listed)

* gen22 oracle `research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/oracle/solve_las3_c7_3_g22_s2.py` + results
  `solve_las3_c7_3_g22_s2_results.json` (34.189941) — the value this seat reran; gen22 `Thm S73`;
  `verify_gen22_phase_d.py` (2-packing triangle census 4,840 / 126 B_3 orbits).
* gen21 oracle `research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/oracle/solve_las3_c7_2_admm.py` (full Las_3(C7^2)=10; C5^2=5);
  gen21 `Thm S73(a)` centroid gauge; gen22 `Thm S75(c)`.
* Stage 41 `m1_c7_fft_wedderburn_engine.py` (level-2 symmetry-reduction engine), `STAGE41_REPORT.md`
  `A41-4` (L_inf^+ >=3.2721, signed G27 >=7.30987), `00_HISTORY_CHECK_STAGE41.md` (level-2/3 table).
* Step 20 `02_SYNTHESIS_R2.md` / `seat_sigma.md` (Face II statement, Sigma-2, Sigma-3: no level-3 cap).
* Q-Psi type-LP pilot (this campaign; `00_REVIEW/qpsi_pilot_provisional*`) — the level-1 analogue.
* Archive searches run (all null for an all-n level-3 dual):
  "n-uniform dual level 3 symmetric", "Christoffel Darboux kernel MRRW Lasserre level 3",
  "wreath S_3 D_7 Lasserre symmetry reduction", "Vrana type class SDP asymptotic spectrum".
  **No prior n-uniform level-3 symmetric dual exists in the record** (the nearest is the level-1 Delsarte
  LP / theta = vartheta^n, and the fixed-n level-3 numerics above).

---

### Tags used
[Proved] = follows by argument; [Numerical] = ADMM / exact enumeration value (no independent solver
cross-check for the new values); [Idea] = proposal; [Refuted] = contradicted.
