# w5_calibration — submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **Scope:** calibration, exact certification, prior-art/ledger support.
**Status:** all four assigned tasks complete; no blockers. Directory:
`research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/w5_calibration/`.

## Files written (within my only write scope)

- `README.md` — full documentation, reproduction commands, caveats.
- `submission.md` — this report.
- `scripts/number_field.py` — exact `Q(sqrt5)` / `Q(cos(pi/7))` arithmetic, rational-interval
  sign/ordering, exact symmetric PSD (LDL^T) test; stdlib only.
- `scripts/graphs.py` — `C5, C7, C7bar, G27, strong products/powers`, exact SRG/exhaustive/
  branch-and-bound integer routines.
- `scripts/exact_calibration.py` — full exact calibration suite.
- `scripts/verify_candidate.py` — independent candidate admissibility filter + 7-case selftest.
- `outputs/exact_calibration.json` — all certificates/numbers (exact field coefficients,
  rational brackets, PSD flags, rank factorization, alpha witnesses, W32.3 arithmetic).
- `outputs/certificates.md` — human-readable exact certificate summary.
- `outputs/prior_art.md` — prior-art ledger with `file:line` references.
- `outputs/exact_calibration.log`, `outputs/verify_selftest.{json,log}`,
  `outputs/verify_example.{json,log}`, `outputs/example_candidate_window.json`.

## 1. Exact certificates and numbers

### C5 (`theta(C5)=sqrt5`)
- **Primal certificate** in `Q(sqrt5)`: `X* = (1/5) I + ((sqrt5-1)/10) A'(distance 2)`;
  exact trace 1, zero on edges, `<J,X*> = sqrt5`; exact LDL^T PSD passes. Circulant
  eigenvalues: `sqrt5/5` (k=0), `(5-sqrt5)/10` (k=2,3), `0` (k=1,4).
- **Dual certificate**: `Z* = sqrt5 I + ((5-sqrt5)/2) A - J`
  `= (5/2)(sqrt5-1) P`, `P_ij=(2/5)cos(2pi(i-j)/5) in Q(sqrt5)`; verified `P^2=P` exactly,
  `P` symmetric, `(5/2)(sqrt5-1)>0`, exact LDL^T PSD passes. Objective `t=sqrt5`.
- **Orthonormal representation**: `u_i=(a,b cos(2pi i/5), b sin(2pi i/5))`, `a^2=1/sqrt5`,
  `b^2=1-1/sqrt5`; non-adjacent inner product `a^2+b^2 cos(4pi/5)=0` exactly; handle sum
  `5a^2=sqrt5`; Gram eigenvalues `(sqrt5,(5-sqrt5)/2,(5-sqrt5)/2)`, `lambda_max=sqrt5`.
- **Alphas**: `alpha(C5)=2` exhaustive; `alpha(C5^2)=5` witness `{(t,2t)}` + `theta^2=5`;
  `alpha(C5^3)=10` **exact integer slice DP over all 1411 independent sets of C5^2**
  (size distribution `{0:1,1:25,2:200,3:600,4:575,5:10}`, 15171 compatible pairs,
  59 translation-orbit reps; independent HiGHS MILP also returns 10 with a verified
  0-conflict 10-witness); `alpha(C5^4)=25` keyed-flat 25-code + `theta^4=25`.

### G27
- Definition confirmed same as `scripts/calibration_suite.py:build_g27` (27-line
  intersection graph = SRG(27,10,1,5) = complement of Schlafli); exact `A^2=5I-4A+5J`,
  spectrum `{10^1,1^20,(-5)^6}`.
- **Haemers fitting matrix** `M=I-A` integer: nonzero diagonal, zero on non-edges,
  **exact rank over Q = 7** (Fraction Gauss-Jordan), explicit verified factorization
  `M=U V^T` over Q (`U` integer 27×7, `V` rational 27×7). Hence
  `alpha(G27^n) <= 7^n`, `Theta(G27) <= 7`.
- **`theta(G27)=9` exactly**: rational primal `X=(1/54)(I+J-A)` (`tr=1`, `<J,X>=9`, PSD);
  rational dual `Z=9I+(9/5)A-J` with eigenvalues `0` (mult 7) and `54/5` (mult 20).
- `alpha(G27)=6` exact branch-and-bound (303 nodes).
- **Why candidate must give <=7**: soundness gives `F(G27)>=alpha(G27)=6`; fractional
  Haemers attains exactly 7 (rank-7 fitting matrix); `vartheta(G27)=9`. `F(G27)>7` is
  dominated on this positive control; `<6` is unsound. Useful window `6 <= F(G27) <= 7`.

### C7
- Exact algebraic value: `c=cos(pi/7)` root in `(0.9,0.91)` of `8x^3-4x^2-4x+1=0`;
  `theta=7c/(1+c) in Q(c)`; verified `theta^3+7theta^2-49theta+49=0`, unique root in
  `(3,4)`, independent rational bisection to 50 digits. Decimal:
  `3.3176672073940953927332082980723813714619`.
- `theta(C7bar)=7/theta=1+1/c` exactly; decimal
  `2.1099162641747423828443897420128209621346`; bracket `< sqrt5` proved rationally.
- **Primal** `X=(1/7)I+b2 A^(2)+b3 A^(3)` in `Q(c)`, exact trace 1, zero on edges,
  `<J,X>=theta`; exact PSD (LDL^T) and explicit circulant eigenvalues: `theta/7` (k=0),
  `0` (k=1,2,5,6), `0.2630237709...` (k=3,4). `b2=0.1145625336864...`,
  `b3=0.0509851239846...` (exact coefficients in JSON).
- **Dual** `Z=theta I + y A - J`, `y=7/(2(1+c)) in Q(c)`, exact PSD; eigenvalues `0`
  at k=0,3,4 and positive at k=1,2,5,6; `tr(XZ)=0` exactly.
- **Alphas**: `alpha(C7)=3` (all 35 four-subsets checked; 0 independent 4-sets; witness
  `{0,2,4}`); `alpha(C7^2)=10` exact branch-and-bound (3725 nodes) + verified 0-conflict
  10-witness; `alpha(C7^3)=33` cited from prior pure-kernel Lean certificate (not
  recomputed). Finite record table in JSON (n=4: 108..114 Lean; n=5: 367; n=6: 1120;
  n=7: 3686; n=8: 12143; n=10: 134753) labelled as record/certified lower values.
- **Numeric cross-check**: CLARABEL/SCS optimal and matching exact values
  (C5 2.2360679793/2.236067977499964; C7 3.31766721043/3.317667207394081;
  G27 9.00000009237/9.000000000000654).

### W32.3
- Rational-bracket proof `7/theta(C7)=theta(C7bar)=2.1099162641747... < sqrt5`;
  at `Theta_lo=3.2588407547461085`, `7/Theta_lo=2.14800308662... < sqrt5`; G1-tight window
  `(7/x, sqrt5]` nonempty for `x in [Theta_lo, theta)`; upper end `sqrt5=min(c,7/3)`.
- Sign triple: `Delta(7/3)>0, Delta(5/2)=0, Delta(3)=0, Delta(7/2)<0`; rational order
  `7/3<12/5<5/2<3<7/2`; if `x<3.265544`, `g(12/5)>=y>7/x>7/3.265544=875000/408193`.

## 2. Independent-verification helper (for lead use)

`scripts/verify_candidate.py` accepts a flat JSON table or
`{"claim":"spectral_point|submultiplicative|general","values":{...}}` on keys
`C5, C5^2, C5^3, C5^4, G27, C7, C7bar, C7^2, C7^3, C7^4, C5xC7, C5xC7bar, C7xC7bar,
C7bar^2, g7_3, g12_5, g5_2, g3, g7_2` (aliases supported; values may be `"sqrt5"`,
`"theta"`, `"7/3"`...). It checks: (i) no over-kill of C5 (`>=sqrt5`); (ii) G27 hard
`>=6` and quality `<=7`; (iii) finite-level monotonicity/submultiplicativity/multiplicativity
against exact `alpha` anchors; (iv) full W32.3 window, complement-product, G1-tight
sign-triple and rational monotonicity constraints. `--selftest` passes seven cases
(Lovász, fractional Haemers, C5 over-kill, G27=9, submultiplicativity violation, W32
violation, synthetic in-window table). Output is structured JSON; `--json-out` supported.
Honest caveat printed: passing is only a finite necessary-condition filter.

## 3. Prior-art ledger (`outputs/prior_art.md`, with file:line refs)

- **W-01 type-refined fractional-Haemers kill**: `research/08_open_exploration/2026-12-18_weighted-c5-type-adaptive/README.md:5,34-37,219-241,250,307`; failure `H_f(C5)=5/2 != sqrt5`, `H_f(C5^2)>=21/4 !=5`, LP surrogate 25/4; Lean `fracHaemers_oddCycle` at `ShannonC7/StructuralBounds.lean:3444`; summary `memory/WORKING_STATE.md:41`.
- **Uniform-C5 traps**: G1 equality-or-above (`spectral_synth/README.md:72-75`); Vrana log-convex geometric-mean collapse (`:96`, `:45,52-53`); Cycle-8 Thm B8.1 minimax collapse (`review/05_c7_new_math_cycle01-19.md:213`); failed corner candidates (`curvature-asymmetry/notes/theory_convex_corner.md:15-22`); finite-level C5^3 deficit `10.914643<sqrt5^3` not a spectral point (`r2_p1g4_w4/README.md:8,59`); split-closure trap (`pod_v_verify/c7-v-w2/README.md:24`).
- **Known spectral points all `>=theta(C7)`**: `spectral_synth/README.md:40-45,88-104`; `STATE_SYNTHESIS.md:75-77`; `memory/WORKING_STATE.md:17,54`; screened families with exact obstructions (conic/SDP/SOS/NPA, rank/submodular/partition, local/low-support, Fourier/Galois, O_p=7/2, tracial Schatten-Lp >=theta, tracial haemers >=3.5, Körner alpha*=3.5, tensor pullbacks >=H_f=3.5, zerosumfree/tropical, chromatic bridge, spectral-consistency LP, catalysis, directed retraction, list/immersion).
- **Tracial/quantum collapses**: Petz–Rényi continuum all `>=theta` (`spectral_synth/README.md:25,83-84`); tracial Schatten-Lp/tracial Haemers/NPA (`:95`, `:131-143`); seal table `STATE_SYNTHESIS.md:58-59,67`; D3/D5 door ledger `:99,101`; `Las_2^+` limit only open `:106-108`; `memory/WORKING_STATE.md:22-24`.
- **Ordinary/fractional Haemers 3.5 barrier**: `H_f^F(C7)=7/2` all fields/division rings (`classical-spectral-point-vs-entanglement/README.md:23-25,33`; `COMPLIANCE_MATRIX.md:396,410`; `qd-p4-w03/README.md:29-30,137,162`); finite ordinary `minrk_F(C7)=4` at tested fields, asymptotic rate `>=7/2`; multiplicative Bukh–Cox; slice/partition rank `>=7/2` (`theory_combinatorial.md:56-57`); Lean `StructuralBounds.lean:3444`; `memory/WORKING_STATE.md:28,54`.
- **Noncommutative rank / free skew fields / operator scaling / convex corners**: `cycle28_algebra.md:1,10,15-22` (Thm A28.1 ncrank collapses to d-fold Haemers `>=H_f`; rank-deficient blocks still `>=H_f`, dividing by d fails G1); `review/06_c7_new_math_cycle20-38.md:334-335`; free skew fields via Derksen–Makam `stage20/cycle2/wedge_a_c2.md:45`, `STAGE20_SUMMARY.md:32,56`, `wedge_b_c2.md:76`, `review/09_stages17-24.md:716`; derived fitting `F13-C2` `pan-math-synthesis/wave1/LEDGER.md:327-332`. Operator scaling: `c7_frontier_v2/stage6/exp6a1_minrk/algebra_stage6_report.md:47-56` (Kempf–Ness/Strassen functional trap; C7 tensors `>=6.257`), `route1_and_route2_algebra.py:7,320,353`. Convex corners: Vrana equivalence/axioms `spectral_synth/README.md:162-174`; Cycle-8 B8.1; curvature-asymmetry refutations `theory_convex_corner.md:15-22,42-84,155,201-208`; tournament convex-corner audits `pod2_vrana/agents/p2-w17/README.md:29,64`, `POD_REPORT.md:170`; `GAP-UB2` `review/08_stages07-16_charters.md:221-223`, `review/17_top_level_docs_lean_papers.md:419,680`; Stage-20 minimal axiom barrier `STAGE20_SUMMARY.md:32`.

## 4. Discrepancies/caveats found in recorded values

1. **12/5 bound rounding direction**: `spectral_synth/README.md:22,44` and
   `LEAD_SUMMARY.md:8` say `x<3.265544 => g(12/5)>2.143594`. Exact consequence is
   `g(12/5)>=y>7/x>7/3.265544 = 875000/408193 = 2.143593839188815 < 2.143594`.
   Strict `>2.143594` requires `x < 7/2.143594 = 3.2655437550207735`. Window unaffected.
2. **Pod E brief overstates finite alphas**: `runs/phase0/pod_e_entropy/POD_BRIEF.md:18`
   lists `alpha(C7^4)=108` and `alpha(C7^5)=367`; record says `alpha(C7^4) in [108,114]`
   Lean (`docs/OPEN_PROBLEMS.md:62`; Tier-II `[108,112]`) and 367 is only a finite lower
   witness for `alpha(C7^5)` (`STATE_SYNTHESIS.md` item 7 / line 199).
3. **"Haemers = 3.5 all fields" nuance**: `STATE_SYNTHESIS.md:59` groups ordinary and
   fractional Haemers at 3.5; the fractional value is exactly `7/2`, the asymptotic
   ordinary rate is `>=7/2`, but finite `minrk_F(C7)=4` at tested fields.
4. G27 factorization `M=U V^T` has `U` integer but `V` rational (exact over Q); does
   not affect the rank-7 bound. (Not a discrepancy, just precision.)
5. `alpha(C5^3)=10` is exact via the integer slice DP; the HiGHS MILP is only a
   floating-point cross-check (optimal zero gap, verified witness).

## 5. Blockers

None. No new spectral point is claimed; the filter is necessary-only. All work stayed
inside the assigned write scope, used the mandated Python invocation, no git/package
installs/compiled binaries/`__pycache__`, and touched no protected path.
