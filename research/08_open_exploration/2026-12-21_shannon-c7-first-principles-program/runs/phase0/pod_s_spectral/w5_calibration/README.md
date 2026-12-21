# w5_calibration — exact/rational calibration suite and independent candidate filter for Pod S

**Worker:** `c7-s-w5` (Pod S, `c7-pod-s`) · **Campaign:** 2026-12-21 Shannon C7 first-principles program
**Write scope:** this directory only. All referenced prior work is read-only.
**Status:** complete for the Phase-0 calibration assignment; no claim of a new spectral point.

## What this directory contains

| Path | Purpose |
| :--- | :--- |
| `scripts/number_field.py` | Self-contained exact number-field arithmetic in `Q(sqrt5)` and `Q(cos(pi/7))`; rigorous rational-interval sign/ordering; exact symmetric PSD (LDL^T) test. |
| `scripts/graphs.py` | Self-contained graph constructors (`C5, C7, C7bar, G27, strong products/powers`) and exact integer graph routines (SRG check, exhaustive MIS, exact branch-and-bound MIS). |
| `scripts/exact_calibration.py` | Runs the full calibration suite; writes `outputs/exact_calibration.json`, `outputs/certificates.md`, `outputs/exact_calibration.log`. |
| `scripts/verify_candidate.py` | Independent calibration/admissibility filter for an arbitrary candidate value table; `--selftest` runs seven fixture tables. |
| `outputs/exact_calibration.json` | Machine-readable certificates (exact field coefficients, rational brackets, PSD flags, rank factorization, alpha witnesses, W32.3 arithmetic). |
| `outputs/certificates.md` | Human-readable exact certificate summary. |
| `outputs/prior_art.md` | Concise prior-art ledger with `file:line` references (W-01 kill, uniform-C5 traps, known spectral points, tracial/quantum collapses, Haemers 3.5 barrier, noncommutative rank/free skew field/operator scaling/convex corners). |
| `outputs/verify_selftest.json` / `.log` | Self-test reports for `verify_candidate.py`. |
| `outputs/verify_example.json` / `.log` | Filter result on a synthetic in-window example table (not a constructed spectral point). |
| `outputs/example_candidate_window.json` | Input template / synthetic example for the filter. |

## Exact results (all asserted inequalities are rational/algebraic, not floating point)

### C5 — `theta(C5) = sqrt(5)` with primal + dual SDP certificates
- Field `Q(sqrt5)`, `s = sqrt5`.
- **Primal** `X* = (1/5) I + ((s-1)/10) A'` where `A'` is adjacency of the distance-2 graph
  (a 5-cycle), entries zero on edges, `tr X* = 1`, `<J,X*> = s`, exact PSD:
  circulant eigenvalues `s/5` (k=0), `(5-s)/10` (k=2,3), `0` (k=1,4).
  Exact LDL^T PSD test passes.
- **Dual** `Z* = s I + ((5-s)/2) A - J = (5/2)(s-1) P` with
  `P_ij = (2/5) cos(2pi(i-j)/5) in Q(s)`. `P^2 = P` exactly, `P` symmetric, `(5/2)(s-1)>0`,
  so `Z*` is PSD; dual objective `t = s`. Exact LDL^T PSD test passes.
- **Orthonormal representation** `u_i = (a, b cos(2pi i/5), b sin(2pi i/5))` with
  `a^2 = 1/s`, `b^2 = 1 - 1/s`, handle `c=(1,0,0)`: non-adjacent inner products
  `a^2 + b^2 cos(4pi/5) = 0` exactly; `sum_i <c,u_i>^2 = 5a^2 = s`; Gram eigenvalues
  `(s, (5-s)/2, (5-s)/2)`, `lambda_max = s`, so `theta(C5) <= s`; primal gives `>= s`.
- **Alpha values** (exact): `alpha(C5)=2` (exhaustive), `alpha(C5^2)=5`
  (5-code `{(t,2t)}` + `theta^2=5`), `alpha(C5^3)=10` (exact integer slice DP over all
  1411 independent sets of `C5^2`; independent HiGHS MILP optimum 10 + exact 0-conflict
  10-witness), `alpha(C5^4)=25` (keyed-flat 25-code + `theta^4=25`).

### G27 — exact graph, rank-7 Haemers matrix over Q, exact theta=9
- **Definition** (same as `scripts/calibration_suite.py:build_g27`): vertices
  `a_i (6), b_i (6), c_{ij} (0<=i<j<=5)`, two adjacent iff the corresponding lines on a
  smooth cubic surface intersect. Verified exact `SRG(27,10,1,5)` and
  `A^2 = 5I - 4A + 5J`; spectrum `{10^1, 1^20, (-5)^6}`.
- **Fitting matrix** `M = I - A` is integer, nonzero diagonal, zero on non-edges, with
  exact rational rank **7** (Fraction Gauss-Jordan) and an explicit verified factorization
  `M = U V^T` over `Q` (U integer 27×7, V rational 27×7). Therefore
  `alpha(G27^n) <= rank(M^{⊗n}) = 7^n` and **`Theta(G27) <= 7`**.
- **`theta(G27) = 9` exactly**: primal `X = (1/54)(I + J - A)` rational PSD,
  `tr=1`, `<J,X>=9`; dual `Z = 9I + (9/5)A - J` with eigenvalues `0` (mult 7) and `54/5`
  (mult 20), PSD. Exact rational LDL^T checks pass.
- **`alpha(G27) = 6`** by exact integer branch-and-bound (303 nodes).
- **Calibration gate:** any sound functional has `F(G27) >= alpha(G27) = 6`; the
  fractional-Haemers point attains 7; `vartheta(G27)=9`. A candidate with `F(G27) > 7`
  is dominated on this positive control (fails the quality gate); `< 6` violates soundness.
  So the useful window is `6 <= F(G27) <= 7`.

### C7 — exact algebraic `theta(C7)`, SDP certificates, exact alphas
- Let `c = cos(pi/7)`, the root in `(0.9,0.91)` of `8x^3 - 4x^2 - 4x + 1 = 0`
  (monic `x^3 - (1/2)x^2 - (1/2)x + 1/8`; derivative positive on the bracket).
  Work in `Q(c)`.
- **`theta = 7c/(1+c)`**. Exact identity `theta^3 + 7 theta^2 - 49 theta + 49 = 0`;
  unique root of that cubic in `(3,4)` (derivative positive there), certified by independent
  rational bisection to 50 digits. Decimal (40 digits):
  `3.3176672073940953927332082980723813714619`.
- `theta(C7bar) = 7/theta = 1 + 1/c` exactly; decimal
  `2.1099162641747423828443897420128209621346`; bracket `< sqrt5` proved with rational
  intervals.
- **Primal** `X = (1/7) I + b2 A^(2) + b3 A^(3)` in `Q(c)` (distance-2/3 adjacency),
  entries zero on edges, `tr=1`, `<J,X>=theta`, exact PSD; circulant eigenvalues
  `theta/7` (k=0), `0` (k=1,2,5,6), positive `0.26302377...` (k=3,4). Exact LDL^T passes.
  `b2 = 0.1145625336864..., b3 = 0.0509851239846...` (exact coefficients in JSON).
- **Dual** `Z = theta I + y A - J`, `y = 7/(2(1+c))` in `Q(c)`, exact PSD via LDL^T;
  eigenvalues `0` at k=0 and k=3,4; positive at k=1,2,6,5. `tr(XZ)=0` exactly.
- **Alpha**: `alpha(C7)=3` — all 35 four-subsets checked (0 independent 4-sets), witness
  `{0,2,4}`; `alpha(C7^2)=10` — exact integer branch-and-bound (3725 nodes) plus exact
  0-conflict 10-witness; `alpha(C7^3)=33` cited from pure-kernel Lean 4 prior certificate
  (not recomputed). Finite-level record table is in the JSON (`n=4: 108..114 Lean`,
  `n=5: 367`, `n=6: 1120`, `n=7: 3686`, `n=8: 12143`, `n=10: 134753`); these are
  literature/record values, not recomputed here.
- **Numeric cross-check**: CLARABEL and SCS agree with the exact values:
  C5 `2.2360679793` / `2.236067977499964`; C7 `3.31766721043` / `3.317667207394081`;
  G27 `9.00000009237` / `9.000000000000654` (statuses optimal; labelled numerical).

### W32.3 window arithmetic
- `7/theta(C7) = theta(C7bar) = 2.109916264174742... < sqrt(5) = 2.23606797749979...`
  proved with rational brackets (no floats).
- At the audited lower corridor `Theta_lo = 3.2588407547461085`,
  `7/Theta_lo = 14000000000000000/6517681509492217 = 2.14800308662... < sqrt5`,
  so the G1-tight window `(7/x, sqrt5]` is non-empty for every
  `x in [Theta_lo, theta)`.
- Upper end: `sqrt5 = min(c, 7/3)` since `sqrt5 < 7/3` (rational bracket).
- G1-tight (`f(C5)=sqrt5`) sign triple: `Delta(7/3)>0`, `Delta(5/2)=0`, `Delta(3)=0`,
  `Delta(7/2)<0`; rational order `7/3 < 12/5 < 5/2 < 3 < 7/2`; if `x<3.265544`
  then `g(12/5) >= y > 7/x > 7/3.265544 = 875000/408193 = 2.143593839...`
  (see the rounding caveat in `submission.md`).

## Independent candidate filter — usage

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/w5_calibration
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/verify_candidate.py outputs/example_candidate_window.json \
  --json-out outputs/verify_example.json
```

Input is either a flat JSON map of graph names to numbers, or
`{"name":..., "claim":"spectral_point"|"submultiplicative"|"general", "values":{...}}`.
Accepted value strings: `"sqrt5"`, `"theta"`, `"7/theta"`, `"7/3"`, etc. Recognised keys:
`C5, C5^2, C5^3, C5^4, G27, C7, C7bar, C7^2, C7^3, C7^4, C5xC7, C5xC7bar,
C7xC7bar, C7bar^2, g7_3, g12_5, g5_2, g3, g7_2` (with aliases such as `C7^c`, `C5_sq`).

Checks reported with pass/fail/info per check:

1. **Validity**: `F(G) >= alpha(G)` for all supplied graphs (including certified lower
   records `C7^4 >= 108`, etc.), `F(C5) >= sqrt5` (G1, no over-kill of C5), `F(C7) >=
   3.2588407547461085`, `F(C7bar) <= 5/2` for spectral-point claims.
2. **G27 positive control**: `F(G27) >= 6` hard, and the quality gate `F(G27) <= 7`.
3. **Monotonicity**: `F(C5) <= F(C7)` (hom C7→C5), `F(C7bar) <= F(C5)` (C7bar ≤ C5),
   plus optional `monotonicity_pairs`.
4. **Strong-product consistency**: lower bounds `alpha(C5^2)=5`, `alpha(C7^2)=10`,
   `alpha(C7xC7bar)=7`, `alpha(C5xC7)=7`, etc.; submultiplicativity
   `F(G x H) <= F(G)F(H)`; and equality `F(G x H)=F(G)F(H)` when `claim=spectral_point`.
5. **W32.3**: `xy >= 7`; `y <= min(c,7/3)`; when `x < theta` the strict window
   `y > 7/x`, upper `y <= sqrt5` if G1-tight; sign-triple checks; `g` monotonicity at
   rationals; `g(7/3)=y`, `g(5/2)=c`, `g(7/2)=x`; the 12/5 bound when `g12_5` supplied.

`--selftest` verifies seven cases: Lovász theta (fails only G27 quality gate because
`vartheta(G27)=9>7`), fractional Haemers (passes all), C5 over-kill (G1 fail),
G27=9 (gate fail), submultiplicativity violation, W32 window violation, and a synthetic
G1-tight in-window table passing all finite necessary checks.

**Important honesty note:** passing is necessary, not sufficient. The filter checks a
finite list of consequences; it does not prove that a table comes from a monotone
multiplicative spectral point or that an all-n functional exists.

## Reproduction commands

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/w5_calibration
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/exact_calibration.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/verify_candidate.py --selftest --json-out outputs/verify_selftest.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/verify_candidate.py outputs/example_candidate_window.json --json-out outputs/verify_example.json
```

Both scripts run with `-B -W error`, no `__pycache__`, no package installs, no network,
and `CUDA_VISIBLE_DEVICES=""`. Exact suite elapsed ≈ 8 s on this Mac; selftest < 1 s.

## Discrepancies / caveats found in recorded values

1. **12/5 bound rounding direction.** `spectral_synth/README.md:22,44` (and `LEAD_SUMMARY.md:8`)
   state "if `x<3.265544` then `g_phi(12/5)>2.143594`". The exact monotonicity consequence
   is `g_phi(12/5) >= y > 7/x > 7/3.265544 = 875000/408193 = 2.143593839188815`,
   which is *below* 2.143594. Strictly forcing `>2.143594` needs
   `x < 7/2.143594 = 3.2655437550207735`. The window and sign-triple themselves are unaffected.
2. **`alpha(C7^4)=108` / `alpha(C7^5)=367` overstatements in this campaign's Pod E brief.**
   `runs/phase0/pod_e_entropy/POD_BRIEF.md:18` lists `alpha(C7^4)=108` and
   `alpha(C7^5)=367` as values; the recorded status is `alpha(C7^4) in [108,114]` (Lean;
   Tier-II `[108,112]`, `docs/OPEN_PROBLEMS.md:62`) and `367` is a finite lower witness
   for `alpha(C7^5)`, not an exact equality (see `STATE_SYNTHESIS.md:199` / item 7).
3. **"Haemers = 3.5 all fields" nuance.** `STATE_SYNTHESIS.md:59` writes
   "Haemers & fractional Haemers (=3.5 all fields)". The fractional value is exactly
   `H_f^F(C7)=7/2` for every field/division ring, and the asymptotic Haemers rate is `>=7/2`;
   the finite ordinary minrank at one copy is `minrk_F(C7)=4` for tested fields, not 3.5.
4. **G27 fitting factorization is rational, not integer.** `U` (27×7) is integer but the
   solver gives rational `V`; the exact identity `M=U V^T` holds over `Q`. (Haemers bound
   only needs the rank 7 over the chosen field; a rational factorization suffices.)
5. **`alpha(C5^3)=10` certificate note.** It is exact by the integer slice DP; the
   independent HiGHS MILP run is floating-point branch-and-bound with optimal zero gap
   and is only a cross-check, not the primary proof.
