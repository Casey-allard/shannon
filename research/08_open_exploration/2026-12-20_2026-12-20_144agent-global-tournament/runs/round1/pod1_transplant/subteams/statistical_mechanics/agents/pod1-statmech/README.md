# Pod 1d lead (`pod1-statmech`) — hard-core contraction-regime obstruction on `C7^d`

**Run artifact:** `script.py` → `output.json` (deterministic, ~0.9 s, `python3 -B -W error`, no external files).
**Status:** negative obstruction / exact-arithmetic calibration, not a candidate.

## What is proved / computed

1. **Certified `vartheta(C7)` enclosure.** A 110-digit `Decimal` Taylor evaluation of
   `cos(pi/7)` gives `vartheta(C7) = 7 cos(pi/7)/(1+cos(pi/7)) =
   3.31766720739409539273320829807238137146193102199668...`, enclosed in an explicit
   rational interval of width `1e-40`; it rounds to the map value `3.3176672073940954`
   at 16 digits. (Exact decimal-interval computation.)

2. **Exact independence polynomials by integer transfer matrix** (29 independent-set
   states of `C7`, exact polynomial trace `Tr T^7`):
   - `Z_{C7}(x) = 1 + 7x + 14x^2 + 7x^3`, roots `-0.26302377, -0.40899095, -1.32798528`;
   - `Z_{C7^2}(x) = 1 + 49x + 980x^2 + 10388x^3 + 63553x^4 + 229908x^5 + 486668x^6
     + 576856x^7 + 346381x^8 + 81095x^9 + 980x^10`, with `Z(1)=1,796,859`, `i_10=980`,
     all 10 roots real negative, minimum zero modulus `0.07315032478886943`.
   These exactly reproduce the values recorded in the obstruction map (Bucket 28) and in
   `PROBLEM_ANATOMY_PHYSICS.md` (`I_2 = 1,796,859`). (Exact integer arithmetic. An exact
   rational Sturm sequence on `Q(x)=Z(-x)` certifies exactly 10 distinct positive real
   roots of `Q`, hence all 10 roots of `Z` are real negative, and brackets the smallest
   zero modulus in `(731503/10^7, 731504/10^7) = (0.0731503, 0.0731504)`; the printed
   root moduli are double-precision renderings with relative residuals `<= 6e-16`.)

3. **Exact contraction-regime accounting for `d=1..7`.** For `G_d = C7^⊠d`
   (`N=7^d`, closed-neighbourhood size `3^d`, degree `D_d=3^d-1`) let
   `rho_d = (vartheta(C7)/7)^d` be the capacity-scale particle density and
   `lambda_min(rho_d) = rho_d/(1-rho_d)`.
   - `lambda_min` is a **rigorous lower bound** on any hard-core activity whose mean
     occupancy per site is `rho_d`: adding edges can only decrease occupancy (monotone
     hard-core measure), and the empty graph saturates occupancy `lambda/(1+lambda)`.
   - Kotecký–Preiss / Mayer convergence for monomer polymers of weight `lambda` and
     exclusion degree `D_d = 3^d-1` holds for `|lambda| <= 1/(e*3^d)` = `lambda_KP(d)`.
   - The exact hard-core uniqueness threshold on the `D`-regular tree is
     `lambda_u(D) = (D-1)^(D-1)/(D-2)^D` (`D>=3`), `lambda_u(2)=+infinity`.

   Exact rational/interval comparisons (using the rational enclosure of `vartheta` and
   exact integer powers for `lambda_u`) give:

   | d | `rho_d` | `lambda_min` (rigorous) | `lambda_KP` | `lambda_min/lambda_KP` | `lambda_u(3^d-1)` | `lambda_min > lambda_u` |
   |---:|---:|---:|---:|---:|---:|:---:|
   | 1 | 0.473952 | 0.900969 | 0.122626 | 7.347 | +inf | no |
   | 2 | 0.224631 | 0.289708 | 0.040875 | 7.088 | 0.490316 | no |
   | 3 | 0.106464 | 0.119150 | 0.013625 | 8.745 | 0.115613 | **yes** (margin 0.003536) |
   | 4 | 0.050459 | 0.053140 | 0.004542 | 11.701 | 0.035073 | **yes** |
   | 5 | 0.023915 | 0.024501 | 0.001514 | 16.184 | 0.011350 | **yes** |
   | 6 | 0.011335 | 0.011465 | 0.000505 | 22.719 | 0.003747 | **yes** |
   | 7 | 0.005372 | 0.005401 | 0.000168 | 32.109 | 0.001245 | **yes** |

   Consequences:
   - For every `d=1..7`, `lambda_min(rho_d) > lambda_KP(d)`, with ratio growing like
     `e*(3*vartheta/7)^d/(1-rho_d)` and base `3*vartheta/7 = 1.421857...^d`. The rigorous
     convergent low-activity cluster expansion never reaches capacity-scale density.
   - Already at `d=3` the rigorous lower bound `lambda_min` exceeds even the exact
     tree/Bethe uniqueness threshold `lambda_u(3^d-1)`; the gap grows to `4.34x` at
     `d=7`. (At `d=2`, `lambda_min/lambda_u = 0.591`.) This sharpens Stage 11's
     `O1` accounting, which compared only to the conservative Dobrushin bound
     `lambda < 1/(3^d-2)` (first crossed at `d=2`) and to the asymptotic estimate
     `lambda_c ~ e*3^{-d}`.

4. **Exact-polynomial hard-core densities on `C7` and `C7^2`.**
   On `C7^2`, at the Lee–Yang zero-free radius `lambda = 0.07315` the hard-core density
   is `0.04570`; at `lambda_KP(2)=0.04088` it is `0.03035`; at the Dobrushin bound
   `1/7` it is `0.06761`; at `lambda_min(rho_2)=0.28971` it is `0.09325`; at the tree
   uniqueness threshold `lambda_u(8)=0.49032` it is `0.11213`; even at `lambda=10` it is
   only `0.17780`. The target density `rho_2 = 0.22463` is unreachable on the finite
   graph anyway because `alpha(C7^2)/49 = 10/49 = 0.20408 < rho_2`. Thus both the
   zero-free disk and the uniqueness regime sit far below capacity-scale density.
   (Densities are double-precision evaluations of the exact polynomials.)

## What is only diagnostic / numerical

- The tree threshold `lambda_u(D)` is an exact rational number and the inequality
  `lambda_min > lambda_u` is exact, but `lambda_u` is the threshold on the infinite
  `D`-regular tree, not on `C7^d` (which has many short cycles/cliques). It is the
  sharp Bethe/cavity benchmark, not a theorem that the actual hard-core model on `C7^d`
  is non-unique. The **rigorous** statement is the Kotecký–Preiss gap in item 3.
- The numerical values `lambda_min`, densities and root moduli are floating-point
  renderings; the comparisons `lambda_min > lambda_KP` and `lambda_min > lambda_u`
  are decided in exact rational arithmetic (`Fraction`), not from those renderings.
- No claim is made that `Theta(C7) < vartheta(C7)`; this artifact is an obstruction to
  a proof strategy, not an upper bound.

## Prior art, closed buckets, and what a future attempt must break

- Stage 11 `research/02_discovery_stages/stage11/seminar/pos1_e1.md` (`O1`,`O2`)
  already refutes low-`lambda` Kotecký–Preiss / Dobrushin / Lee–Yang analytic
  continuation for `C7^d`: `Dobrushin lambda < 1/(3^d-2)`, `KP lambda <= 1/(e 3^d)`,
  typical sets at `lambda_c` of size `~(7/3)^d`, and zero pinching. The obstruction
  map's Bucket 28 already records that real-rootedness of `Z_{C7^2}` yields only
  Turán-type lower bounds. This artifact is a sharper exact-calibration of that closure
  (exact transfer-matrix polynomial, exact tree-threshold crossover at `d=3`), not a new
  mechanism and not a candidate.
- **Closest buckets:** 7 (entropic / chain-rule / classical channel), 9 (Fourier
  saddle), 28 (Lee–Yang zeros / real-rooted independence polynomial), plus the
  cluster-expansion closure in Stage 11 O1–O2.
- **Closed assumption a future statistical-mechanics attempt must break:** the
  contracting / uniqueness / convergent-polymer-expansion assumption
  (`|lambda| < lambda_KP(d)` or `< lambda_u(D_d)`) at capacity-scale activity, OR the
  assumption that a classical hard-core partition-function functional can be
  `boxtimes`-submultiplicative and asymmetric enough to land in the W32.3 window.
  Any candidate must be non-perturbative (ordered/glass phase, `lambda >= lambda_u`),
  preserve `C5 >= sqrt(5)` and break `E`-vs-`Ebar` symmetry (see map §5 Target (b)).

## Killed ideas

- **Low-activity Mayer / Kotecký–Preiss cluster expansion to capacity density** —
  killed by exact gap `lambda_min(rho_d) > lambda_KP(d)` for all `d>=1` in scope.
- **Even the exact tree-uniqueness contracting regime** — fails from `d=3` by exact
  rational comparison.
- **Lee–Yang zero-free disk on `C7^2`** — exact polynomial puts the boundary at
  `0.07315`, where density is `0.0457`, far below `rho_2 = 0.2246`.
- **No quantitative graph functional candidate is proposed here**, so there is no
  candidate directory or gate result attached to this agent; subteam candidates/gate
  verdicts are owned by `p1d-w3` (and any worker candidate) and summarized in
  `SUBTEAM_REPORT.json`.

## Falsifier

Exhibit a polymer/cluster resummation whose convergence domain reaches
`lambda_min(rho_d)` at `d>=3`, or a nonlinear resummation that yields a
`boxtimes`-submultiplicative functional `phi` with `phi(C7)<vartheta(C7)` and
`phi(Cbar7)>1+sec(pi/7)`. Passing the shared gate is necessary, not sufficient.
