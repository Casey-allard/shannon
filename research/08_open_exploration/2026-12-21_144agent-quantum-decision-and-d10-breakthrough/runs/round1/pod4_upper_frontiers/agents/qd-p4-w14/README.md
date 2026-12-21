# qd-p4-w14 — Independent verification & dual certification of d=3 θ′/Lasserre SDPs on C7^⊠3

**Agent:** `qd-p4-w14` (Pod 4, frontier `B-verification`)
**Verdict:** **verified (computer-assisted exact over K = Q(2cos(2π/7))).**
For `d = 1, 2, 3, 4` (numerical LP for d=4; exact certificate for d=1,2,3)
`θ′(C7^⊠d) = θ(C7^⊠d) = θ(C7)^d` exactly. In particular

```
θ′(C7^⊠3) = θ(C7^⊠3) = θ(C7)^3 = -1519 + 392 t + 686 t^2   (t = 2cos(2π/7))
            = 36.5172832691837…                    (θ(C7) = -11 + 4t + 6t^2 = 3.317667207394094…)
```

There is **no strict finite-d gap** for Schrijver θ′ on C7^⊠3 (or d≤4). This
extends Bucket 10 (`θ′=θ=θ+` on C5, C7, C7^2) to d=3,4 with exact certificates.
The symmetry-group correction is confirmed: **|C7 wr S3| = 2058** and
**|D7 wr S3| = 16464 = |Aut(C7^⊠3)|**; the brief's "D7 wr S3 (order 2058)"
conflated the two groups. 2058 = 7³·3! is the index-8 subgroup Z7³⋊S3.

## 1. Method (two independent reductions + exact certificate)

* `C7^⊠d` is the Cayley graph on Z7^d with connection set S = {−1,0,1}^d\{0}.
* Every automorphism includes translations; averaging an optimal X over the
  automorphism group preserves PSD, trace, edge zeros **and entrywise
  nonnegativity** (for θ′), so an invariant optimal X exists. Hence the SDP
  collapses to a finite LP — no numerical SDP gap at all.
* **Reduction A (full signed-permutation orbits):** X_{uv}=f(u−v), f invariant
  under B_d = {±1}^d⋊S_d (order 2^d d!). Orbits = multisets of |differences|,
  C(d+3,3): d=1→4, d=2→10, d=3→20 (17 free; 3 edge orbits forced 0), d=4→35.
  Since X is translation-invariant it is diagonalised by the Fourier characters
  of Z7^d; PSD ⇔ λ_k = Σ_d f(d) e^{2πi k·d/7} ≥ 0 for all k (real algebraic
  numbers in K). θ′ adds f(d) ≥ 0. This is a finite LP over K.
* **Reduction B (translation only, independent):** 158 free difference classes
  at d=3 (the lead's `lead_theta_prime_fast.py` also uses this). Values agree
  to **3.91e-13** with Reduction A.
* **Exact arithmetic:** K = Q[t]/(t³+t²−2t−1), t = 2cos(2π/7). Every
  coefficient, every eigenvalue, primal and dual objective are elements of K
  with `Fraction` coefficients. Zero / sign tests are exact (rational
  isolating interval + exact bisection on the cubic; zero iff all three
  coefficients vanish).

### 1.1 Exact primal certificate (d=3)

`X₁` = optimal 1-D circulant with `f(0)=1/7, f(1)=0, f(2)=a, f(3)=b`, where
`a = 0.114562533686405…`, `b = 0.050985123984601…` are the exact K-solution of
the two active-eigenvalue equations
`a·(t²−2) + b·(−t²−t+1) = −1/7`,
`a·(−t²−t+1) + b·t = −1/7`.
`X* = X₁^{⊗3}` (tensor product) is feasible for θ′: exact entries ≥ 0, edge
zeros exact (every edge difference has a ±1 coordinate where f(1)=0), trace
= 1 (f(0,0,0)=1/343), **all 20 Fourier eigenvalues ≥ 0 exactly** (16 are zero,
4 positive), objective `<J,X*> = 343 Σ_d f(d) = θ(C7)^3` **symbolically**.

### 1.2 Exact dual certificate (d=3)

The LP dual `y ≥ 0` on the 20 PSD eigenvalue orbits was recovered exactly over
K on 9 orbits (all multisets from {0,1,2} except 000): `y ≠ 0` on
(0,0,1),(0,0,2),(0,1,1),(0,1,2),(0,2,2),(1,1,1),(1,1,2),(1,2,2),(2,2,2).
Verified exactly: all y ≥ 0; all 16/16 dual constraints for the positive primal
orbits are **tight equalities**; dual objective `1 + (1/343)Σ y = θ(C7)^3`
**exactly equal** to the primal objective. Thus
`θ′(C7^3) ≤ θ(C7)^3 ≤ θ′(C7^3)` with no floating-point step.

### 1.3 Rigorous rational enclosure (secondary)

`t ∈ [1246979/10^6, 1246980/10^6]` (exact root bracketing of the cubic) gives
`θ(C7)^3 ∈ [36.517215807620531, 36.517327551237749]`, width 1.12e-4. The
exact symbolic equality above is stronger.

## 2. θ′ vs θ, submultiplicativity, and finite-d vs asymptotic

| d | θ(C7^d) | θ′(C7^d) | exact equality |
|---:|---:|---:|---|
| 1 | 3.317667207394095 | 3.317667207394095 | exact (K) |
| 2 | 11.006915699018133 | 11.006915699018135 | exact (K, primal+dual) |
| 3 | 36.517283269183700 | 36.517283269183764 | exact (K, dual on 9 orbits) |
| 4 | 121.152193205291567 | 121.152193205291738 | numeric LP, agree to 2e-13; = θ(C7)^4 |

(HiGHS float LP values; primal/dual gaps 0 or ≤ 7.1e-15; the tiny spread is
float tolerance. Exact symbolic values are in `outputs/verify_theta_prime_exact.json`.)

**Products compared:**

* `θ′(C7)^3 = 3.317667…³ = 36.5172832691837… = θ′(C7^3)` (difference exactly 0 symbolically).
* `θ′(C7)·θ′(C7^2) = 3.317667…·11.006915… = 36.5172832691837… = θ′(C7^3)`.
* `θ(C7)^3 = 36.5172832691837… = θ′(C7^3)`.
* `θ′(C7^4) = 121.152193205291… = θ(C7)^4`: no gap at d=4 either.

**Why equality holds for every d (not just d≤4):** `X₁` is entrywise
nonnegative (`f(2),f(3)>0, f(1)=0, f(0)=1/7>0`), so `X₁^{⊗d}` is feasible for
`θ′(C7^d)` with value `θ(C7)^d`; and Lovász θ is multiplicative under the
strong product (`θ(G⊠H)=θ(G)θ(H)`, Lovász 1979), so
`θ′(C7^d) ≤ θ(C7^d) = θ(C7)^d`. Hence **θ′(C7^d)=θ(C7)^d for all d**.

**Multiplicativity facts (literature, checked via web):**

* Lovász θ: `θ(G⊠H)=θ(G)θ(H)` for all graphs ([Knuth/Lovász; Cubitt et al. 2014](https://arxiv.org/html/1310.7120v1); [Observations on the Lovász θ-function](https://ar5iv.labs.arxiv.org/html/2301.02820) eq. (163)).
* Schrijver θ′: `α(G) ≤ θ′(G) ≤ θ(G)`. It is **supermultiplicative** on the
  strong product (`X⊗Y` is feasible for θ′), but **not submultiplicative in
  general**: [Sason, arXiv:2505.07778 / AIMS Mathematics 10(7):15294–15301 (2025)](https://arxiv.org/abs/2505.07778)
  gives a 32-vertex Gilbert graph `G = ({0,1}^5, 1≤d_H≤2)` with `θ′(G)=4=α(G)`
  but `Θ(G) > θ′(G)`; since `α(G^2) ≤ θ′(G^2)`, this forces
  `θ′(G^2) ≥ α(G^2) > 16 = θ′(G)^2`.
* So in general a strict finite-d gap `θ′(G^3) < θ′(G)^3` would **not** by
  itself iterate to an asymptotic bound; submultiplicativity fails. For
  `C7^⊠d` the question is moot: there is no gap at any d, and the iterated
  value is just `θ(C7)=3.317667207394…`, far above the certified lower bound
  `3.258840754746…`. The θ′ route cannot move the corridor.
* Vertex-transitivity alone does not force θ′=θ in general: Schrijver's
  vertex-transitive `G_S` (0-1 strings length 6, Hamming distance ≤3) has
  `θ′(G_S) < θ(G_S)` ([NTU thesis appendix](https://dr.ntu.edu.sg/bitstream/10356/103786/1/lovasz_mon_dec06.pdf)).
* **Finite-d vs asymptotic:** the Lasserre level-2 / 3-point Terwilliger
  values (e.g. prior `θ₃(C7^3)=35.127881`, prior Lasserre-2 interval
  `[33.96868, 34.02903]` for C7^3, both `< θ(C7)^3`) are finite-d ceilings on
  `α(C7^3)`; they are different objects from θ′ and are not certified
  submultiplicative here. No asymptotic claim is made from them.

## 3. Symmetry group order correction (verified)

`outputs/verify_symmetry_and_solvers.json` / `.log`:

* `H = Z7³⋊S3 = C7 wr S3`: **2058** distinct affine maps (7³·3!), all
  adjacency-preserving; no reflections. Ordered-pair orbits under H: **84**.
* `G = Z7³⋊B3 = D7 wr S3` (B3 = {±1}³⋊S3, order 48): **16464** distinct
  affine maps (14³·6), all adjacency-preserving; contains reflections; H is
  the index-8 subgroup. Ordered-pair orbits under G: **20** (16 free θ′
  variables after trace + 3 edge orbits).
* **Full automorphism group:** the local graph at 0 on the 26 neighbours has
  exactly **48 automorphisms** (exact backtracking; cells sizes 6,8,12), so
  the stabiliser of 0 in Aut is exactly B3 (order 48); with vertex
  transitivity (343 vertices) `|Aut(C7^⊠3)| = 343·48 = 16464 = |D7 wr S3|`.
  So D7 wr S3 is the full automorphism group, and the brief's "D7 wr S3
  (order 2058)" is wrong: 2058 = |C7 wr S3|, 16464 = |D7 wr S3|.

## 4. Solver independence & PSD block checks

* HiGHS (full-orbit 16-var LP): θ′=36.517283269183764, dual 36.517283269183764, gap 0.
* HiGHS (translation-only 158-var LP): 36.517283269184155.
* CVXPY **CLARABEL** (same 16-var LP): 36.51728351539077 (diff 2.5e-7).
* CVXPY **SCS** (`eps_abs=eps_rel=1e-9`): 36.51728327682441 (diff 8e-9).
* Full 343×343 primal from `X₁^{⊗3}`: min entry 0, edge entries exactly 0,
  trace 1, **min eigenvalue −2.88e-17**, objective_J 36.51728326918372.
* Full 343×343 HiGHS primal: min entry 0, min eigenvalue −5.89e-17,
  objective_J 36.51728326918376.
* Exact certificate: 20 Fourier eigenvalues exact over K (all ≥0); exact dual
  eigenvalues y≥0 verified over K (not floating point).

## 5. Same-pod cross-check (see `outputs/crosscheck_same_pod.json`)

* Lead `qd-pod4/lead_theta_prime_output.json`: C7^3 θ=36.51728326918404,
  θ′=36.517283269184155; C7^2 11.006915699018121/133; C7 3.3176672073940945
  — agrees with my values to ≤4e-13.
* `qd-p4-w10`: θ(C7)^3=36.51728326918374, correctly flags brief's 36.517666
  as a typo (diff 3.827e-4). My exact K value confirms 36.5172832691837.
* `qd-p4-w12/out/level1_check.json`: θ′(C7^3)=36.517283269183665, diff
  −7.8e-14 vs θ(C7)^3 — agrees with my exact certificate.
* **Lasserre level-2:** w11's d=1 Lasserre-2 value CLARABEL
  3.000000015636719 / SCS 3.0000016909087153 / dense 3.0000000019889717
  (~3 = α(C7)); w11 d=2 CLARABEL emitted `Solution may be inaccurate` and no
  certified value; w11 built d=3 structure (nvars 22,671; K=20) but delivered
  no solve. w12's fresh C7^3 run in `las2_run.log` stopped at iteration 100:
  P=34.23500, D=33.85262 (gap 0.382, **not converged/not certified**).
  w12's `comparison.json` quotes prior stage-41 Lasserre-2 C7^3 values
  LB_strict=33.9686813, UB_trace=34.0290267, rest — **prior-campaign numbers,
  not independently re-solved here**. My seat did **not** certify any
  Lasserre level-2 C7^3 value.
* **Unreconciled count discrepancy:** w11/w12 report k4=22,248 independent
  4-subset orbit variables; w15 reports 21 full-Gamma orbits of independent
  4-subsets and 86,342 anchored H0-orbits. These are different quotient
  objects; the w11/w12 Lasserre variable model was not independently
  reconciled and should not be cited as certified.

## 6. Calibration

* C5 control (same LP): θ(C5)=θ′(C5)=2.23606797749979=√5, θ′(C5^2)=5.0
  (matches lead's `lead_theta_prime_output.json` and Bucket 10).
* θ(C7) closed form reproduced to 1e-15: 7cos(π/7)/(1+cos(π/7)).
* No quantum/entanglement or lower-bound calibration is in this seat's scope.

## 7. Limitations (honest)

1. Only θ/θ′ are certified. No Lasserre level-2 C7^3 value is certified by
   this seat; the only in-pod C7^3 level-2 trajectory is unconverged
   (w12 P=34.235, D=33.85262), and w11/w12's 22,671-variable model and
   k4=22,248 count conflict with w15's 21/86,342 counts.
2. d=4 equality is from float LP + the all-d tensor/multiplicativity proof,
   not from an exact K dual at d=4.
3. Exact certificates are computer-assisted over K (Fraction arithmetic in
   `verify_theta_prime_exact.py`), not Lean-verified.
4. Literature facts (θ multiplicativity, θ′ non-submultiplicativity, Schrijver
   vertex-transitive example) are cited from public web sources, not
   re-proved here.
5. Brief's `θ(C7)^3 = 36.517666` is wrong; correct is 36.5172832691837.

## 8. Files & reproduction

```
scripts/verify_theta_prime_exact.py     # exact K primal+dual, LP reductions d=1..4
scripts/verify_symmetry_and_solvers.py  # group orders, Aut(local)=48, CLARABEL/SCS, 343x343 PSD
scripts/explore_theta_prime.py          # earlier exploratory orbit LP
outputs/verify_theta_prime_exact.json   # exact certificate + all numbers
outputs/verify_theta_prime_exact.log
outputs/verify_symmetry_and_solvers.json
outputs/verify_symmetry_and_solvers.log
outputs/crosscheck_same_pod.json        # same-pod cross-check ledger
```

Run (pinned env): `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/verify_theta_prime_exact.py`
(~13 s) and `... scripts/verify_symmetry_and_solvers.py` (~82 s).
