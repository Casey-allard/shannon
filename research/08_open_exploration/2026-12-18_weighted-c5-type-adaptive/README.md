# W-01 — Weighted-C5 type-adaptive test, step 1

| Field | Value |
| :--- | :--- |
| Status | **closed** — W-01 done; logical kill recorded in §5 (the required exact uniform-C5 calibration fails for this relaxation) |
| Started | 2026-12-18 |
| Question | Does the smallest `n=2` type-refined fractional-Haemers test at a type near `p*` beat Marton's `lambda(C5,P)` for the weighted pentagon `C5[359,19,8,8,348]`? |
| Builds on | Step-21 S1 (`research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md` L110–130); Step-19 Thm D2 and §4.6 (`.../socratic_step19_blackboard/STEP19_BLACKBOARD_SYNTHESIS.md` L133–134, L176–183, L216; `.../blackboard/r3_literature_weighted_pentagon.md` L20–132; `.../blackboard/r3_dual_prover.md` L37–141); H22-001 (`research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/spectral_architect/README.md` L94–133); Cycle-21 `H_f(C5^2)>=21/4` (`research/01_spectral_and_upper_atlas/c7_new_math/cycle21/sift/cycle21_sift.md` L20); Lean `fracHaemers_oddCycle` (`ShannonC7/StructuralBounds.lean` L3444) |
| Assumption it breaks | A type-adaptive (probabilistic-refinement) spectral point, not a fixed-level scalar relaxation. It is not one of the `theta_w`-tight objects named in W-01 (HTS, `theta*`, `minrank*`, ordinary Delsarte type-LP); the chosen fractional-Haemers family is strict above `sqrt(5)` on `C5` and above `theta_w` on `P*`, so it sits outside that tight class. H22-001 showed the exact-type n=2,3 values are Haemers-tight (=alpha); this W-01 adds exact LP dual certificates/residuals and the mandatory uniform-C5 calibration check. |

## 0. Verdict (one screen)

- **Weighted constants re-verified.** `alpha_w(C5[q]) = 367` (exact enumeration),
  `alpha_w^2 = 134753` (the diagonal code `{(i,2i mod 5)}`, weight `sum_i q_i q_{2i}=134753`),
  `theta_w = 367.5885577389` (weighted-theta SDP, CLARABEL; inside the record's exact rational
  bracket `[367.588537328, 367.589300180]`), `lambda(C5,p*) = 0.141752247105`,
  `p* = (0.7009033385, 0.0131837240, 0.0102275579, 0.0084503708, 0.2672350087)`.
  `H_f(C5)=5/2` is Lean-proved (`fracHaemers_oddCycle`, k=2); `H_f^F(P*)=371=max(alpha_w,|q|/2)` is Step-19 Thm D1.
- **Chosen type-refined relaxation: the fractional-Haemers (Haemers/Bukh–Cox) refinement**
  `b_n^F(P) = (1/n) log H_f^F(C5^{boxtimes n}[T_P^n])` on the exact type-class graph.
  This is the object named first in S1's first test (T1a). It is **not** HTS, `theta*`,
  `minrank*`, or the ordinary Delsarte type-LP.
- **n=2 test (all 15 two-types enumerated exactly).**
  10 types (five constant words, five adjacent pairs) have `lambda(P)=0`, `H_f(T_P^2)=1`,
  `b_2(P)=0=lambda(P)` (equality).  The five **nonadjacent-pair** types have
  `lambda(P)=log 2`, `H_f(T_P^2)=2`, `b_2(P)=log 2 / 2 = 0.34657359 < lambda(P)=0.69314718`.
  These are exact finite-level deficits only: the restriction of C5 to a nonadjacent pair is
  edgeless, so `C(C5,P)=H(P)=log 2=lambda(P)` there; the deficit is not an asymptotic gap.
  The **nearest n=2 type to p***, `P_2=(1,0,0,0,1)/2` (L1 distance 0.4655299827), is an adjacent pair:
  `lambda(P_2)=0`, `H_f(T_{P_2}^2)=1`, `b_2(P_2)=0` — **only equality**.
- **Verdict of the smallest test: no gap below `lambda(C5,P)`. At the nearest type it is equality 0=0;
  the only strict n=2 numbers are finite-level deficits at nonedge-pair types whose true type capacity is
  already `lambda(P)`.** Finite-level numbers are not Θ bounds; the corridor is unchanged.
- **Uniform-C5 calibration: FAILS** the W-01 requirement "must give `5^{n/2}` exactly".
  `H_f(C5)=5/2 != sqrt(5)=5^{1/2}` (n=1), and `H_f(C5^2) >= 21/4 = 5.25 != 5=5^{2/2}` (record,
  Cycle 21; our exact fractional-clique-cover LP gives 25/4). By the W-01 cancel condition this is a
  **logical kill of the type-refined fractional-Haemers relaxation as the calibrated type-adaptive
  candidate**. The weighted-pentagon field itself is not refuted; stop before Track M.

## 1. Weighted objects restated exactly

### 1.1 Fixed-type capacity and Marton's theta-corner entropy

Let `V(C5)=Z/5Z`, adjacency `i~j` iff `i-j = +-1 mod 5`.  For `P in P(V(C5))` (all probability
vectors on the five vertices), a rational type `P in P_n(V(C5))` has integer counts `nP_i`.
`T_P^n = {x in V(C5)^n : |{t : x_t=i}| = n P_i for all i}` is its type class, and
`C5^{boxtimes n}[T_P^n]` is the subgraph induced by that class.  With `T_epsilon^n(P)` the set
of words whose empirical type is within `epsilon` (L1) of `P`:

```
C(C5,P) := lim_{epsilon -> 0} lim_{n -> infinity} (1/n) log alpha( C5^{boxtimes n}[T_epsilon^n(P)] ).
lambda(C5,P) := min_{(u,c) orthonormal representation of C5}  sum_i P_i log 1/<u_i,c>^2.
```

Here an orthonormal representation of C5 is a family of unit vectors `u_i` with `u_i ⟂ u_j`
whenever `i,j` are nonadjacent, and `c` is a unit handle.  These are exactly S1's definitions
(spectral_synth README L112–118, after Marton 1993 and Vrana 2019/2021 Prop 3.4):

```
C(C5,P) <= lambda(C5,P),    max_P lambda(C5,P) = log theta(C5) = log sqrt(5),
lambda(C5,P) + lambda(C5, sigma_* P) = H(P),    sigma: i -> 2i mod 5,
C(C5,U) = lambda(C5,U) = log sqrt(5)           (U = uniform on 5 vertices).
```

`C(C5,P)` is open for every non-uniform full-support `P` (Tuncel–Nayak–Koulgi–Rose 2009;
Charpenay–Le Treust–Roumy 2023/25; record: r3_literature_weighted_pentagon.md §2b).
`lambda` is the entropy with respect to the theta body `TH(C5bar)`; Vrana's Prop 3.4 gives
`F_f(C5,P) = lim_n (1/n) log f(C5^{boxtimes n}[T_{P_n}^n])` for a spectral point `f`.

### 1.2 The weighted blow-up `C5[q]` and the recorded constants

For integer weights `q=(q_0,...,q_4)`, `C5[q]` is the blow-up in which vertex `i` becomes an
**independent** set of `q_i` copies, with complete bipartite adjacency between the copies of
`i` and `j` exactly when `i~j` in C5 (i.e. the G-join `C5 o (Kbar_{q_i})`).
Its weighted independence number is

```
alpha_w(q) = max_{S independent in C5} sum_{i in S} q_i.
```

For `q = (359,19,8,8,348)`, `|q| = 742` (the P* of Step 19; order B,A,V,H,D):

| Quantity | Value | Source / check |
| :--- | :--- | :--- |
| `alpha_w` | **367** | exact subset enumeration here (`checks/01_constants.py`); maximizer e.g. `{0,2}` |
| `alpha_w^2` | **134753** | recorded CP-SAT value; the diagonal code `{(i,2i mod 5)}` has weight `sum_i q_i q_{2i}=134753`, re-derived exactly here |
| `alpha_w^3` | 49475407 | recorded CP-SAT value (not recomputed here) |
| `theta_w = theta(C5[q])` | **367.5885577389** | weighted-theta SDP here (CLARABEL); record float `367.58856`; record exact rational bracket `[367.588537328, 367.589300180]` |
| `p*` (theta-optimal type) | `(0.7009033385, 0.0131837240, 0.0102275579, 0.0084503708, 0.2672350087)` | from the optimal weighted-theta matrix: `p_i = sqrt(q_i)(X sqrt(q))_i/theta_w`; matches the record to <=3e-11 |
| `lambda(C5,p*)` | **0.141752247105** | record (H22-001 / r3_constructor); verified against `log theta_w - sum p*_i log q_i` |
| `H(p*)` | 0.7460183049 | computed here |

The weighted-theta SDP used to check the number (for the 5x5 cycle):
`theta_w = max{(sqrt(q))^T X sqrt(q) : X psd, tr X = 1, X_ij = 0 for ij in E(C5)}`.
At this optimum `p_i = sqrt(q_i)(X sqrt(q))_i/theta_w`; our SDP gives
`theta_w = 367.588557738875`, `H(p*) = 0.746018304914642`, and
`exp(lambda(p*) + sum_i p*_i log q_i) = 367.5885577515` (identity check to ~1e-8).
SDP residuals: `lambda_min(X) = -2.1e-14`, `|tr X - 1| = 1.1e-16`, max edge entry `1.7e-15`.

Context of the reduction (not reproved here): Vrana's G-join formula gives
`log theta(C5[q]) = max_P [lambda(C5,P) + sum_i P_i log q_i]`; hence if
`C(C5,p*) < lambda(C5,p*)` then `Theta_w(P*) < theta_w(P*)`, and the Step-19 pentagon
sandwich `Theta(C7) <= Theta_w(H6) <= 322 + Theta_w(Q)` (Thm D2) gives `Theta(C7) < theta(C7)`.
The shortest known route is therefore a strict weighted-pentagon fixed-type gap.

## 2. Exact type-refined relaxation used in W-01

### 2.1 Definitions

For a field `F` and a finite graph `G`:

```
H^F(G)   := min { rank_F M : M_uu != 0 for all u, M_uv = 0 for every distinct nonadjacent u,v }
H_f^F(G) := inf_{b >= 1} H^F(G[Kbar_b])^{1/b}          (fractional Haemers / Bukh–Cox)
```

(`G[Kbar_b]` is the independent-set blow-up with every vertex repeated `b` times;
`H^F` is the Haemers minrank and `H_f^F` its fractional version, the strong-product
multiplicative upper bound on Shannon capacity.)  For an exact `n`-type `P` of C5 with type-class
graph `T_P^n := C5^{boxtimes n}[T_P^n]` define

```
B_n^F(P) := H_f^F( T_P^n ) = H_f^F( C5^{boxtimes n}[T_P^n] ),
b_n^F(P) := (1/n) log B_n^F(P).
```

The **type-refined (finite-level) fractional-Haemers test at level n and type P** is `b_n^F(P)`.
This is the finite-`n` form of Vrana's probabilistic refinement
`F_{H_f}(C5,P) = lim_n (1/n) log H_f^F(C5^{boxtimes n}[T_{P_n}^n])` (for `P_n -> P` rational),
which is the record's S1 "type-refined fractional Haemers" (T1a):
`F_f(C5,P)=lim_n (1/n)log f(C5^{boxtimes n}[T_{P_n}^n])`.
`H_f` is not a spectral point (it is 5/2 > sqrt(5) on C5), so we do not assume a limit here:
`b_n^F(P)` is a valid upper bound on `(1/n) log alpha(T_P^n)` and the test is the finite-`n`
screening value; a uniform sequence of values `< lambda(C5,P)` would prove a strict gap.

Why this is not one of the excluded relaxations: HTS, `theta*`, `minrank*` and the ordinary
Delsarte type-LP are `theta_w`-tight (they return `theta_w` on the weighted pentagon; record S1,
Step-22 C5 type-LP calibration 5^{d/2}).  The fractional-Haemers family is not in that class:
`H_f(C5) = 5/2 > sqrt(5)` and `H_f^F(P*) = max(alpha_w,|q|/2) = 371 > theta_w = 367.5886`
(Step-19 Thm D1, `r3_dual_prover.md` L74–140).  It is not a spectral point, so no pointwise
domination by `lambda` follows either; its type-refined values are the object tested here.
It is also not one of the four objects H22-001 scanned: H22-001 scanned fractional Haemers on
the n=2,3 exact type classes and found `H_f=alpha`; we repeat the n=2 part independently and
add the LP dual certificates plus the mandatory uniform-C5 calibration check.

### 2.2 What is new relative to H22-001

- H22-001 enumerated H_f on all 50 exact n=2,3 types (F2,F3,Q) and found every type-class graph
  Haemers-tight; its n=2 conclusion is the same as ours (10 equality / 5 finite-n deficits).
- W-01 adds: (i) the exact `n=2` LP primal-cover / dual-`z` certificates with rational
  verification and solver residuals (here); (ii) the **uniform-C5 exact calibration test**, which
  is not in H22-001 and which the fractional-Haemers family fails (here, §5).
- No claim is made that the n=2 finite-level deficits are new or evidence of an asymptotic gap.

## 3. The n=2 type-refined test

There are 15 exact 2-types.  The type-class graphs are tiny: `K1`, `K2`, or the edgeless `Kbar2`.
`alpha` is computed exhaustively; the Haemers values are exact:

```
H_f^F(T) = alpha(T)  for every n=2 type and every field F
```

because `alpha <= H_f <= H^F <= alpha`: for `K1` the 1x1 `[1]` fits (rank 1); for `K2` the
all-ones 2x2 matrix fits (rank 1 = alpha); for `Kbar2` the 2x2 identity fits (rank 2 = alpha).
`H^F >= alpha` always.  No numerical rank inference is involved.  (This also reproduces
H22-001's `H^F=H_f=alpha`.)

Grouped table (all 15 types; `counts = (n_0,...,n_4)`; `L1` is to p*):

| class | counts | # types | N | alpha=H_f | lambda(P) | b_2(P) | gap lambda-b_2 |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| constant words | `2e_i` | 5 | 1 | 1 | 0 | 0 | 0 |
| adjacent pairs | `e_i+e_{i+1}` (cyclic) | 5 | 2 | 1 | 0 | 0 | 0 |
| nonadjacent pairs | `e_i+e_{i+2}` (cyclic) | 5 | 2 | 2 | `log 2` | `(1/2)log 2 = 0.3465735903` | `0.3465735903` |

`lambda(P)=0` when the support is a clique (C=0), and `lambda(P)=log 2` for a nonadjacent pair:
the restriction is edgeless, so `C(C5,P)=H(P)=log 2=lambda(P)`.  Full per-type rows, exact
`L1` distances, and `b_2` are in `checks/results/02_n2_types.json`; the `L1`-nearest 2-type
to p* is **`P_2=(1,0,0,0,1)/2`** (counts `(1,0,0,0,1)`), an adjacent pair, with
`L1=0.4655299827`, `lambda(P_2)=0`, `H_f(T_{P_2}^2)=1`, `b_2(P_2)=0` — **equality, no gap**.

**Answer to W-01 item 4.** At the smallest (`n=2`) type-refined test: the nearest type to p*
gives only **equality** (0=0).  Over all 15 n=2 types, 10 give equality and 5 give the finite
deficit `(1/2)log 2 < log 2`; those five types have exact capacity `lambda(P)`, so none is an
asymptotic gap.  The n=2 test therefore produces **no gap below `lambda(C5,P)`**.  (No
`n=2` value is above `lambda`; the geometric mean bound `b_2 <= lambda` holds in the table.)
These are finite-level screens, **not** Θ(C7) bounds.

## 4. Dual certificate and residual (n=2)

For each n=2 type-class graph `T` the fractional clique-cover LP is

```
chi_fbar(T) = min { sum_S y_S : y_S >= 0, sum_{S ni v} y_S >= 1 for all v }
            = max { sum_v z_v : z_v >= 0, sum_{v in S} z_v <= 1 for every clique S }
```

(S ranges over all nonempty cliques of `T`).  Its value is an upper bound on `alpha(T)` and,
on these n=2 type-class graphs, equals `alpha = H_f`.  `checks/03_lp_certificates.py` solves
primal and dual with HiGHS, then rounds `(y,z)` to exact rationals and checks them with
`fractions.Fraction`.  Exact certificates:

| graph | primal cover | dual `z` | optimum |
| :--- | :--- | :--- | :--- |
| `K1` | single-vertex clique weight 1 | `z_v=1` | 1 |
| `K2` | the edge clique weight 1 | `z=(1/2,1/2)` | 1 |
| `Kbar2` | the two singleton cliques weight 1 each | `z=(1,1)` | 2 |

Every one of the 15 rows has `primal = dual = alpha`, exact duality gap 0, exact rational
certificate accepted by `checks/04_verify_certificates.py` (which rebuilds the graphs and
the clique list itself and does not use SciPy).  HiGHS residuals were all zero: max
`|coverage-1| = 0`, max clique-sum violation `= 0`, min `y,z >= 0`.  JSON:
`checks/results/03_lp_certificates.json`; independent exact verification:
`checks/04_verify_certificates.py` prints `ALL EXACT CHECKS PASS`.
The theta SDP of §1.2 is separately numerical (CLARABEL); its primal residual is recorded above
and its value lies inside the record's exact rational bracket.

## 5. Uniform-C5 calibration — logical kill

W-01 requires: *the uniform-C5 calibration must give `5^{n/2}` exactly*.  For the
fractional-Haemers family this is false already at n=1 and again at n=2:

| n | relaxation value | required `5^{n/2}` | verdict |
| ---: | :--- | :--- | :--- |
| 1 | `H_f(C5)=5/2=2.5` (Lean `fracHaemers_oddCycle`, k=2) | `sqrt(5)=2.2360679...` | **not equal** |
| 2 | `H_f(C5^2) >= 21/4 = 5.25` (record, Cycle-21 orbit LP) | `5` | **not equal** |
| 2 | fractional-clique-cover LP surrogate of C5^2 = **25/4 = 6.25** (exact certificate, `checks/03`, `04`) | `5` | **not equal** |

So the type-refined fractional-Haemers relaxation does **not** calibrate to `5^{n/2}` on the
uniform pentagon.  The excluded ordinary Delsarte C5 type-LP, by contrast, does reproduce
`5^{d/2}` (record, Step-22 `w2_fusion_C5_passband.py`: d=1,2,3 -> `sqrt(5),5,sqrt(125)`);
that is expected because it is a `theta_w`-tight spectral-point bound.  The mismatch above is
therefore not a numerical artefact — it is the structural fact that `H_f` is not a spectral
point (`H_f(C5)=2.5>sqrt(5)`; `H_f(C5^2)>=21/4>5`, cf. the same record).

**Cancel condition (W-01):** "if ... the uniform-C5 calibration fails, record that logical kill
and stop."  We record here that the type-refined fractional-Haemers relaxation fails the strict
uniform-C5 calibration.  This is a **logical kill of this relaxation as the calibrated
type-adaptive candidate** (not a refutation of the weighted-pentagon problem, and not a Θ bound).
The exact n=2 negative screen and the calibration kill are the deliverables of W-01; Track M
is not started.

## 6. Controls, prior art, statuses

**Calibration quartet.**

| Gate | Status | Evidence |
| :--- | :--- | :--- |
| G1 C5 | **FAIL (exact calibration)** | `H_f(C5)=5/2 != sqrt(5)`; `H_f(C5^2)>=21/4 != 5`; exact LP surrogate `25/4 != 5` (§5). It does not over-kill C5 (all values are valid upper bounds `>= true value`), but it is not exact. |
| W32.3 | not applicable | no new multiplicative spectral point is produced (H_f is not a spectral point; no Θ bound claimed. Corridor unchanged.) |
| G27 | not computed | no candidate spectral point constructed to evaluate on G27; flagged. |
| G0/null | not applicable | the n=2 type-class graphs are exact zero-conflict graphs (no empirical/ghost layer; no null runs). |

**Prior-art lookups (wick `scripts/archive_search.py`).**  Queries included
`"type-refined fractional Haemers fixed type weighted pentagon"`,
`"type-adaptive Delsarte type-LP weighted C5 blow-up"`,
`"C5 type-LP symmetry reduced dual certificate"`,
`"fractional Haemers Bukh Cox fitting matrix formula"`,
`"Haemers C5 squared strong product minrank 5"`,
`"uniform C5 calibration must give sqrt5^n type LP"`,
`"type margin fixed p D5 wreath S_n type LP C5"`.
Diagnostic hits: H22-001 (already did the n=2,3 H_f scan; all Haemers-tight); Step-21 S1
(type-refined FRH is its first test); Step-22 F1 (C5 pass-band type-LP is `theta`-tight:
`sqrt(5)^d` value, no weighted gap); H22-001's "what would change the verdict" (n~100 types
or a per-k bound); Cycle-21 `H_f(C5^2)>=21/4`; `fracHaemers_oddCycle` Lean theorem;
Step-19 D1 (`H_f(P*)=371`,`H_f(C5[q])=max(alpha_w,|q|/2)`).

**Statuses used below:** proved (Lean) = the Lean theorem; computer-assisted (exact arithmetic) =
exact enumeration/rational LP certificate checked here; numerical = SDP solver value; record = a
previously recorded exact/computer-assisted value cited with its path; conjecture = none.

## 7. Files and how to reproduce

All paths below are under `checks/`:

| file | what it does | environment |
| :--- | :--- | :--- |
| `01_constants.py` | exact alpha_w, diagonal alpha_w^2; weighted-theta SDP + p* + H(p*) | wick `.venv`, CLARABEL (cvxpy); exact part stdlib |
| `02_n2_types.py` | 15 n=2 types, type-class graphs, alpha, lambda, b_2, L1 to p* | stdlib only |
| `03_lp_certificates.py` | fractional clique-cover LP primal+dual for each type class and C5^2; rational rounding; residuals | wick `.venv`, HiGHS/SciPy |
| `04_verify_certificates.py` | independent exact verifier: rebuilds graphs/cliques, checks rational y,z certificates, alpha and C5^2 (alpha=5, omega=4, LP=25/4) | stdlib only, `-W error` clean |
| `05_uniform_calibration.py` | records the failed exact uniform-C5 calibration and the required `5^{n/2}` table | stdlib only |
| `results/01_constants.json` ... `results/05_uniform_calibration.json` | machine-readable outputs | |

Reproduce:
```
cd research/08_open_exploration/2026-12-18_weighted-c5-type-adaptive/checks
python3 -B 02_n2_types.py && python3 -B 05_uniform_calibration.py && python3 -B -W error 04_verify_certificates.py
# on wick (exact weighted-theta SDP and HiGHS LPs):
/home/callard/shannon/.venv/bin/python -B 01_constants.py
/home/callard/shannon/.venv/bin/python -B 03_lp_certificates.py
```
The W-01 computation was run on wick (`.venv`: cvxpy/CLARABEL, SciPy/HiGHS); no background jobs
remain.  Local exact checks use `python3 -B`.

## 8. Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| `alpha_w(C5[q])=367` | computer-assisted (exact arithmetic) | `01_constants.py` enumerates all independent sets | `01_constants.json` agrees | exact, weight 367 |
| `alpha_w^2=134753` (diagonal code) | computer-assisted (exact arithmetic) / record | `01_constants.py` computes `sum_i q_i q_{2i}=134753`; record CP-SAT upper value 134753 | arithmetic recheck | — |
| `theta_w=367.5885577389` | numerical + exact record bracket | CLARABEL SDP `367.588557738875`; record bracket `[367.588537328,367.589300180]` | SDP primal residual and record exact certificate | not a Θ bound |
| `H_f^F(T_P^2)=alpha(T_P^2)` for all 15 n=2 types (any field) | computer-assisted (exact arithmetic) | explicit fitting matrices K1/K2/Kbar2; H22-001 scan agrees | `02` exhaustive alpha; K1/K2/Kbar2 matrices check ranks 1/1/2; `04` exact | G1 fails (see above) |
| n=2 nearest type `P_2=(1,0,0,0,1)/2`: lambda=0, b_2=0 -> equality | computer-assisted (exact arithmetic) | `02_n2_types.json`, `04_verify_certificates.py` | two independent scripts | finite screen, no Θ claim |
| all n=2 types: 10 equality, 5 finite deficit (closes to lambda) | computer-assisted (exact arithmetic) | table §3; nonedge-pair capacity exactly log 2 (edgeless restriction) | `04` | — |
| uniform-C5 exact calibration fails: `H_f(C5)=5/2`, `H_f(C5^2)>=21/4`, LP surrogate 25/4 | proved (Lean) for C5; record for C5²; computer-assisted (exact arithmetic) for LP | `fracHaemers_oddCycle` k=2; Cycle-21 line 20; `03`/`04` rational LP | Lean is read-only checked; LP exact verified | **G1 FAIL (exact)**; logical kill recorded |
| corridor unchanged, no Θ bound | not a claim; finite-level only | no all-n bound produced | — | — |

## 9. Closing summary

W-01 is complete.  The weighted objects and constants were restated and re-verified
(`alpha_w=367`, `alpha_w^2=134753`, `theta_w≈367.58856`, `lambda(C5,p*)=0.1417522471`).
The chosen type-refined relaxation, the fraction-Haemers bound `b_n^F(P)` on exact type-class
graphs, was computed for all 15 n=2 types with exact LP dual certificates and residuals:
at the type nearest p* it gives only **equality** (`lambda=0`, `b_2=0`), and over all n=2
types the only strict deficits are five finite-level deficits on nonedge-pair types whose
type capacity already equals `lambda` — no asymptotic gap and no Θ result.  The mandatory
uniform-C5 calibration fails for this relaxation (`5/2 != sqrt 5` at n=1; `>=21/4 != 5` at n=2),
so the W-01 cancel condition is recorded as a **logical kill** of the type-refined
fractional-Haemers relaxation as a calibrated type-adaptive candidate.  No Track M work was
started; the weighted-pentagon route is not refuted.
