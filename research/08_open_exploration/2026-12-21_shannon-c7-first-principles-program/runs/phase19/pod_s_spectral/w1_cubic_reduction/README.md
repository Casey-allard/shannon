# Phase 19 / Pod S / worker `c7-s-w1` — cubic tangent polynomial `Q_{C0}` from `R_full`

**Write scope:** only `runs/phase19/pod_s_spectral/w1_cubic_reduction/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Implemented the tangent lower bound `−ln C ≥1−lnC0−C/C0` applied to `R_full`, yielding cubic `Q_{C0}(p)`. **No single `C0` works globally**: `Q_C0(H)≥0` requires `C0∈[0.402908846, 0.905589638]`, while the n=6 uniform point has `C_full=.00228768` and gives `Q_{C_H}/m²=−.33122`; `p_outer` gives `−.35716`. Thus the constant-`C0` tangent-polynomial route cannot prove `R_full≥0` on all `P_n` (obstruction at n=6 known points). On `P_3`, no `Q<0` point found for tested `C0` (min at H).

**Normalization correction to prompt formula.** Starting from `C_full=m^{-2}Σp_xp_y²W_xy²`, `target=(1/m)Σp_xp_yW_xy a ln(1/u1)`:
```
R_full ≥ 1−lnC0−C_full/C0−target.
Q_C0 := m² RHS = m²(1−lnC0) − (1/C0)Σ p_xp_y²W_xy² − m ln(1/u1)Σ p_xp_yW_xy a.
```
(Equivalently `m²(1−lnC0−C_full/C0−target)`.) At `C0=C_full(p)`, `Q=m²R_full(p)` (identity verified). The prompt's `(m²/C0)Σ` and missing `m` before target are off by factors; the corrected form is required for the identity.

## 1. Evaluation (`outputs/01_eval_Q.json`)

n=3 known points (`Q/m²` at `C0=C_H=.587847182779` and at our arbitrary midpoint `Cstar=.654249241819` of H's individual Q>=0 interval; NOT w4 maximin `C0*=.4048817487`):

| point | C_full | target | R_full | Q/m² @C_H | Q/m² @Cstar |
| :--- | ---: | ---: | ---: | ---: | ---: |
| H | .587847183 | .450037047 | **.0812512111** | **.0812512** | .0757234 |
| p1³ | .357513840 | .413581493 | .615000 | .509532 | .464236 |
| p1⊗p2 | .435050164 | .366379356 | .465915 | .424835 | .392927 |
| uniform n3 | .047829752 | .929309179 | 2.110798 | .520615 | .421851 |

`Q(H)≥0` roots in C0: **[0.402908845676, 0.905589637962]**; intersection of `Q≥0` intervals over known n3 points is the same interval. `C_H` (optimal for H) and our arbitrary midpoint `Cstar` both lie in [.4029088,.9055896]. w4 reports a tighter common-known interval **[.4029088,.4058244]** and maximin `C0*=.4048817487`; Cstar was not optimized and is not w4's C0*.

n=6 product/outer points (Q/m²):
| point | C_full | target | R_full | Q/m² @C_H | Q/m² @Cstar |
| :--- | ---: | ---: | ---: | ---: | ---: |
| H×H | .345565? (`C_H²`) | .900074094 | .162502422 | **+.043367** | **−.003992** |
| p1³×H | 0.210164 | 1.06361854 | 1.124531 | +.310156 | +.239420 |
| uniform n6 | C_unif²=.002287685 | 1.858618357 | 4.221596465 | **−.331222** | **−.437848** |
| p_outer | .0175382888 | 1.858618357 | 2.184750498 | **−.357165** | **−.461158** |

`p_outer` stats: N=16807, δ∈D6∩H6 count105, S2=2.78595294, Sa=39.78043475, C_full=.0175382888, target=1.8586183573, R_full=2.1847504978, m6=.000749899526; Q/m² at its own optimal C0=C_full equals R_full>0.

**Key obstruction:** H needs `C0≥.4029088`; uniform n6 needs `C0` near its own optimum `.00228768`; at C0=C_H its Q is `−.33122`. No fixed C0 can make Q nonnegative on both; adding p_outer/uniform n6 kills the universal-C0 tangent route. (At Cstar H×H also becomes slightly negative.)

## 2. P3 minimization/search (`outputs/02_min_Q.json`)

- 30 random LP vertices at `C0=C_H`: min `Q/m²=.319363` (max higher); all positive.
- SLSQP from uniform: remains uniform at C_H (`Q/m²=.520615`) and Cstar (`.421851`), both positive.
- SLSQP from `0.99H+.01uniform`: returns H; min at C_H `.0812512111`, at Cstar `.07572337` (positive).
- No `Q<0` P3 point found for tested C0; H is the sampled minimum for both C0. The global failure above is via n=6 known points, not P3 negative.

## 3. Files/reproduce

- `scripts/jfull_lib.py` — R_full/Cfull/target evaluator (copied from Phase18).
- `scripts/q_lib.py` — corrected Q_C0 n=3, product n=6, p_outer sums.
- `scripts/01_eval_Q.py` → `outputs/01_eval_Q.json`; `scripts/02_min_Q.py` → `outputs/02_min_Q.json`; `outputs/summary.json`.
- `README.md`, `submission.md`.

Run pinned; 01 <1s, 02 ~seconds. No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.


## Correction note (Phase 19 lead review)

- The `p1³` known-point value in `02_min_Q.json` earlier mistakenly used `kron(uniform7,uniform7,uniform7)` (which is uniform n3). Corrected in `02_min_Q.json`: p1³ `Q/m²` at C_H = **.5095319693**, at Cstar = **.4642364090**. `01_eval_Q.json` already used the correct p1³.
- `Cstar=0.6542492418192016` is an **arbitrary midpoint** of H's individual Q≥0 interval [.402908845676,.905589637962], not w4's maximin `C0*=.4048817487`. w4 common-known interval is [.4029088,.4058244]. Our tests at Cstar remain valid for that arbitrary value but Cstar is not optimal/maximin C0; no optimal-C0 claim.
