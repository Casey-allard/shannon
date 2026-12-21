# c7-e-w1 — Phase 22: collision moments, Taylor truncations, wider `R_J` search

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 22 (`task-134`) |
| Target | Exact collision moments `E C_i,E C_i²,Var,Cov,E[(1−C_i)^k]`; moment/Taylor lower truncations; wider search `R_J<0` or below H over P1/P2/P3/P4–6 |
| Status | **No negative `R_J` and no point below H `.0812512111` found.** Moments/covariances computed on 15 candidates. At H the linear term fails (`T1=−.037884`) and the quadratic term is essential (`T2=+.047051`); at S62/S65/p*/p2 and all other candidates `T1^mean` is already positive. Variance/covariance moments improve `R2` truncations, not `R_J` directly (mean-only series). Wider search (17 n2 starts; 1200 P3 mixtures +200 kernel directions) stays at p2/H minima; products positive |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; no unconditional Theta claim |

Prior reports: [README_phase20.md](README_phase20.md),
[README_phase19.md](README_phase19.md), [README_phase18.md](README_phase18.md).
Natural logs. `C_i=Σq_i²`, `R_J=Σ−ln(E C_i)−target`,
`target=nΛln(1/s)`, `Var(C_i)=E C_i²−(E C_i)²`,
`Cov(C_i,C_j)=E C_iC_j−E C_i E C_j`.
For `x∈[1/3,1]`, `−ln x=Σ_{k≥1}(1−x)^k/k`; two distinct truncations:
```
T_K^mean=Σ_i Σ_{k=1}^K (1−E C_i)^k/k − target   <= R_J,
T_K^mom =Σ_i Σ_{k=1}^K E[(1−C_i)^k]/k − target  <= R2 (and <=E[-lnC] sum-target),
```
since `−ln(E C_i)≤E[−ln C_i]`. Variance/covariance appear only in `T_K^mom`
(or in `E[(1−C_i)²]`), **not** in `T_K^mean`; at H `Var=0` so both coincide.

---

## 0. Outcome in one screen

1. **Exact moments computed** by full prefix-tree leaf enumeration
   (`scripts/collision_moments.py`), verified `R_J` against fast evaluator and
   Phase-17 values. Weighted leaf sums=1, tensor products reproduce moments.
2. **H is special:** `EC=[.587847,1,1]`, `Var=[0,0,0]`, all covariances0.
   `T_1^mean=T_1^mom=−.037884<0`; adding the quadratic term
   `½Σ(1−EC_i)²=½(.412153)²=.084935` gives `T_2=+.047051>0`; higher terms
   converge to `R_J=.0812512111`. **The quadratic term carries positivity at H**;
   since Var=0 this is the mean-curvature term `(1−EC)²/2`, not variance.
3. **At S62,S65,p*,p2,S20 and all other candidates the linear term alone is
   positive** (`T1^mean`): S62 `.168173`, S65 `.183900`, p* `.219403`,
   p2 `.181092`, S20 `.163242`, p1 `.152402`, Hdef `.004528`. Variance moments
   are nonzero (e.g. S62 Var `[.0324,.0354,.0235]`, p* `[.0415,.0324,.0305]`)
   and significantly increase the `R2`-type truncation
   (`T2^mom`: S62 `.250644` vs `T2^mean .20498`; p* `.301609` vs `.24940`),
   but `R_J` itself uses only means: its Taylor series is `T_K^mean`.
4. **Covariances nonzero at non-product points:** p2 Cov12 `−.011760`;
   S62 off-diagonal `(−.00569,−.00881,+.00050)`;
   S65 `(−.00917,−.00406,+.00202)`; p* `(+.00975,+.00127,+.00790)`.
   p1^m,p1⊗p2 products have zero cross-block covariance; H/uniform all zero.
   Covariances enter `T2^mom` only through `E C_iC_j` for higher terms if used,
   and do not affect `R_J` at all.
5. **Wider optimization:** Phase-18 SLSQP gave n1 p1 `.2049999034`, n2 p2
   `.2346965315`, n3 sampling H `.0812512111`. Phase-22 rerun with 17 n2 starts
   and 1200 random P3 convex mixtures +200 kernel directions ×5 step sizes
   from H: **min R_J still H `.0812512111`; n2 min p2 `.2346965315`; no
   negative and no below-H point.** Products n4–6 all positive:
   p1⁴ `.81999961`, p2² `.46939306`, S20² `.38677742`, p1²⊗p2 `.64469634`,
   H×H `.16250242`, H³ `.24375363`, p1⁵ `1.02499952`, p1⁶ `1.22999942`,
   p2³ `.70408959`, p1²⊗p2² `.87939287`, H⊗p1 `.28625111`, H⊗p2 `.31594774`.
   Minimum per n is H/H^m `.02708374`.
6. **No uniform proof.** Taylor truncation alone at known points needs only
   K=1 for all except H (K=2 at H); but proving `T1^mean>0` (or `T2`) requires
   lower bounds on `E C_i` relative to energy shares that are not available
   uniformly. H shows a purely mean-linear argument fails; a proof must handle
   the near-deterministic/H regime via quadratic/higher terms or structural
   constraints. `R_J` mean-only truncation is finite and converges (C_i≥1/3,
   y=1−C≤2/3); no counterexample.

---

## 1. Moments and truncation table

Artifacts: `outputs/collision_moments.json`, `scripts/collision_moments.py`.
`T_K^mean` lower-bounds R_J; `T_K^mom` lower-bounds R2. `R_J` shown for
reference; `T1^mom=T1^mean` always.

| candidate | n | `[E C_i]` | `[Var(C_i)]` | off-diag Cov | `T1^mean` | `T2^mean` | **R_J** | `T2^mom` |
|---|---:|---|---|---|---:|---:|---:|---:|
| **H u1** | 3 | [.587847,1,1] | [0,0,0] | 0 | **−.037884** | **+.047051** | .081251 | +.047051 |
| H s=.6 | 3 | [.533161,1,1] | [0,0,0] | 0 | +.004528 | +.113497 | .166621 | +.113497 |
| uniform n3 | 3 | [.362994]×3 | [0]×3 | 0 | +.981709 | +1.590374 | 2.110798 | +1.590374 |
| p1 | 1 | [.709737] | [.051377] | — | +.152402 | +.194530 | .2049999 | +.220217 |
| p1² | 2 | [.709737]×2 | [.051377]×2 | 0 | +.304804 | +.389060 | .4099998 | +.440434 |
| p1³ | 3 | [.709737]×3 | [.051377]×3 | 0 | +.457207 | +.583590 | .6149997 | +.660651 |
| p1⁴ | 4 | [.709737]×4 | [.051377]×4 | 0 | +.609609 | +.778110 | .8199996 | +.880867 |
| p2 | 2 | [.739722,.850667] | [.042144,.036924] | −.011760 | +.181092 | +.226110 | .2346965 | +.265648 |
| S20 n2 | 2 | [.803039,.880569] | [.044401,.031824] | −.007290 | +.163242 | +.189770 | .1933887 | +.227883 |
| S20² | 4 | [.803039,.880569]×2 | [.044401,.031824]×2 | block-diag | +.326483 | +.379540 | .3867774 | +.455765 |
| p2² | 4 | [.739722,.850667]×2 | [.042144,.036924]×2 | block-diag | +.362184 | +.452230 | .4693931 | +.531297 |
| p1⊗p2 | 3 | [.709737,.739722,.850667] | [.051377,.042144,.036924] | only 2–3: −.011760 | +.333494 | +.420640 | .4396964 | +.485865 |
| **S62** | 3 | [.770136,.874110,.929762] | [.032358,.035445,.023520] | (−.00569,−.00881,+.00050) | +.168173 | +.204980 | .2107446 | +.250644 |
| **S65** | 3 | [.759284,.856054,.932274] | [.032297,.041373,.022135] | (−.00917,−.00406,+.00202) | +.183900 | +.225530 | .2324417 | +.273428 |
| **p*** | 3 | [.831871,.859100,.890986] | [.041501,.032433,.030474] | (+.00975,+.00127,+.00790) | +.219403 | +.249400 | .2527339 | +.301609 |

`T_K^mean` and `T_K^mom` for K=3,4,... increase monotonically toward R_J/R2
(full 8 terms in JSON). Minimum K making `T_K^mean>0`: **H requires K=2**; all
other candidates already positive at K=1. `T_K^mom` also requires K=2 at H;
everywhere else K=1 positive.

Moment matrices: full `E C_i²`, `Var`, `Cov`, correlations and `E[(1−C_i)^k]`
(k=1..8) are in `collision_moments.json`. Note covariance terms do not affect
`R_J` (which depends only on means); they affect R2/Taylor-moment bounds.

---

## 2. Wider search and minima

Artifacts: `outputs/wider_rj_search.json`, `scripts/wider_rj_search.py`;
Phase-18 `outputs/optimize_rj.json`, `scripts/optimize_rj.py`.

- **n=1 P1:** SLSQP multistart min p1 `R_J=.2049999034` (Phase-18).
- **n=2 P2:** Phase-18 13 starts and Phase-22 17 starts (with strict
  feasibility `p_raw≥−1e-9`; no clipping of infeasible points) both give
  **p2 `R_J=.2346965315`** as minimum; no below-H.
- **n=3 P3:** 1200 random convex mixtures of `{H,p1³,p1⊗p2,uniform,H2}` and
  200 random kernel directions from H at fractions .05,.25,.5,.9,.99:
  **minimum remains H `.0812512111`**; no below-H/negative.
- **Products n=4–6:** values positive as listed; H×H `.16250242`; minimum per
  n H/H^m `.02708374`; no below-H per-coordinate point.
- **s=.6 candidates:** S62 `.21074461`, S65 `.23244166`, p* `.25273391`,
  S20 `.19338871`, Hdef `.16662106`; all >H.
- No negative R_J found anywhere.

---

## 3. Analytic status / missing lemma

**Proved/algebra:**
- `T_K^mean≤R_J`, `T_K^mom≤R2` by termwise positive series;
  `T1^mean=Σ(1−EC_i)−target`;
  `T2^mean=Σ[(1−EC_i)+½(1−EC_i)²]−target` (mean only);
  `T2^mom=Σ[(1−EC_i)+½(Var_i+(1−EC_i)²)]−target` (mean+variance).
- At H `Var=Cov=0`, `T1<0`, `T2>0`, so the quadratic mean term is essential;
  all other tested candidates already have `T1>0`.
- Covariances/cov matrices computed; nonzero at non-product points, zero at
  H/uniform/product-cross-block; not used in R_J.

**Missing uniform lemma:** prove `R_J≥c n>0` (or R2/Rphi/R_full) for all window
global minimizers. A proof needs a uniform lower bound on `E C_i` relative to
energy shares, or a structural inequality forcing the quadratic/higher terms
in the near-H regime; moments alone at known points do not imply it. H is
tightest known `.0812512111`; no negative/below-H point found; no
unconditional Theta claim; EOH out of scope.

---

## 4. Reproduction

From `runs/phase22/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-22 scripts:
- `collision_moments.py` -> `outputs/collision_moments.json`
- `wider_rj_search.py` -> `outputs/wider_rj_search.json`
Copied Phase-0..20 scripts/outputs remain; no pycache/network/installs/git;
writes only this member directory.

---

## 5. Handoff to lead

- Exact moments/covariances/Taylor truncations computed on 15 candidates;
  H: T1 mean/mom=−.037884, T2=+.047051 (quadratic essential; Var0); all other
  candidates T1>0 (S62 .168173, p* .219403, p2 .181092, S20 .163242).
  Variance adds to R2-type T2mom (e.g. S62 .20498→.25064) but R_J uses only
  means. Covariances nonzero at p2/S62/S65/p*, zero at H/uniform/product blocks.
- Wider search: no R_J<0 or below-H; n2 min p2 .23469653; n3 H .08125121;
  n1 p1 .205; products positive; H still sampled min.
- Missing uniform proof of R_J (and R2/Rfull) positivity; no counterexample;
  no unconditional Theta claim.
