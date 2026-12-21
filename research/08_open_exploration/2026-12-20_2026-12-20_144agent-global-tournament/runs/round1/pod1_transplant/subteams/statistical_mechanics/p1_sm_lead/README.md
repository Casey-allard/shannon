# `p1_sm_lead` — Pod 1 `statistical_mechanics` Subteam Synthesis & Audit

**Verdict:** `killed` (`is_candidate: false`, `gate_passed: false`, **0 surviving candidates**).  
**Scope:** Synthesis and independent exact-arithmetic audit of `p1_sm_w1`, `p1_sm_w2`, and `p1_sm_w3` against Obstruction Map Buckets **1, 7, 19, 27, 28** (plus secondary links to Buckets **9** and **18**) and the 5 auto-rejected families.  
**Reproduce:**
```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/statistical_mechanics/p1_sm_lead/script.py
```
Completes in `0.0658s` with exit `0` and zero warnings, writing [output.json](output.json).

---

## 1. Subteam Roster, Verdicts & Gate Status

| Worker | Core Mechanism | Status | Candidate / Gate | Closest Buckets | Key Quantitative Kill |
|---|---|---|---|---|---|
| `p1_sm_w1` | Hard-core cluster expansions (`KP`/`Dob`/`FP`/Shearer), odd cumulants $U_{2m-1}$, Vieta $N/R_u$, $F_\lambda$, multivariate weights | `killed` | `false` / `false` | 28, 1, 7 | Pinning factor `> 1` at $\lambda_{\mathrm{FP}}$ (worse than $7^d$); $c_1\dots c_4$ identical on $C_5^d, C_7^d$ and $c_5 = -(53^d-51^d)/10$; $U_{39}$ floors at `5.9070 > 5.8689` ($C_7$) and `39.6946 > 39.5157` ($C_7^{\boxtimes 2}$); $R_u$ collapses `0.753020 -> 0.012766` (`N/R_u = 3838.30`); $F_\lambda$ breaks Gate 1 on $C_5^{\boxtimes 2}$ for all $\lambda > 57.911386$ (`F_lam(C7) = 3.473203 > vartheta`) |
| `p1_sm_w2` | Global all-$7^d$-coordinate Pirogov–Sinai / Peierls defect-energy around 3-coset Bohr ground states | `killed` | `false` / `false` | 19, 27, 18 | $N_0(d) = 5^d - 3^d$ zero-energy neutral flips (`34.72x` $|I_0|$ at $d=7$); Sanov $\delta_c(\vartheta) = 0.019251$ vs staged records `0.121604–0.295161` (`6.3x–15.3x` above, `V = 4.498–5.991`); `100%` $L_\infty \le 2$ contour percolation; pigeonhole `1-(3/vartheta)^d` rejected as tautology satisfied by $M_d^*$ |
| `p1_sm_w3` | Bethe, Möbius-inverted maximal-clique Kikuchi, TRW, GTZ, Shearer-clique, Bregman–Minc, Chertkov–Chernyak loop series, Ihara–Bass / Bethe–Hessian | `killed` | `false` / `false` | 1, 7, 9, 19, 28 | Bethe/TRW/GTZ/Kikuchi/Shearer-clique lock to `>= 3.5^d` (Bethe/TRW/GTZ fail Gate 1 on $C_7 \boxtimes \overline{C_7}$: `24.5 > 12.25`); Kikuchi underestimates $Z$ on $\overline{C_7}, C_7^{\boxtimes 2}, C_7 \boxtimes \overline{C_7}$, and $C_7^{\boxtimes 7}$ at $\lambda=100$ (`0.019407 < 0.020612`); Bregman–Minc `-> 7.0` (`6.9998` at $d=7$); Bethe–Hessian unstable for $d \ge 4$ ($\lambda_{\mathrm{inst}} \approx 157.7 \cdot 3^{-d}$) |

**Why `checks/verify_candidate.py` was not invoked:** Zero viable Species-1 or Species-2 candidates survived synthesis. Submitting any killed functional would fail Gate 1 or Gate 3, and submitting `p1_sm_w2`'s pigeonhole floor $1 - (3/\vartheta)^d$ (`0.3314..0.5057` at $d=4..7$) would abuse Species 1 with a tautology satisfied identically by the Lovász tensor-power pseudo-moment $M_d^* = \vartheta^d (X_1^*)^{\otimes d}$ and disordered-flat sets.

---

## 2. What Is Proved / Exactly Verified (Independently Recomputed in `script.py`)

- **Certified constants (100-digit `Decimal`, rational enclosures of width $\le 2\times 10^{-40}$):**
  - $\vartheta(C_7) = 3.31766720739409539273320829807238137146193102199667\dots$
  - $\vartheta(\overline{C_7}) = 2.10991626417474238284438974201282096213457772494182\dots$
  - $\sqrt{5} = 2.23606797749978969640917366873127623544061835961152\dots$
- **Exact 3-way polynomial match (`p1_sm_w1` == `p1_sm_w3` == `p1_sm_lead`):**
  All six independence polynomials `C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7` match identically. On `C7_sq`: `degree = 10`, `i_10 = 980`, `i_9 = 81095`, `Z(1) = 1,796,859`, `Z(-1) = 267`, Sturm-certified `10/10` negative real roots (`p1_sm_w1`), `min|r| = 0.07315032478883782` (`p1_sm_w3`: `0.07315032`), `R_u = 0.012766053927715078`, `kappa_1 = 82.75`.
- **Exact rational contraction-regime gap (`computer-assisted (exact arithmetic)`):**
  With $\rho_d = (\vartheta(C_7)/7)^d$ and $\lambda_{\min}(\rho_d) = \rho_d / (1 - \rho_d)$:
  - $\lambda_{\min}(\rho_d) > \lambda_{\mathrm{KP}}(d) = 1/(e \cdot 3^d)$ strictly for all $d = 1..7$ (ratio `7.347x` at $d=1$, `7.088x` at $d=2$, `8.745x` at $d=3$, `11.701x` at $d=4$, `16.184x` at $d=5$, `22.719x` at $d=6$, `32.109x` at $d=7$).
  - $\lambda_{\min}(\rho_d) > \lambda_u(3^d - 1) = (D-1)^{D-1}/(D-2)^D$ strictly for all $d \ge 3$ (ratio `0.591x` at $d=2$, **`1.031x` at $d=3$**, `1.515x` at $d=4$, `2.159x` at $d=5$, `3.060x` at $d=6$, `4.339x` at $d=7$).
- **Exact Mayer local-blindness & $c_5$ formula:**
  Closed walks of length $k = 1..4$ in $\{-1,0,1\}$ agree mod 5 and mod 7; at $k = 5$, $C_7$ has `51` vs $C_5$ has `53`. Exact rational log-series verifies $c_1\dots c_4$ identical at $d=1$ and $d=2$, and $c_5(C_5^{\boxtimes d}) - c_5(C_7^{\boxtimes d}) = -1/5$ ($d=1$) and $-104/5$ ($d=2$), matching `-(53^d - 51^d)/10`.
- **Exact `F_lam` Gate 1 crossover (`p1_sm_w1` confirmed):**
  `lam_max_gate1_C5_sq = 57.911386495782395` (`F_lam(C7) = 3.473202703140812`); `lam_F_C7_eq_vartheta = 453.26809016040164` (`7.827x` higher, where `C5_sq` excess `= +0.274376` and `C7_sq` excess `= +0.142785`); `lam_F_C5_eq_sqrt5 = 908.622715756842` (`F_lam(C7) = 3.285455`, `C5_sq` excess `= +0.346177`).
- **Exact neutral flips & Sanov thresholds (`p1_sm_w2` confirmed):**
  Exhaustive enumeration for $d=1..3$ confirms $N_0(d) = 5^d - 3^d$ on $C_7^{\boxtimes d}$ (`2, 16, 98`; `75,938` vs `2,187` = `34.722x` at $d=7$) and $4^d - 2^d$ on $C_5^{\boxtimes d}$ (`2, 12, 56`). Critical defect rates: `delta_c(vartheta) = 0.019251`, `delta_c(Theta_LB) = 0.015126`, `delta_c(3.5) = 0.032901`, `delta_c(sqrt(5)) = 0.021271`.
- **Exact Kikuchi `C7 x Cbar7` Möbius lattice & `d=7` invalidity (`p1_sm_w3` confirmed):**
  Intersection lattice of all 49 maximal $K_6$ cliques of $C_7 \boxtimes \overline{C_7}$ has nonzero Möbius weights `49` each of `(+1, K6)`, `(-1, K4)`, `(-1, K3)`, `(+1, K2)`. At $d=7, \lambda=100$, `kikuchi_d7_lam100_per_vertex = 0.019406882831765074 < 0.020611743777255234 = 3686 * ln(100) / 7^7`.
- **Exact non-Ramanujan Bethe–Hessian instability (`p1_sm_w3` confirmed):**
  For all $d \ge 4$, $\lambda_{\min}(A_{C_7^{\boxtimes d}}) < -2\sqrt{D-1}$ (`-22.65 < -17.78` at $d=4$ to `-585.61 < -93.49` at $d=7$), giving $q_{\mathrm{BH}} \cdot 3^d = 4.415 \to 3.759$ and $\lambda_{\mathrm{inst}} \cdot 3^d = 391.09 \to 161.46$ (asymptotically $\approx 3.7409 \cdot 3^{-d}$ and $\approx 157.7 \cdot 3^{-d}$).

## 3. Lead-Audit Corrections & Minor Notes on Worker Claims

1. **`p1_sm_w3` `local_isomorphism_radius` (corrected `3 -> 2`):** `p1_sm_w3` stated $C_7^{\boxtimes d}$ is locally isomorphic to $\mathbb{Z}^d_{\boxtimes}$ up to radius `3`. Direct check in `script.py` shows `B(0,2)` is isomorphic, whereas `B(0,3)` contains the wrapping edge `(-3, +3)` (violated by `(2Z+1) ∩ [-3,3]`). The minimum wrapping odd-cycle length **is** `7`, and all tested local functionals (edges, $2^d$-cliques, radius-2 balls) remain locked at `>= 3.5^d`, so the kill stands intact.
2. **`p1_sm_w3` `n_geodesic_wrapping_7cycles` (wording clarified):** `(D/2) * 7^{d-1}` (`28` at $d=2$) counts only *straight-line* geodesic wrapping 7-cycles — a strict lower bound on all induced wrapping 7-cycles (`5*(1,0)+(1,1)+(1,-1)` alone yields `30` additional distinct induced wrapping 7-cycles through `(0,0)` at $d=2$).
3. **Float64 rounding:** All three workers print float64 `vartheta(C7) = 3.317667207394096` (within `6e-16` of exact `3.3176672073940954`). No conclusion is affected.

## 4. Bucket Audit (Buckets 1, 7, 19, 27, 28 + Auto-Reject Check)

- **Bucket 1 (Volume / Nonnegative Packing) — `killed`:** `w1` multivariate clique-edge limits, `w1` odd cumulant floors (`> N/2`), and `w3` Bethe/TRW/GTZ/Kikuchi/Shearer-clique all lock at `>= 3.5^d`.
- **Bucket 7 (Entropic / Chain-Rule) — `killed`:** Variational free-energy relaxations and finite-order Mayer coefficients (`c_1..c_4` blind) cannot detect wrapping odd cycles of length `>= 7`.
- **Bucket 19 ($2^d$-Cube Hole-Counting) — broken structurally in `w2`, route `killed`:** `w2` moves to global all-$d$-coordinate Bohr defects (`delta`), avoiding `(2*vartheta/7)^d -> 0`, yet hits neutral flips, Sanov `delta_c = 0.019251`, and `100%` $L_\infty \le 2$ percolation; `w3`'s $2^d$-clique Kikuchi/Shearer-clique re-hits `3.5^d`.
- **Bucket 27 (Fixed-Level Terwilliger / Lasserre-$k$) — broken structurally in `w2`, no surviving bound:** `w2` uses global all-$7^d$-coordinate Bohr/FFT observables (zero fixed-level SDP), yet no non-tautological certified bound beats $(3/7)^d$ or rules out $M_d^*$.
- **Bucket 28 ($Z_{C_7^{\boxtimes 2}}$ Lee–Yang Zeros) — broken qualitatively in `w1`, route `killed`:** `w1` converts cluster expansions, Sturm negative-real roots, and high-fugacity zeros into rigorous *upper* bounds on $\alpha(G)$, but all fail quantitatively (`> vartheta(C7)` or Gate 1 failure).
- **Secondary links:** Bucket **9** (Ihara–Bass / non-Ramanujan Bethe–Hessian instability and contraction-regime breakdown above $\lambda_u$) and Bucket **18** (`w2` staged records `d=4..7` show `core = 0.1244–0.5926`, `b0 = 0.0175–0.0725`, and `98.55%–99.48%` non-DC Parseval outside `{0,3,4}^d`, with no inverse theorem ruling out flat-spectrum codes).
- **Auto-rejected families:** **0 / 5** violated (none submitted any fixed-level Lasserre/Terwilliger SDP, $\ell_2$/Hilbert PSD relaxation, Haemers rank, degree-2 RLT/Shor LP, or scalar 3-tensor functor).

## 5. Numerical-Only Content & Open Non-Perturbative Gap

Only the empirical staged-record diagnostics in `p1_sm_w2` (defect rates, contour percolation, dual-support shares, `core_over_bern_ratio`) and `p1_sm_w1` multivariate random sampling are numerical; all polynomial identities, Sturm certifications, rational threshold inequalities, Mayer `c_5` checks, neutral-flip counts, and Kikuchi Möbius weights are exact/verified.  
**Exact surviving candidates:** **none** (`[]`). Any future statistical-mechanics attack must operate **non-perturbatively** ($\lambda \ge \lambda_u(3^d - 1)$), suppress the $5^d - 3^d$ zero-energy neutral flips without collapsing to `3.5^d`, and either break $E$-vs-$\overline{E}$ symmetry (Target b) or certify a non-tautological all-$7^d$-coordinate obstruction ruling out flat-spectrum codes and $M_d^*$ (Target a / Bucket 18).
