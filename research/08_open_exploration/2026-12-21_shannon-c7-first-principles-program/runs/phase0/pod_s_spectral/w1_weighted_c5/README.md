# w1_weighted_c5 — weighted-C5 / type-adaptive route (worker `c7-s-w1`, Pod S)

**Write scope:** this directory only. No git commands, no package installs, no compiled
binaries, no `__pycache__`. All prior campaigns read-only.

## Status (one screen)

- **Weighted constants re-verified** with the required compute command (`CLARABEL` + `SCS`,
  exact rational PD certificates, exact/MILP independence numbers):
  - `q=(359,19,8,8,348)`, `|q|=742` (not 725).
  - `theta_w(q)=367.588557738870` (CLARABEL), `SCS=367.588635212584`, 5th root
    `3.258910224771882`; exact rational bracket here
    `[367.588533658, 367.589300160]` (Step-19 bracket `[367.588537328, 367.589300180]`).
  - `alpha_w(P*^m)=367, 134753, 49475407` for `m=1,2,3` (m=3 MILP optimal, gap 0;
    witness rechecked in exact integers). Rate shares over `theta_w`: `0.998399, 0.998636,
    0.998699`; C23 needs `0.9998934198`.
  - `lambda(C5,U)=log sqrt5=0.804718956217` (exact); `lambda(C5,P2)=0.759995955286`
    (`P2=(2,1,1,1,2)/7`); `lambda(C5,p*)=0.1417522467` primal theta-body SDP /
    `0.1417522472` dual-at-`q` / `0.1417522586` via `log theta_w(q)-sum p_SDP log q`
    (record `0.141752247105`; all agree to ~1e-8).
  - The theta-optimal type is `p*=(0.7009033385,0.0131837240,0.0102275579,0.0084503708,
    0.2672350087)`, the gradient of `log theta_w(w)` at `w=q`. It is **not** `q/742`
    (`q/742=(0.483827,0.025606,0.010782,0.010782,0.469003)`).
- **Reduction audit — the recorded S1/Bridge-A claim is not established.**
  - The proved Step-19 letter inequality is `Theta(C7)^5 >= Theta_w(H6)` (a LOWER bound on
    `Theta(C7)`), and Thm D2 is `Theta_w(P*) <= Theta_w(H6) <= 322 + Theta_w(Q)` (an upper
    bound on the weighted-pentagon objects). Neither bounds `Theta(C7)` above.
  - `STEP21_SYNTHESIS.md:89-93` writes `Theta(C7) <= Theta_w(H6) <= ...` — inverted
    direction and missing fifth power. A strict fixed-type gap gives a weighted-pentagon
    strict gap `Theta_w(C5[q])<theta_w(C5[q])` and a spectral point separating `C5[q]`
    from `theta`, but **not** `Theta(C7)<theta(C7)`.
  - Stronger structural obstruction (W32.3): any spectral point `f` with `f<=theta`
    pointwise must satisfy `f(C7)=theta(C7)` (because
    `f(C7bar)<=theta(C7bar)=7/theta(C7)` and `f(C7)f(C7bar)>=7`). All θ-strengthenings and
    the pinned functional below are of this type.
- **One new functional invented:** `F_pin(G,P)=min(F_theta(G,P), F_{H_f^{F2}}(G,P))`
  (theta-pinned fractional-Haemers refinement), `f_pin(G)=max_P exp(F_pin(G,P))`.
  - Proved: `alpha(G^n[T_P^n]) <= exp(n F_pin(G,P)+o(n))`; exact uniform-C5 pin
    `F_pin(C5,U)=log sqrt5`, `f_pin(C5)=sqrt5`; concavity; type-respecting monotonicity;
    `f_pin(G27)<=7<9=theta(G27)`.
  - Missing: (i) the evaluation lemma
    `exists P: F_{H_f^{F2}}(C5,P)<lambda(C5,P)` (candidate `p*`), and (ii) tensor
    subadditivity (Vrana (P2)) for `F_pin` (min does not inherit it), equivalently
    `f_pin` is not known to be a spectral point. Status: **LIVE for the weighted-C5
    fixed-type gap; EXCLUDED by W32.3 as a θ-dominated spectral-point route to
    `Theta(C7)<theta`**.
- **W-01 correction:** `H_f^F` **is** a spectral point (Vrana 1903.01857:66-67); the
  W-01 "uniform calibration fails" argument compared the unrefined `H_f(C5)=5/2` with
  `sqrt5`, not the uniform-type refinement `F_{H_f}(C5,U)`. The n=2 finite-level negative
  screen stands, but the logical kill of the asymptotic refinement is not valid. Also the
  W-01 orthogonality prose (nonadjacent-orthogonal) computes `lambda(C5,sigma_*P)`, not
  the reported numbers; the reported numbers match the standard theta body (edges zero).
- **Calibration:** C5 uniform exact; G27 `alpha=6`, `theta=9`, `theta'=9`, Haemers
  `rank(I-A)=7`; W32.3 window tabulated; finite-level exact tests: `alpha(C5^m)=2,5,10`
  (m=1..3), `theta(H_n(P))=alpha(H_n(P))` on all 120 exact types n=2,3,4, and
  `alpha(H_6(P))=45` for type `(2,1,1,1,1)/6` (Track-W θ=45.00031).

Full math is in [`submission.md`](submission.md). Machine-readable results are in
`outputs/summary.json` and `outputs/01..06_*.json`.

## Ledger

| id | object | status | evidence |
| :--- | :--- | :--- | :--- |
| R1 | S1 reduction `C(C5,p*)<lambda => Theta(C7)<theta` | **not established / direction error** | `submission.md` §2; Step19 L56 vs Step21 L91 |
| R2 | fixed-type gap ⇒ weighted-pentagon strict gap | **proved** (compactness, unique maximizer caveat) | `submission.md` §2.3; Vrana Prop 3.10 |
| C1 | `lambda` at U,P2,p* and dual certificates | **verified** | `outputs/01_lambda_c5.json`, `04_lambda_dual_cert.json` |
| C2 | `theta_w(q)=367.5885577...`, rational bracket | **verified** | `outputs/02_weighted_theta.json` |
| C3 | `alpha_w=367,134753,49475407` | **verified exact / MILP optimal** | `outputs/03_exact_weighted_alpha.json` |
| F1 | `F_pin` theta-pinned fractional-Haemers | **LIVE** for weighted-C5 fixed-type gap; **EXCLUDED** as θ-dominated C7 point by W32.3 | `submission.md` §4; `outputs/05_calibration.json` |
| F2 | Schrijver `theta'` type-adaptive rate | **killed on tested symmetric/type graphs** (`theta'=theta` on C5,C5bar,C7,C7bar,G27 and all n≤4 exact types; no separation) | `outputs/05_calibration.json`, `06_type_class_calibration.json` |
| F3 | Lasserre level-2 type rate | **killed as strict-C7 route by W32.3** (θ-dominated); finite lab `L2(C5)=2`, `L2(C7)=3`; type-class L2 screen not run; no all-n/submultiplicative law | `scripts/explore_lasserre2.py`, `submission.md` §4.5 |
| K1 | n=2,3,4 exact type-class finite-level screen | **no finite deficit for any `R<=theta`**: `theta(H_n(P))=alpha(H_n(P))` on all 120 exact types (max gap 7e-11); W-01/H22 n=2,3 also `H_f=alpha`; finite `theta` vs `e^{n lambda}` deficits are expected convergence (Track W), not asymptotic gaps | `outputs/06_type_class_calibration.json`; `2026-12-18_trackw-smalltype-lp/README.md` §0 |
| K2 | n=6 special type `(2,1,1,1,1)/6` | **theta-tight lab**: exact `alpha=45` (HiGHS, gap 0); Track-W θ=45.00031; no finite relaxation drop possible | `outputs/06_type_class_calibration.json` |
| A1 | W-01 kill of asymptotic fractional-Haemers refinement | **not valid** (unrefined vs refined value; `H_f` is spectral) | `submission.md` §4.5; Vrana L66-67 |

## Files

| file | purpose |
| :--- | :--- |
| `scripts/01_lambda_c5.py` | λ(C5,P) via theta-body SDP, both convention zero-patterns, CLARABEL+SCS |
| `scripts/02_weighted_theta.py` | weighted theta SDP, p*, exact rational PD certificates |
| `scripts/03_exact_weighted_alpha.py` | exact weighted α m=1,2,3 (exhaustive / MILP optimal, witness check) |
| `scripts/04_lambda_dual_cert.py` | dual Legendre certificates, σ-convention check, splitting identity |
| `scripts/05_calibration.py` | C5, G27, θ' checks, W32.3 window + exclusion, finite weighted α, finite C5 α |
| `scripts/06_type_class_calibration.py` | exact type classes n=2,3,4 (θ vs α), n=6 type `(2,1,1,1,1)` α=45 |
| `scripts/07_make_summary.py` | aggregate `outputs/summary.json` |
| `scripts/explore_theta_prime.py`, `scripts/explore_lasserre2.py` | exploratory lab scripts (θ' vs θ; level-2 Lasserre) |
| `outputs/*.json` | all machine-readable results |

## Reproduce

From this directory:

```bash
cd scripts
for s in 01_lambda_c5.py 02_weighted_theta.py 03_exact_weighted_alpha.py \
         04_lambda_dual_cert.py 05_calibration.py 06_type_class_calibration.py \
         07_make_summary.py; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$s" || exit 1
done
```

(`06_type_class_calibration.py` includes the ~19 s HiGHS MILP for the n=6 type; the
360×360 θ SDP there is taken from Track W's SCS value rather than recomputed.)
