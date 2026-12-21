# Phase 6 / Pod S / worker `c7-s-w1` — rigorous rational/interval certificate for `rho_2(Q_H) < 4.0987803`

**Write scope:** only this directory (`runs/phase6/pod_s_spectral/w1_rho2_interval_cert/`).
Rules unchanged: pinned compute command; no git/installs/`__pycache__`/protected or
other-pod writes; prior outputs read-only.

## Bottom line

**RIGOROUS CERTIFICATE ACHIEVED.** Using exact rational LDL^T positive definiteness
and exact rational interval enclosures of the real-cyclotomic trig coefficients:
```
rho_2(Q_H) <= U = 6750619937254401339278936914885698946979039
                 / 1661534994731144841129758825350430720000000
             = 4.062881587604917...  <  4.0987803.
```
For any H3 constant `C`:
```
alpha(Q_H^2) >= 21  (21-point independent set, 0 conflicts)
rho_2(Q_H^2) >= alpha(Q_H^2) >= 21
H3 with C=5/4  =>  rho_2(Q_H^2) <= (5/4) rho_2(Q_H)^2 <= (5/4) U^2
             = 20.6337584936238... < 21     CONTRADICTION.
```
Hence **H3 with any `C <= 5/4` is rigorously FALSE**, and any valid H3 constant
satisfies the rigorous lower bound
```
C >= 21/U^2 = 1.272187033114287... > 5/4 = 1.25.
```
(H3 with some larger finite `C` remains open; if numerically `rho_2(Q)=4`, the
sharper lower `C>=21/16=1.3125` holds, and the Phase-5 numerical lower
`C>=1.3082` used the numerical `rho_2(Q)<=4.00657`; the present result is fully
rigorous albeit weaker.)

**What makes it rigorous:**
1. Numerical CLARABEL dual blocks from Phase 4 are rounded to integer matrices
   `Zint_b` at denominator `D=100000`, symmetrized, plus `eps=10/D` on the
   diagonal. Each of the 25 blocks is proved strictly positive definite over Q
   by exact `Fraction` LDL^T with all pivots > 0 (min pivot float ~10.16 in the
   scaled integer matrix). Every block is stored in `outputs/certificate.json`.
2. `cos(2πk/7)` for k=1,2,3 are enclosed by exact rational intervals via 120
   bisection steps on the roots of `8c^3+4c^2-4c-1=0` (width `7.5e-39`);
   `sin(2πk/7)` are enclosed by rational bisection for `sqrt(1-cos^2)`. No
   floating point is used in the proof path; intervals are stored as exact
   fractions.
3. The Fourier block coefficients are rebuilt symbolically as integer
   combinations of the 7-element basis `{1,cos1,cos2,cos3,sin1,sin2,sin3}`;
   the exact rational weights `Wc` (constant) and `Wv` (55 variables) are stored.
   Interval evaluation gives `D(Z) in [D_lo,D_hi]` and residuals
   `r_v=c_v+Σ_b tr(Z_b C_{b,v}) in [r_lo,r_hi]`, with `v` the 55 orbit-moment
   variables and `c_v=49` for the singleton orbit.
4. Weak duality with `|x_v|<=1` (valid because `0<=mu_U<=1` for all independent
   `|U|<=4` by PSD moment Cauchy-Schwarz): for every primal feasible `x`,
   `c·x <= D(Z)+Σ_v |x_v||r_v| <= D_hi + Σ_v max(|r_lo|,|r_hi|) = U = 4.06288...`
   (exact rational stored in `certificate.json`). `D_lo=D_hi=40001/10000`
   (the constant block is rational); residual interval widths are ~1e-40.

`scripts/03_verify_certificate.py` independently re-reads
`outputs/certificate.json`, recomputes exact LDL positivity, verifies the trig
root/sine enclosures, recomputes `U` from stored weights/intervals, and checks
`U<40987803/10000000`, `(5/4)U^2<21`, `21/U^2>5/4`: `outputs/03_verify_certificate.json`
has `"ALL_PASS": true`.

**No finite-only C7 claim.** This is a rigorous finite-level bound on `rho_2(Q_H)`
and a rigorous refutation of `H3` with `C<=5/4`; `H3` for larger `C`, and all
`Theta(C7)` questions, remain open.

## Ledger

| id | item | status | evidence |
| :--- | :--- | :--- | :--- |
| C1 | Round dual blocks, exact rational LDL PD | **verified exact** (Fractions, all 25 blocks) | `outputs/certificate.json`, `03_verify_certificate.json` |
| C2 | Rational trig interval enclosures | **verified exact** (root sign change + sqrt bounds) | `certificate.json`, `03_verify_certificate.json` |
| C3 | Rigorous bound `rho_2(Q)<=U=4.0628815876<4.0987803` | **PROVED (computer-assisted exact rational/interval)** | `certificate.json`, `02_corollary.json` |
| C4 | `H3` with `C<=5/4` | **RIGOROUSLY FALSE** | exact contradiction above |
| C5 | Rigorous lower bound `C>=21/U^2=1.272187>5/4` | **PROVED** | `02_corollary.json` |

## Files

| file | purpose |
| :--- | :--- |
| `scripts/01_extract_dual.py` | rerun CLARABEL Fourier-block SDP, save numerical dual blocks (starting point only) |
| `scripts/02_certify.py` | exact rational rounding, rational LDL^T, rational trig intervals, symbolic block weights, rigorous U and exact corollary |
| `scripts/03_verify_certificate.py` | independent re-reader/verifier of `certificate.json` |
| `scripts/04_make_summary.py` | aggregate `outputs/summary.json` |
| `outputs/dual_blocks.json` | numerical dual blocks from CLARABEL (not part of proof after rounding) |
| `outputs/certificate.json` | **self-contained exact/integer certificate**: Zint blocks, LDL pivots, trig rational intervals, weights, exact U, corollary |
| `outputs/02_corollary.json`, `03_verify_certificate.json`, `summary.json` | exact values and verification summary |

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase6/pod_s_spectral/w1_rho2_interval_cert/scripts
for s in 01_extract_dual.py 02_certify.py 03_verify_certificate.py 04_make_summary.py; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$s" || exit 1
done
```
`01` ~15 s (CLARABEL); `02` exact LDL/trig ~ seconds; `03` exact re-verification ~ seconds.
