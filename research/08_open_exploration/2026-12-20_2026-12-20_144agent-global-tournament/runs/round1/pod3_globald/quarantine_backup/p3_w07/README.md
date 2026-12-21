# p3_w07 — Exact `u_1` Optimal Face `F_d = Δ ∩ ker(A_d)` and Entropy Defect `Δ_d` (`d = 1..7`)

## Summary

- **Agent / Pod:** `p3_w07` / `pod3_globald`
- **Status:** `proved (written proof)` (with clearly separated `numerical` and `killed` parts; **not** a candidate passing Species 1 or Species 2 over all of `F_d`, so `is_candidate: false`, `gate_passed: false`).
- **Closest closed buckets:** `9` (Fourier hypercontractivity), `20` (`ℓ_∞` & degree-2/Shor Booleanity), `21` (`g`-Parseval water-filling), `25` (RLT-2 + Shor/PSD), `27` (fixed-level Terwilliger/Lasserre-`k`, source of `(3/7)^d` decay).
- **Exact dimension note:** `ker(A_d)` has linear dimension `7^d - 5^d + 1` (`3, 25, 219, 1777, 13683, 102025, 745419` for `d = 1..7`), while `F_d = Δ(ℤ_7^d) ∩ ker(A_d)` has affine dimension `7^d - 5^d` (`2, 24, 218, 1776, 13682, 102024, 745418`).

## 1. Updated `Δ_d(F_d)` Primal Table (`d = 1..7`) — Refutes Old `WORKING_STATE` Floor

Using the linear hyperplane witness `p_H = (1/49) 1_{H_3}` (`H_3 = {x_1 + 2x_2 + 3x_3 ≡ 0 (mod 7)}`, originally found as a Rényi-2 witness in `2026-12-19_p0-fejer-holder-and-dual-c7c-energy`, Theorem 2) and its products, the true upper bounds on `Δ_d(F_d) = min_{p ∈ F_d} (H(p)/d - ln ϑ(C_7))` drop well below `WORKING_STATE`'s old `0.233979` (`d=3`) and `0.224005` (`d=4`) records:

| `d` | Witness in `F_d` | `H(p)` | `Δ_d = H/d - ln ϑ` | Old `WORKING_STATE` | `‖p‖_2^(2/d)` | Support | Status |
|---:|---|---:|---:|---:|---:|---:|---|
| 1 | `p_1` (heptagon vertex) | `1.527637784795` | `0.328375897215` | `0.328375897215` | `0.23085101` | 5 | proved (exact min on `F_1`) |
| 2 | `p_2` (`seed_p2_minH`) | `2.846534263141` | `0.224005243991` | `0.224005243991` | `0.25134271` | 21 | numerical |
| 3 | `p_H` (`H_3` uniform) | `3.891820298111` | **`0.098011545123`** | `0.233978741839` | `0.27327588` | 49 | proved (isolated extreme pt) |
| 4 | `p_H ⊗ p_1` / keyed-flat `p_f` | `5.419458082906` | **`0.155602633146`** | `0.224005243991` | `0.26198952` | 245 | proved (isolated extreme pt) |
| 5 | `p_H ⊗ p_2` | `6.738354561252` | **`0.148409024670`** | — | `0.26428183` | 1029 | numerical (`p_2` factor) |
| 6 | `p_H ⊗ p_H` | `7.783640596221` | **`0.098011545123`** | — | `0.27327588` | 2401 | proved (isolated extreme pt) |
| 7 | `p_H ⊗ p_H ⊗ p_1` | `9.311278381017` | **`0.130920738279`** | — | `0.26676831` | 12005 | proved (isolated extreme pt) |

- **New structural checks:**
  - All `48` nonzero cosets of `H_3^⊥` in `𝔽_7^3` intersect `B_0^3 \ {0}` (`free_nonzero_cosets = 0`), proving `p_H` is the **unique** distribution in `F_3` supported on `H_3`. By 1D DFT slicing, `p_H ⊗ p_1`, `p_H ⊗ p_H`, and `p_H ⊗ p_H ⊗ p_1` are likewise isolated extreme points of `F_4`, `F_6`, `F_7`.
  - Nonlinear **keyed-flat** family in `F_4`: `p_f(x_1, x_2, x_3, x_4) = p_1(x_4) p_H(x_1 - f(x_4), x_2, x_3) ∈ F_4` for every `f : ℤ_7 → ℤ_7` (verified numerically at `f(x_4) = x_4^2`, `max_forb = 2.88e-16`, `energy_err = 5.20e-18`, same `Δ_4 = 0.155602633146`).
  - Quick 5-start concave Frank–Wolfe sanity check on `F_3` found no vertex below `p_H` (best FW trial `4.503674` vs `p_H = 3.891820`).

## 2. What Was Proved (Written Proofs + Verified to `~1e-16`)

1. **All-`d` DNN/Shor Rényi-2 Dual Collapse (`killed`):** For every odd cycle `C_q` (`q = 5, 7, ...`) and every `d ≥ 1`, let `B` be the circulant optimal `TH(C_q)` matrix (`b_hat[0] = ϑ`, `b_hat[±(q-1)/2] = (q-ϑ)/2`, else `0`). Then `X = B / (qϑ)` satisfies `X ≽ 0`, `X ≥ 0`, `1^T X 1 = 1`, `X_uv = 0` on edges, `A_1 X = X A_1 = 0`, and `Tr(X) = ϑ^{-1}`. Hence `X^{⊗d}` certifies `R_d^{DNN}(C_q) = ϑ(C_q)^{-d}` and `Δ_d^{DNN} = 0` identically for **all** `d ≥ 1` (verified: `C_5` `min_X = 2.17e-18`, `A_1 X = 9.05e-18`; `C_7` `min_X = 4.53e-18`, `A_1 X = 8.90e-18`).
2. **All-`d` Affine Fenchel Lower Dual Collapse (`killed`):** `sup_λ min_x (A_f^T λ)_x = 0` for all `d ≥ 1` because every non-DC Fourier character has zero mean over `ℤ_7^d`.
3. **Exact Markov / Mutual-Information Identity:** With noise `Z ~ (1, u_1, 0, 0, 0, 0, u_1)^d / (1+2u_1)^d`, `K_d p = U_d` for every `p ∈ F_d`, giving `Δ_d(p) = H(X|Y)/d - 2 u_1 ln(1/u_1)/(1+2u_1)` (equivalently `D_KL(p ‖ U_d) = E_y[D_KL(q_y ‖ P_Z)]`). Verified to `≤ 5.0e-16` on `C_5^2` (`H(X|Y)/d = 0.266007355 = thresh`, `Δ_2 = 0`), `p_1`, `p_2`, and `p_H`.
4. **Eisenstein Corollary (flat-top & linear subspaces only):** By the `7^{⌈2d/3⌉} | M` ramification theorem (`2026-12-19_p0-fejer-holder`, Theorem 4), every flat-top `p = (1/M) 1_S ∈ F_d` obeys `Δ_d(p) ≥ (2/3)ln 7 - ln ϑ = 0.098011545123` for all `d ≥ 1` (no dilution!). Consequently, `α_lin(C̄_7^{⊠d}) = 7^{⌊d/3⌋}` **exactly** for all `d ≥ 1`, so `Θ_lin(C̄_7) = 7^{1/3}` and the tempting `(d=8, k=3)` linear subspace (`M = 7^5`) is impossible (`3·5 = 15 < 16`). On `C_5`, `e = 2` gives `5^{⌈d/2⌉} | M`, calibrating to `Δ_{2k} ≥ 0` (exact `0`).
5. **Exact `B_d`-Sym Tightness & Asymptotic Kill of 3-Equation Galois LP (rational `P_{0,Gal}` only):**
   - Over `P_{0,Gal}(C_7^{⊠d})` (which contains all rational `p ∈ F_d`, not irrational `p` such as `p_1`), the 3-equation Galois Rényi-2 LP gives `R_delta = 0.746648, 0.746648, 0.098012, 0.132464, 0.035579, 0.036724, 0.014653` at `d = 1..7` — beating `(3/7)^d` at `d = 4, 5, 6, 7` (`0.033736, 0.014458, 0.006196, 0.002656`).
   - Full `B_d`-symmetric `P_{0,Gal}(C_7^{⊠d})` `max p(0)` matches the 3-equation LP to `≤ 6.42e-17` at every `d = 1..5`.
   - **Asymptotic kill:** For odd `d`, the exact basis `(0, d-2, d)` stays primal- and dual-feasible (checked through `d = 23`), and `d · R_delta` decays geometrically at rate `u_1/|u_3| = cos(2π/7)/cos(π/7) = 0.69202147...` (so `R_delta = Θ((1/d) · 0.692021^d) → 0`: slower than `(3/7)^d = 0.428571^d`, yet still diluting to `0`).
   - `C_5` calibration (2-equation Galois LP): `R_delta = 0` identically at all even `d = 2, 4, 6, 8`.

## 3. What Was Killed / Open

- **Killed for all-`F_d` lower bounds:** max-atom conservation (`Δ_d ≥ 0`, tight at `p_1^{⊗d}`), DNN/Shor Rényi-2 dual (`Δ_d^{DNN} = 0` all `d`), affine Fenchel dual (`0` all `d`), Fejér–Hölder extra term (`0.0000%` drop on `p_H`, `0.6374% → 0.0623% → 0.0014%` on `p_1, p_2, p_H ⊗ p_1`), and 3-equation Galois LP asymptotics (`Θ((1/d) · 0.692021^d) → 0`, and invalid for irrational `p ∈ F_d`).
- **Staged record codes (read-only reference):** `d=4 (108)`, `d=5 (367)`, `d=6 (1109)`, `d=7 (3670, 3686)` all exist and have `Δ_code = 0` with energy excess `η_d = ln ϑ - (ln M)/d = 0.028729, 0.018190, 0.030726, 0.026698, 0.026077`.
- **Open:** Whether `inf_d min_{p ∈ F_d} Δ_d(p) > 0` (currently `0 ≤ inf ≤ 0.098011545123`), and whether an all-`F_d`, all-`d` entropy lower bound exists beyond degree-2/DNN and pure Galois moments.

## Reproduction

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

Runs in `2.69s` on CPU with `numpy` and `scipy` only.
