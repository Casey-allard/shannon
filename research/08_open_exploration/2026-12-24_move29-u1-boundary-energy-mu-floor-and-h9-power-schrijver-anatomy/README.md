# Move 29 — `u_1`-Face Boundary-Energy Decomposition & Asymmetric `min_mu/n`, and Multi-Power `H_9^2, H_9^3` Schrijver Active-Edge Anatomy

**Date:** 2026-12-24  
**Status:** Verified (**`30/30 PASS, 0 FAIL`**, independent zero-shared-code local verifier [`checks/verify_move29.py`](checks/verify_move29.py))  
**Compute:** `wick` CPU (32-thread AMD Ryzen 9 9950X, `CUDA_VISIBLE_DEVICES=""`, `/usr/bin/python3 -B -W error`, `uint8 Z/256Z` bitshift LUTs + $O(N\log N)$ FFT gradients + pure-FFT Dykstra PGA + `CLARABEL`/`SCS`); scratch cleaned (`WICK CLEAN`).

## Question
1. **Track 29A (`u_1`-Face `min_mu/n` All-$n$ Structure):** Can any unrestricted (asymmetric) law in $\mathcal{P}_2, \mathcal{P}_3, \mathcal{P}_4$ beat the `B_1..B_12` plateau `min_mu/n = 0.234113` (`= p_1`), and what explains its minimizer and Chernoff-tilt envelope?
2. **Track 29B (`H_9` Multi-Power Schrijver Anatomy):** Which exact active dual non-edges $F_2, F_3$ drive `vt'(H_9^2) = 10.947174` (`rt = 3.308651`) and `vt'(H_9^3) = 36.224320` (`rt = 3.308771`), and how do they compare against lifted edges of $(H_9^+)^{\boxtimes k}$?

## Track 29A — Results ([`move29a_u1_boundary_energy_and_min_mu_wick.py`](move29a_u1_boundary_energy_and_min_mu_wick.py))

### 1. Exact Boundary-Energy Identity (verified `<= 2.22e-16` on `C_5^2, C_7^1..4`)
On $\mathcal{P}_n = \Delta \cap \{\hat{p}|_{B_0 \setminus \{0\}} = 0\}$ for odd cycle $C_q^n$ ($m=(q-1)/2$):
$$\frac{\mu(p)}{n} = \frac{2\vartheta}{q}\big(u_1 - \Gamma(p)\big), \qquad \Gamma(p) := \frac{1}{n}\sum_{j=1}^n \left(\frac{\vartheta}{q}\right)^{n-1} \sum_{\xi_{-j}\in B_0^{(n-1)}} \lambda_{\xi_{-j}}\, |\hat{p}(\xi_{-j}, m)|^2.$$
Verified to `1.67e-16` (`C_5^2`), `1.94e-16` (`C_7^1`), `2.22e-16` (`C_7^2`), `1.11e-16` (`C_7^3`), `1.11e-16` (`C_7^4`).

### 2. Single-Mode Boundary LP Bounds (`max w_xi * |phat(xi)|^2`)
- `C_5^2`: max **`0.618034` (`= u_1`, `|phat| = 1.000000`)** at `[1, 2]`.
- `C_7^1`: max **`0.307979` (`= u_1^2`, `|phat| = 0.554958`)** at `[3]`.
- `C_7^2`: max **`0.384043` (`= 1.2470 * u_1^2`)** at **`[1, 3]`** (`|phat| = 0.692021 = 2 u_1 \cos(2\pi/7) = \lambda_1 - 1`, `w_xi = 0.801938`); `[0, 3]` = `0.307979`; `[2, 3]` = `0.229521`.
- `C_7^3`: max **`0.384043`** at `[0, 1, 3]`; `[0, 0, 3]` = `0.307979`; `[1, 1, 3]` = `0.307979`; `[1, 2, 3]` = `0.286208` (`|phat| = 1.000000`!); `[0, 2, 3]` = `0.229521`; `[2, 2, 3]` = `0.081915`.

### 3. Unrestricted Asymmetric `min_mu/n` (`p_2*` Beats `B_n`, Zero Entangled Gain Over `p_2*`-Tensor!)

| Graph | Starts | `min_mu/n` | `max_Gamma` | `F0` | `H_gap` | `supp` | `b0_err` | Shell Decomp of `Gamma` | Match |
|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| `C_5^2` (G1) | 69 | **`0.00000000`** | `0.61803399` | `1.000000` | `0.000000` | 5 | `8.3e-17` | `{0: 0, 1: 0.61803}` | exact G1 |
| `C_7^1` | 35 | `0.23411318` | `0.30797853` | `0.765887` | `0.328376` | 5 | `1.9e-15` | `{0: 0.30798}` | `p_1` |
| `C_7^2` | 264 | **`0.19403411`** | `0.35026027` | `0.695342` | `0.224005` | 21 | `3.4e-15` | `{0: 0.0137, 1: 0.33656}` | **`p_2*`** (96% shell 1!) |
| `C_7^3` | 161 | **`0.20739380`** | `0.33616636` | `0.532553` | `0.258795` | 105 | `3.3e-15` | `{0: 0.11179, 1: 0.22437, 2: 0}` | **`p_2* ⊗ p_1`** |
| `C_7^4` | 102 | **`0.19403411`** | `0.35026027` | `0.483500` | `0.224005` | 441 | `3.3e-15` | `{0: 0.0137, 1: 0.33656, 2: 0, 3: 0}` | **`p_2* ⊗ p_2*`** |

- Asymmetric laws strictly beat the `B_n` plateau (`0.23411318`) because shell-1 mode `[1, 3]` exceeds `u_1^2` by `1.2470x`, locking onto **`p_2*` (`0.19403411`, `supp = 21`)**! Zero entangled perturbations on `C_7^3` or `C_7^4` beat the exact `p_2*`-tensor law (`p_2*^{\otimes (n/2)}` even, `p_2*^{\otimes (n-1)/2} ⊗ p_1` odd).

### 4. Unrestricted Chernoff Tilt Envelope `max F_n(u_1 e^{-t}) (psi)` — Exact Phase Transition!
- `C_5^2`: `1.00000 (0.00000)` identically for all `t`.
- `C_7^1`: `t=0.2: 0.95756 (-0.04336)`, `0.5: 0.90788 (-0.09664)`, `1.0: 0.85201 (-0.16015)`, `2.0: 0.79757 (-0.22618)`, `inf: 0.76589 (-0.26672)`.
- `C_7^2`: `t=0.2: 0.93240 (-0.03500)`, `0.5: 0.86022 (-0.07528)`, `1.0: 0.78802 (-0.11911)`, `2.0: 0.72681 (-0.15954)`, `inf: 0.69534 (-0.18168)`.
- `C_7^3`: `t=0.2: 0.89283 (-0.03779)`, `0.5: 0.80209 (-0.07351)`, `1.0: 0.75793 (-0.09239)`, `2.0: 0.74588 (-0.09773)`, `inf: 0.74525 (-0.09801)`.
- **`C_7^4` (exact crossover `p_2* ⊗ p_2*` -> `H_3 ⊗ p_1`):**
  - `t=0.2: 0.86936 (-0.03500)` (`p_2* ⊗ p_2*`), `0.5: 0.73998 (-0.07528)` (`p_2* ⊗ p_2*`)
  - **`t=1.0: 0.64577 (-0.10933)` (`H_3 ⊗ p_1`)**, `2.0: 0.59489 (-0.12984)` (`H_3 ⊗ p_1`), `inf: 0.57078 (-0.14019)` (`H_3 ⊗ p_1`).

## Track 29B — Results ([`move29b_h9_power_schrijver_anatomy_wick.py`](move29b_h9_power_schrijver_anatomy_wick.py))

### 1. Multi-Power Active-Edge Theorem (`|vt(H^k + F_k) - vt'(H^k)| <= 3.0e-5`, `CLARABEL == SCS`)

| Power | Group | Orbs | `vt'(H^k)` (`CLARABEL`) | Root | `CL–SCS diff` | `|F_k|` orbs (pairs) | `|vt(H^k+F_k)-vt'|` |
|---|---|---:|---:|---:|---:|---:|---:|
| `H_8^2` | `B_2` | 217 | `10.90118589` | `3.30169440` | `1.6e-6` | **`0`** (`0`) | `3.3e-7` |
| `H_9^2` | `B_2` | 343 | `10.94717375` | `3.30865135` | `3.3e-7` | **`81`** (`1,204`) | `2.3e-7` |
| `P29_12^2` | `S_2` | 3,528 | `10.91615971` | `3.30396122` | `8.1e-7` | `1,390` (`5,514`) | `2.0e-6` |
| `H_12b^2` | `S_2` | 3,442 | `10.96319985` | `3.31107231` | `5.2e-7` | `2,286` (`9,100`) | `7.9e-7` |
| `H_12^2` | `S_2` | 3,612 | `10.96331580` | `3.31108982` | `5.0e-7` | `2,219` (`8,840`) | `1.6e-6` |
| `H_8^3` | `B_3` | 2,669 | `35.99241750` | `3.30169541` | `7.3e-4` | **`0`** (`0`) | `3.0e-5` |
| **`H_9^3`** | `B_3` | 5,408 | **`36.22431978`** | **`3.30877127`** | `1.1e-5` | `2,517` (`225,918`) | `1.4e-5` |

### 2. Exact Orbit Classification of `F_2, F_3` on `H_9^2, H_9^3` — Single-`F_1` Dominance!
- **`H_9^2`:** Single-`F_1` lifted orbits **`(0,F1)` (`5/5`, `dual=20.97`) + `(E,F1)` (`9/9`, `dual=37.99`)** carry **`97.9%`** of all dual mass (`58.95 / 60.21`), while **`(F1,F1)` is identically zero (`0/1`, `dual=0.0000`)**!
  - Adding `(0,F1)`, `(E,F1)`, or `(F1,F1)` **alone** keeps `vt = 10.979538` (`= vt(H_9)^2`).
  - Adding **`(0,F1) + (E,F1)`** drops `vt` straight to **`10.947492` (`rt = 3.308699`)** — only **`0.000318`** above `vt'(H_9^2) = 10.947174` (`full (H_9^+)^2 = 10.946295`).
  - **1-line non-embedding proof:** `vt(H_9^2 + F_2) = 10.947174 > 10.946295 = vt((P37_12)^2)`, so **`H_9^2 + F_2 </= (P37_12)^2`**!
- **`H_9^3`:** Single-`F_1` lifted orbits **`(0,0,F1)` (`15/15`, `dual=922.82`) + `(0,E,F1)` (`45/45`, `dual=3344.89`) + `(E,E,F1)` (`73/73`, `dual=3031.23`)** carry **`95.8%`** of all dual mass (`7,298.95 / 7,616.98`), while multi-`F_1` lifted orbits `(0,F1,F1)`, `(E,F1,F1)`, `(F1,F1,F1)` carry **`0.15` (`0.002%`)**!
  - Ablation: `lifted_with_0 = 36.381154 (3.313540)`, **`lifted_no_F1F1` (single-`F_1` only) = `36.227121` (`rt = 3.308857`, just `0.002801` above `vt'(H_9^3) = 36.224320`)**, `full_(H_9^+)^3 = 36.216037 (3.308519)`.
- **Takeaway:** At both `k=2` and `k=3`, the **single-`F_1` lifted edge set** $\{(u,w): \text{one coord} \in F_1,\text{ rest} \in E \cup \{0\}\}$ captures `96–98%` of Schrijver's dual weight and alone drives `vt` down to `3.308519 -> 3.308699 -> 3.308857` (while `(F_1, F_1)` vanishes!). Notice `vt(H_9^k + \text{single-}F_1)^{1/k}` climbs cleanly toward `vt(H_9) = 3.313539`, suggesting `vartheta'(H_9^k)^{1/k}` may creep above `3.308519` as `k` grows unless secondary `N`-edges hold it down!

## Artifacts
- Scripts: [`move29a_u1_boundary_energy_and_min_mu_wick.py`](move29a_u1_boundary_energy_and_min_mu_wick.py), [`move29b_h9_power_schrijver_anatomy_wick.py`](move29b_h9_power_schrijver_anatomy_wick.py)
- Outputs: [`move29a_u1_boundary_energy_and_min_mu_wick_out.json`](move29a_u1_boundary_energy_and_min_mu_wick_out.json), [`move29b_h9_power_schrijver_anatomy_wick_out.json`](move29b_h9_power_schrijver_anatomy_wick_out.json)
- Independent verifier: [`checks/verify_move29.py`](checks/verify_move29.py) (`30/30 PASS, 0 FAIL`)
