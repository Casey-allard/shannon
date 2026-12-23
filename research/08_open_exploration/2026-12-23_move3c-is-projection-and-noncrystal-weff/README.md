# Move 3c — Optimal IS Projections (`I_10, I_33`), `P_2`/`P_3` Extremal Hunt, & Non-Crystal `f_p(k)` / `w_eff` / Asymmetry

**Date:** 2026-12-23 · **Status:** closed (verified independently, zero shared code)  
**Seam:** `S1` (all-$n$ `u_1`-face entropy on $\mathcal{P}_n = \Delta(\mathbb{Z}_7^n) \cap \ker(A_n)$)  
**Ground-truth corridor (unchanged):** `3.2588407547461085 <= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954`

## 1. Honest Prior-Art Citations
- Exhaustive $\mu^*(I_{33}) = \max_{p \in \mathcal{P}_3} p(I_{33})$ across all 1,016 `Aut(C_7^3)`-orbits (top orbit `103`) AND the annihilator $x_{\mathrm{ann}} = \frac{1}{49}\mathbf{1}_{\langle(1,2,3)\rangle^\perp}$ (`= n3_base`, $a_0\vartheta^3 = 0.74525068$) were **already proved/computed in Stage 33** (`STAGE33_REPORT.md`, `R33-1`).
- The rank ceiling $r \le \lfloor n/3 \rfloor$ for linear hitting subspaces in $\mathbb{F}_7^n$ via $(7) = (1+2u_1)^3$ (`(1+2u_1)^3 = 7(-1+2u_1+4u_1^2)`, unit norm `-1`) was **already proved in `Gen 4-5 Thm G13/G15` and `2026-12-19_p0-fejer-holder-and-dual-c7c-energy` Theorem 4 (`exp16`)**.
- **Novel here:** projecting `I_10`, `I_33` (orb 0 & top orb 103), and `n3_base` into the exact $S_n$-averaged `R_lin_avg`, `R_2_avg`, `R_phi_avg`, `w_eff`, `rho_avg`, and `k=0` asymmetry framework, certifying the $B_0$-bandlimited dual majorants $g(x) \ge \mathbf{1}_I(x)$, and noting that `n3_base` dominates `u1-renyi2-stability`'s reported `R_3` (`0.020408 > 0.015744`) and `min H` (`3.891820 < 4.329392`)!

## 2. Verified Outcomes ([`results_part1.json`](results_part1.json), [`results_part2.json`](results_part2.json))

| Distribution | `supp` | `mu*(I)` (gap) | `H` | `||p||_2^2` | **`w_eff`** | **`rho_avg`** | **`R_lin_avg`** | `R_2_avg` | `R_phi_avg` | `f_0/a` | `asym` | `k_3=1` err |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_sq_I5` | `5` | `1.000000` (`0`) | `1.60944` | `0.200000` | `0.0000` | `0.00000` | `+0.00000` | `+0.00000` | `+0.00000` | `0.0000` | `0.00000` | n/a |
| `P2_proj_I10` | `25` | `0.682427` (`4e-16`) | `2.92758` | `0.060467` | **`0.8301`** | **`1.09952`** | `+0.39325` | `+0.35759` | `+0.49946` | `1.3246` | `0.00989` | `3.1e-16` |
| `P2_max_norm/min_H/min_Rlin` | `21` | — | `2.84653` | `0.063173` | **`0.7869`** | **`1.05551`** | `+0.33932` | `+0.31147` | `+0.43169` | `1.3414` | `0.00973` | `2.2e-16` |
| `P3_proj_I33_orb0` | `125` | `0.645359` | `4.40634` | `0.014926` | **`0.7098`** | **`0.95613`** | `+0.56711` | `+0.51242` | `+0.73017` | `1.3471` | `0.00754` | `6.1e-16` |
| `P3_proj_I33_orb103` | `125` | `0.657635` (`1e-14`) | `4.36271` | `0.015520` | **`0.7034`** | **`0.95056`** | `+0.53689` | `+0.48386` | `+0.69169` | `1.3514` | `0.00773` | `6.1e-16` |
| **`P3_n3_base` (`max/min/min`)** | **`49`** | — | **`3.89182`** | **`0.020408`** | **`0.3333`** | **`0.53929`** | **`+0.12133`** | `+0.08125` | `+0.15249` | `1.6179` | `0.00000` | `0.0e+00` |

### Key Takeaways
1. **No non-crystal extreme point of `P_2` or `P_3` breaks `R_lin_avg`, `R_2_avg`, `R_phi_avg`, or even comes close to `rho_crit = 0.424775`:** on `P_2`, the single `21`-support extreme point (`p_2`) dominates all three (`rho_avg = 1.05551`, `2.48×` threshold); on `P_3`, `n3_base` (`x_ann`, `supp = 49`) dominates all three (`rho_avg = 0.53929`, `1.27×` threshold), beating the `I_33` projections (`0.951–0.956`) by huge margins.
2. **Correction note on `u1-renyi2-stability` (`2026-12-18`):** Its reported `P_3` Rényi-2 champion (`R_3 = 0.015744`, `H = 4.329392`, `supp = 125`) is superseded by `n3_base` (`1/49 = 0.020408`, `H = ln 49 = 3.891820`, `Delta_3 = 0.098012`), which matches Stage 33's `R33-1` annihilator `x_ann`.
3. **Asymmetry does not damage `f_0 / bar_alpha`:** `asym_gap_k0_mean <= 0.00989` on every `P_2/P_3` champion, keeping `f_0 / bar_alpha in [1.3246, 1.6179]` (`>> 1.2109` symmetric floor).
4. **Ramified-prime norm check verified:** `(1+2u_1)^3 - 7(-1+2u_1+4u_1^2) = 3.55e-15`, `N(-1+2u_1+4u_1^2) = -1.000000000000`.

## 3. Independent Verification
- [`checks/verify_move3c.py`](checks/verify_move3c.py) (zero shared code): **`OVERALL: PASS | failed=[]`** (`dual_majorant_I10`: `pres=4.44e-16, gap=4.44e-16`; `dual_majorant_I33_orb103`: `pres=1.54e-12, gap=1.09e-14`; brute 6-perm `P3_proj_I33_orb103`: `err=5.77e-15`; `P3_n3_base`: `err=1.55e-15`).

## 4. Next Direction
With linear hitting crystals (`n <= 24`, `w_eff = 0.333..0.352`, `rho_avg >= 0.508`), non-crystal coset mixtures, AND `I_10`/`I_33`-projected extreme points of `P_2, P_3` (`rho_avg >= 0.539`) all clearing `rho_crit = 0.424775` cleanly, the **sharpest next step for `S1`** is a **direct theoretical/analytic attempt** to lower-bound the $S_n$-averaged persistence width $w_{\mathrm{eff}}(p)$ on $\mathcal{P}_n$ (using the exact `k_3(\xi) = 1` Fourier identity + the Stage 33 `Lemma 34-Flat` flatness condition `||x||_inf <= e^{tau n} a_0(x)`), OR pivoting to Move 3b/3c of the Blueprint (`JSR` of row-dependent `d=700` substitution matrices / fresh `S3` non-PSD/non-rank Vrana functional).
