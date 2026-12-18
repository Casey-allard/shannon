# Cycle 14 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Context, Mandatory Controls, & Closed Cycle 13 Branches

Cycle 13 (`4/4` APPROVED, [`cycle13_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle13/critic/cycle13_scoreboard.md)) cleanly passed the mandatory `C5^4_lin25` & `C5^6_lin125` filter (`0.0000` on every Dist-3 & $\mathcal{P}_{\ge 1}$ metric), proved $\mathcal{P}_{\ge 1}$ holds `70%–85%` of `1 - wh[0]`, discovered the `48.8x` Dist-3 $G_{c,3}$ expander transition (`lam2_Lc3: 0.207 -> 10.094`), and proved `14.6x` $\lambda_2(L_{w,3})$ drives **`17.8x` Poincaré variance collapse** of $h_{\mathcal{P}}|_I$ (`cos(u_I, v_P) -> 0.9504`, `Var_I(h_P): 0.00642 -> 0.00036`).

**Mandatory Cycle 14 Rules:**
1. **`C5^4_lin25` & `C5^6_lin125` Filter (`Thm S12.3`):** Mandatory benchmark controls on every candidate inequality.
2. **`Rule #1` + `Chebyshev O(1/n)` Enforcement:** Zero credit for $O(1)$ or $O(1/n)$ gaps masquerading as exponential base reductions `< 3.317667`.

**Permanently Closed (Zero Credit if Retried):**
- Truncated-cumulant Chernoff bounds (`T2(\beta) > 0` at $n=4,5$ via `11x` `k4/n`, `Thm A13.3`).
- Unweighted `||h_{P>=1}||^2 / |I| >= c > 0` (`PROD_C7_sq^3` decay, `Thm A13.1`).
- Single-letter `k_3/n` margin bounds (`(DC + N(c1))` hits `[0.21515, 0.28571]`, `Thm P13-2`).
- Standalone $P_I = (5/7)^n K_{\mathrm{sig}}$ spectral caps (`<= 5^n`, `Thm B13.2`) & positive orthogonal `<v_perp, W_{c,3} v_perp>` Rayleigh claims (`ray_perp = -0.0491`, `Thm S13.2`).
- All Cycle 1–12 closures (`M_3(u,v)` shift-invariant SDPs, standalone $W_c$ expanders, raw `Tr(K_\beta^2)`, 2-copy Vrana corners, `N1->P1`, 2-pt Delsarte + $|\widehat{1_I}|\le|I|$, `k=1,2` minrank/cohom, `k=3` `F_p` minrank $<37$).

---

## 2. Cycle 14 Sharp Targets (Assault on the Bimodal `wh[0] ~ 0.91` Floor)

1. **Target A (`algebra` + `lab-coder` — Joint `(w, c_2)` Bimodal `w=4,5` Anatomy & Quadratic `(K_\beta, K_{\mathcal{P}}, W_{c,3})` Coupling):**
   - Map the exact 2D `(w, c_2)` and `(c_0, c_1, c_2, c_3)` spectrum of $p_I(\xi)$ & $h_{\mathcal{P}}(\xi)$ across `C7_sq..C7_p5` (`w=1,2` desert `0.0045` vs `w=4,5` spike `0.0701`), `1,016` orbits, and `PROD_C7_sq^2`, AND test quadratic/submultiplicative bounds coupling $M_I(\beta) = \langle u_I, K_\beta u_I \rangle$, $K_{\mathcal{P}_{\ge 1}}$, and $W_{c,3}$ (`C5^6_lin125` = exact `0` control).
2. **Target B (`banach` — Isolating $\mathcal{P}_{\ge 1}$ (`c_2 <= 0.6496 n`) Inside $K_\beta / K_{\mathcal{P}}$ + `L_{w,3}`-Poincaré–$W_{c,3}$–$M_{\mathrm{sig}}$ Inequalities):**
   - Split $P_I$ and $K_{\mathcal{P}}$ strictly onto $\mathcal{P}_{\ge 1}$ vs $\mathcal{P}_{< 1}$ (`||v_{P>=1}||^2`, Poincaré flattening via `L_{w,3}`), and test joint operator inequalities combining $W_{c,3}$, $M_{\mathrm{sig}}|_{I\times I}$, and $K_{\mathcal{P}_{\ge 1}}$ (`C5^6_lin125` + `gate_harness.py`).
3. **Target C (`packing` — Joint `c_0 I + alpha W_{c,3} + gamma M_{sig}|_I >= 0` Pencils & `(2/3)^{d_adj}` Spatial Ball Overlaps):**
   - Optimize joint PSD matrix pencils `c_0 I + alpha W_{c,3} + gamma M_{sig}|_I + eta K_\beta >= 0` (`== 0` Dist-3 on `C5^6_lin125`) and combine $G_{c,3}$ `lam2_Lc3` (`48.8x`) with `(2/3)^{d_adj}` spatial ball overlaps (`Thm S12.2`) to test asymptotic scaling at $n \ge 6..10$ (`Rule #1`!).
4. **Target D (`sift` — Why `frac_u` Flattens & `w=4,5` Spikes Simultaneously + Recursive $G_{c,3}$ Coordinate Sifting):**
   - Explain why `frac_u` (`h_{P>=1}|_I -> const * u_I`) and `p_dist(w)` bimodality (`w=4,5`) co-occur across `C7_p5`, `1,016` orbits, and `C7^4` perturbations, and test recursive coordinate-sifting / induced-slice bounds on $G_{c,3}$ (`C5^4_lin25, C5^6_lin125` calibrated) to determine whether `wh[0] ~ 0.91` can hold as $n \to \infty$ or must collapse.

---

## 3. Verification Standard
Every script MUST pass standalone (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... python3 -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`/`_tmp_*`).
