# Cycle 12 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Context & Closed Cycle 11 Branches

Cycle 11 (`4/4` APPROVED, [`cycle11_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/critic/cycle11_scoreboard.md)) unified all 4 tracks around the **1-Non-Edge Contact Operator ($L_{\mathrm{contact}} \succeq 0$)** and **$C_7$'s Distance-2 vs Distance-3 Asymmetry**:
- `Thm B11.2`: Petz $D_2^{\mathrm{sig}}$ splits Dist-2 (`-0.2494`) vs Dist-3 (`+0.0890`) with opposite signs, driving a `3.13x` extensive slope drop on `C7_sq..C7_p5` (`+0.05359 -> +0.01710` vs `+0.05359` on `PROD_sq^2`).
- `Thm P11-1A` & `Thm S11.1–S11.2`: Weighted Dist-2 share locks at `~2/3` (`[66.1%, 68.1%]`), `G_contact` expands superlinearly (`deg/n: 3.20 -> 9.10`, `lam2(L): 4.72 -> 21.44`), and `corr(k2_w, leak_P) = -0.8584` across `1,016` `C7_cube` orbits.
- `Thm A11.1–A11.4`: `h_P != 0` unconditionally (`Z_7^2` Boolean `h_P=0` `INFEASIBLE` vs continuous `5.78e-6`); `mean_c2_P/n` rises to `0.7108` (`C7_p5`, below break-even `0.7248`); 2-point Delsarte + $|\widehat{\mathbf{1}_I}| \le |I|$ locks at `3.317667^n` (`h_P == 0`).

**Permanently Closed (Zero Credit if Retried):**
- Standalone 2-copy Vrana convex-corner pairs (`Thm B11.1`).
- Weight-1 `N1 + N1 -> P1` self-leakage (`9.61e-12`, `Thm S11.2, P11-2, A11.2`).
- Per-vertex $\kappa(x) \le n(1-1/\vartheta_7)$ and local $P_4 \boxtimes P_3^{\boxtimes(n-1)}$ packing caps (`Thm S11.3, P11-1B`).
- 2-point Delsarte LP + $|\widehat{\mathbf{1}_I}| \le |I|$ (`Thm A11.4`), Char-0 `36->37` brute-force on `127` unpruned `ORB601` bicliques, and all Cycle 1–10 closures.

---

## 2. Cycle 12 Sharp Targets (`M12`)

### Target A (`algebra` + `lab-coder`): Lee-Scheme 3-Point Triple-Fourier PSD SDP (`M_3(u,v)`) & `c_2/n` Shift Bounds
- **Part 1 (`M11.1`):** Formulate and solve the Lee-scheme 3-point triple-Fourier PSD SDP (`M_3(u,v)` enforcing $\Pi_{\mathcal{P}}(\mathbf{1}_I^2) = \Pi_{\mathcal{P}}(\mathbf{1}_I)$, $n=1..3$ on `C5, C7, C7_compl`), explicitly testing `G1, G2, G3` (`C5*C5`, `C7*C7_compl`) AND checking whether Galois/cyclotomic cuts separate it from Cycle 6's `full_3pt` (`Thm A6.3`, which failed `G2/G3` and climbed `0.904 -> 0.962` of $\vartheta_7^n$).
- **Part 2 (`M11.2`):** Test whether $\mathbf{1}_I^2 = \mathbf{1}_I$ + $\mathbb{E}_{p_I}[w(w-1)]$ (`L_contact` 2nd moment) caps the maximal shift of `||h_P||^2` into high-`c_2` modes (`c_2/n >= 0.7248`), directly under `Rule #1`.

### Target B (`banach`): Explaining the `3.13x` Petz $D_2^{\mathrm{sig}}$ Slope Drop & Coupled `D_2` + $L_{\mathrm{contact}}$ Bounds
- Retire 2-copy Vrana corners permanently (`Thm B11.1`).
- Derive analytically why `M_sig/r` splits Dist-2 (`-0.2494`) vs Dist-3 (`+0.0890`) to force the `3.13x` Petz $D_2^{\mathrm{sig}}$ slope drop, and couple dual-umbrella $D_2$ / $K_\beta^2$ trace inequalities with $L_{\mathrm{contact}} \succeq 0$ (`W_{c,2}, W_{c,3}`) toward `wh[0] <= e^{-cn}` (`G1`–`G3` verified via `benchmark_kit.py` + `gate_harness.py`).

### Target C (`packing`): Global `W_{c,2}/W_{c,3}` Operators + Full $\mathcal{N}+\mathcal{N} \to \mathcal{P}$ Leakage (`leak_P`)
- Couple `L_contact >= 0` (`Thm P11-1A`) + `(A2 - A3)` Dist-2/3 eigenvalues + full multi-coordinate `leak_P ~ 0.044` against `C5_sq, C5_p4` (`0.0`) and `PROD_C7_sq^2`, testing whether global Dist-2/3 coupling bounds `wh[0] <= e^{-cn}` (`Rule #1` strictly enforced).

### Target D (`sift`): `G_contact` Expander Mechanism (`lam2_L: 4.72 -> 21.44`) & `k2_w ~ 2/3` Dichotomy
- Test non-product near-optimal perturbations (`C7^3` sizes `30..33`, `C7^4` sizes `104..108`) alongside `1,016` orbits and `20` greedy sets to determine what forces `G_contact` superlinear `deg/n` and `lam2(L)` expansion (`4.54x` product), and whether Cheeger/expander inequalities on $W_c$ bound `wh[0] <= e^{-cn}` (`Rule #1`).

---

## 3. Verification Standard
Every script MUST pass standalone (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... python3 -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`/`_tmp_*`).
