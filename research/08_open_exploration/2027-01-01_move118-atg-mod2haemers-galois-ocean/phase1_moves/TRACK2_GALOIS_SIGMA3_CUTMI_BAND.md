# Move 118 Track 2 — Additive Galois $\sigma_3$ Trace-Transfer (`Thm 16.4`), Extensive Cut-MI / `(C7)` Exclusion (`Thm A.1`), & Global Relational `Band` Arc-Consistency

**Campaign:** Move 118 (`2027-01-01_move118-atg-mod2haemers-galois-ocean`) · **Certified Corridor (UNCHANGED):** `3.258858884021` (Ocean, `computer-assisted (exact arithmetic)`) `< Θ(C_7) <= 3.3176672073940954` (`ϑ(C_7)`, `proved (Lean)`). Lean 4 lower: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`. Both `<` and `=` remain **open**.  
**Verifier:** [`checks/check_track2.py`](../checks/check_track2.py) (`PASS`, exit `0`, `7.63s`, single-threaded `python3 -B -W error`, zero multiprocessing, zero dense matrices `> 500`, zero raw exhaust files).  
**Prior-Art Check:** Ran `scripts/atlas_query.py --search` (`0` hits on both queries) and `scripts/archive_search.py` (`Thm 16.4 sigma_3 Galois`: 8 hits incl. `G29(d)/G36(c)/F11-Helmholtz`; `Thm A.1 Cut-MI C7`: 8 hits incl. `M117.T2`; `Band arc consistency Thm 12.1`: 8 hits incl. `HN_CHI7_INGESTION_INDEX.md`, `M113.T1` Bianchi).  
**Closed Bucket & Broken Assumption (One Sentence):** Breaks **`M117.T2`'s linear-in-$p(k)$ `(C1)–(C6)` barrier** by testing (a) algebraic-integer $\mathbb{Z}[u_1]$ / Galois $\sigma_3$ wake quantization and bilinear $\{0,1\}$-idempotence, (b) extensive Cut-MI + `(C7)` weight-1 / $d_\perp \ge 2$ exclusion, and (c) bitwise relational `Band` arc-consistency + actual-set $H_0$-chain hinge drops.

---

## Executive Verdicts

| Sub-attack | Verdict | Key Evidence |
|---|---|---|
| **(a) Galois $\sigma_3$ Trace-Transfer, $\mathbb{Z}[u_1]$ Quantization & Bilinear Idempotence** | **`NEEDS SPECIFIC REPAIR`** (dual $M_7$ wake tail & quantization alone non-closing; **primal $\sigma_3(U_7^{\mathrm{umbrella}})$** untested; **bilinear idempotence defect is `LIVE`**) | **Audit fix:** Dual $M_7 = I + u_1 A_1$ is entrywise $\ge 0$ but indefinite at $\sigma_3$ (`op_norm = 5.493959`, `min eig = -3.048917`), whereas **primal rank-3 Lovász umbrella Gram** $U_7^{\mathrm{umbrella}} = I + d_2 A_2 + d_3 A_3$ **IS PSD at $\sigma_3$** with eigenvalues `(+1.274127, 0, 0, +2.862937 x 2)`, `op_norm = 2.862937 < 3.317667` (not entrywise $\ge 0$: $\sigma_3(d_2) = -0.554958 < 0$). Dual $M_7$ wake `erank_s3/s1` stays `0.70–0.85`; `A_1` drifts `-1.74 → -0.37` (`min|N|=1`). **Bilinear idempotence caveat:** `w_3=0` vanishes on *every* `{0,1}` set (tests Booleanity, not independence); exact `d=1` complex-phase min on `p_mix` is `0.121310` at `(0, pi)` (vs `0.1565` zero-phase); `pmix_rs` used a biased symmetrizer; optimal complex phases at `d >= 2` remain open. |
| **(b) Extensive Cut-MI (`Thm A.1`) & `(C7)` Weight-1 Exclusion** | **`CLOSED` for `(C7)` + `d_perp >= 2` + `O(1)` Cut-MI; `LIVE CORRIDOR` for `I_{\pi_{\mathrm{IS}}} = \Omega(n)` on non-product codes** | **Exact closed-form counter-model `B_2 + C_2`** (`B_2(0,0)=p_0^2, B_2(\pm1,\pm3)=p_0^2 u_1/2, B_2(\pm2,\pm3)=p_0^2 u_1^2/2`) obeys ALL of `(C1)–(C7)` + `d_perp>=2` + `p(k)<=p(0)` + `ϑ'` + `I_p = O(1)` yet collapses `H_2 = 0.313000/n → 0` (and `0.004592 = O(g)` via `C_{2,L}`). **Caveat:** `I_{\pi_{\mathrm{IS}}}/n` is `0.098–0.192` bits/coord on tested non-product `C_7` witnesses vs `0.0000` on `C5_2`, `C5_4_KF`, `p_mix` (`O(1/n)`), **and** `I_3^n = {0,2,4}^n` (which also has `I_{\pi_{\mathrm{IS}}} = 0.0000` identically for all $n$ despite $H_2 = 0.100650 > 0$). |
| **(c) Bitwise Relational `Band` AC-3 & `Thm 12.1` $H_0$-Chain Hinge** | **`CLOSED` (as stated); `NEEDS SPECIFIC REPAIR` (density-coupled `Band` / `H_0=2` hinge)** | `Band` AC-3 stays **`SAT` all the way to `eps = 0.00`** (`dom=8, rings=1,273,609` plain; `1,270,472` `req_adj`, `112/343` pure-$U_3$ vortex plaquettes, flat & vortex Bianchi cubes exist) because `I_3^n = {0,2,4}^n` achieves `eps = 0` at rate `3.0`. `H_0 = 3` chain density hits `0.0000` on `I_10..I_367, d6_M1120` (`0.0144` on `d6_1109`); `H_0 = 2` stays `0.0240–0.1283` with rising `sq_hinge_drop` (`0.50 → 13.60`), vs `0.0` on `C5_2, C5_4_KF`. |

---

## Calibration & Verified Witness Set (`checked`)

- `calibration_suite.py`: `selftest = PASS`, `W32.3 = PASS`, Haemers $G_{27}$ exact rational rank `= 7`.
- All 12 loaded independent sets passed exact `uint8` / bitshift / XOR independence verification:
  - `C_7`: `I_3` (`7,1,3`), `I_10` (`7,2,10`), `I_33` (`7,3,33`), `I_108` (`7,4,108`), `I_367` (`7,5,367`), `d6_1109` (`7,6,1109`), `d6_M1120` (`7,6,1120`), `PTS30_VFREE_H1` (`7,3,30`), `PTS32_GLOBAL_LIFT` (`7,3,32`).
  - `C_5` controls: `C5_2` (`5,2,5`), `C5_4_KF` (`5,4,25`), `H_5` (`5,5,25`, linear code `[[1,0,1,1,3],[0,1,2,4,1]]`, min $\ell_\infty$ distance `2`, rate `1.90365`).
- Witness paths: `ShannonC7/SmallPowers.lean`, `ShannonC7/Pow6Lower.lean`, `research/08_open_exploration/2027-01-01_move115-tunneling-h2fiber-wittcarry-opusa/data/track1_tunneling_h2fiber.json`, and `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod1_d6_push/START_d6_M1120.json`.

---

## Part (a) — Additive Galois $\sigma_3$ Trace-Transfer, $\mathbb{Z}[u_1]$ Wake Quantization & Bilinear Idempotence

### (a1) Exact Cubic Field $K = \mathbb{Q}(\cos\pi/7)$ (`proved (written)`, `checked`)
Minimal polynomials $\alpha^3 - \alpha^2 - 2\alpha + 1 = 0$ ($\alpha = 2\cos(\pi/7)$) and $u^3 - 2u^2 - u + 1 = 0$ ($u = 1/\alpha$) both have exact discriminant **`49`**. The three real embeddings of $u$, $\vartheta_7 = 7/(1+2u)$, the **dual matrix** $M_7 = I + u A_{C_7}$ (`check_track2.py`), $K_{u_1} = M_7/(1+2u)$, and the **primal rank-3 Lovász umbrella Gram matrix** $U_7^{\mathrm{umbrella}} = I + d_2 A_2 + d_3 A_3$ ($d_2 = \alpha - 1$, $d_3 = 2\alpha - \alpha^2$; diagonal `1`, edges `0`) are:

| Embedding | $u$ | $\vartheta_7 = \operatorname{Tr}(K_{u_1})$ | `M_7` eigs `(m=0,1,2,3)` | `||M_7||_op` | `M_7` PSD | `U_7^umbrella` eigs | `U_7^umbrella` PSD | `||U_7^umbrella||_op` |
|---|---:|---:|---|---:|:---:|---|:---:|---:|
| **$\sigma_1$** ($2\cos\frac{\pi}{7}$) | `0.55495813` | `3.31766721` | `[2.109916, 1.692021, 0.753020, 0.0]` | `2.109916` | `true` | `(3.317667, 0, 0, 1.841166 x 2)` | `true` | `3.317667` |
| **$\sigma_2$** ($2\cos\frac{5\pi}{7}$) | `-0.80193774` | `-11.59179389` | `[-0.603875, 0.0, 1.356896, 2.445042]` | `2.445042` | `false` | `(-11.591794, 9.295897 x 2, 0, 0)` | `false` | `11.591794` |
| **$\sigma_3$** ($2\cos\frac{3\pi}{7}$) | `2.24697960` | `1.27412668` | `[5.493959, 3.801938, 0.0, -3.048917]` | **`5.493959`** | **`false`** | **`(+1.274127, 0, 0, +2.862937 x 2)`** | **`true`** | **`2.862937`** |

- **Audit resolution (`U_7^umbrella` vs dual `M_7`):** Earlier Track 2 output mislabeled the dual matrix $M_7 = I + u A_{C_7}$ as `U_7`. In fact, **Expert 3 was right**: the **primal rank-3 Lovász umbrella Gram matrix** $U_7^{\mathrm{umbrella}} = I + d_2 A_2 + d_3 A_3$ **IS PSD at $\sigma_3$** with eigenvalues `(+1.274127, 0, 0, +2.862937 x 2)` and **`||sigma_3(U_7^umbrella)||_op = 2.862937 < 3.317667`** (caveat: $\sigma_3(U_7^{\mathrm{umbrella}})$ is **not** entrywise nonnegative since $\sigma_3(d_2) = -0.554958 < 0$, $\sigma_3(d_3) = +0.692021$). The dual matrix $M_7 = I + u A_1$ evaluated in `(a2)` below is entrywise $\ge 0$ at $\sigma_3$ but indefinite (`-3.048917` at $m=3$, `op_norm = 5.493959`). Both `U_7^umbrella` and `M_7` are now verified separately in `check_track2.py`. For covering bits, Minkowski's constant gives $\log_2(7 \cdot \frac{14}{9}) = 3.444785$ (and $\log_2((1+2u_1)(1+2u_3)) = 3.535032$, vs cited `3.4565`).

### (a2) Dual $M_7 = I + u A_{C_7}$ Wake Operator Spectra $\sigma_j(M_7)^{\otimes d}|_{\mathbb{Z}_7^d \times I_n}$ (`checked`)
By independence, $\sigma_j(M_7)^{\otimes d}|_{I_n \times I_n} = I_{|I_n|}$ identically for all $j=1,2,3$ (`err < 1e-10`). On the wake Gram $A_{\sigma_j}^\top A_{\sigma_j} = (\sigma_j(M_7)^2)^{\otimes d}|_{I_n}$ (evaluated via separable 1D shifts + Lanczos, zero matrices `> 36×36`; note the **primal** $\sigma_3(U_7^{\mathrm{umbrella}})^{\otimes d}$ wake spectrum remains to be tested in Move 119!):

| Model | $\sigma_1$: `op^(1/d)` | `erank` | `sv5/sv1` | $\sigma_3$: `op^(1/d)` | `erank` | `sv5/sv1` | `erank_s3/s1` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`I_3`** (`d=1`) | `1.43231` | `2.36` | `0.7585` | `4.27061` | `1.83` | `0.4658` | `0.7725` |
| **`I_10`** (`d=2`) | `1.43559` | `6.15` | `0.8000` | `4.02054` | `4.71` | `0.7026` | `0.7667` |
| **`I_33`** (`d=3`) | `1.43579` | `15.89` | `0.8285` | `3.94322` | `12.00` | `0.7999` | `0.7549` |
| **`I_108`** (`d=4`) | `1.43667` | `40.58` | `0.8343` | `3.87974` | `31.91` | `0.8084` | `0.7864` |
| **`I_367`** (`d=5`) | `1.44128` | `104.56` | `0.8264` | `3.83724` | `89.26` | `0.7807` | `0.8537` |
| **`d6_1109`** (`d=6`) | `1.43838` | `251.79` | `0.8204` | `3.88194` | `176.92` | `0.7667` | `0.7026` |
| **`d6_M1120`** (`d=6`) | `1.43526` | `260.98` | `0.8235` | `3.83597` | `206.13` | `0.7901` | `0.7898` |
| **`C5_2`** (`d=2`) | `1.49535` | `3.11` | `rayl_1=1.0` | ($\sigma_2$: `2.62334`) | `4.11` | — | — |
| **`C5_4_KF`** (`d=4`) | `1.49535` | `9.68` | `rayl_1=1.0` | ($\sigma_2$: `2.62334`) | `16.86` | — | — |

The $\sigma_3$ wake spectrum shows **no anomalous low-rank collapse**: `sv5/sv1` tracks `0.70–0.81` (almost identical to $\sigma_1$'s `0.80–0.83`) and `erank_s3/s1` stays flat in `0.7026–0.8537` across `d = 1..6`.

### (a3) Exact $\mathbb{Z}[u_1]$ Wake Quantization & AM-GM Galois Norm (`checked`, `M114.T1.2`)
Using exact integer multiplication in $\mathbb{Z}[u_1]/(u_1^3 - 2u_1^2 - u_1 + 1)$ over all $7^d \le 117{,}649$ points:
- Residual quantization identity $\sum_{y \notin I_n} r(y)(r(y)-1) = -|I_n| p_0^{-d}(1 - e^{-d H_2^{\mathrm{fiber}}})$ holds to `rel_err <= 1.6e-15` on all 7 `C_7` witnesses (`0.0` with `max|psi-1| <= 4.44e-16` on `C5_2`, `C5_4_KF`).
- `min_{y \notin I_n} |N_{K/\mathbb{Q}}(\psi_{u_1}(y)-1)| = 1` on every single `C_7` witness (zero unit saturation outside $I_n$).

| Model | $H_2^{\mathrm{fiber}}$ | $A_1 = \frac{1}{d}\mathbb{E}[\ln|\sigma_1(\psi)-1|]$ | $A_2$ | $A_3$ | $\sum A_j$ | $q(\|\psi-1\|\ge .05)$ | $q(\|\psi-1\|\ge .10)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`I_3`** | `0.040291` | `-1.7419` | `+0.8343` | `+0.9076` | `+0.0000` | `0.5260` | `0.5260` |
| **`I_10`** | `0.026515` | `-0.9333` | `+0.0374` | `+0.8959` | `+0.0000` | `0.7754` | `0.7546` |
| **`I_33`** | `0.025137` | `-0.7622` | `+0.0335` | `+0.8820` | `+0.1533` | `0.6831` | `0.5109` |
| **`I_108`** | `0.022486` | `-0.5951` | `-0.0325` | `+0.8843` | `+0.2567` | `0.7005` | `0.5466` |
| **`I_367`** | `0.015789` | `-0.5593` | `+0.0177` | `+0.9095` | `+0.3679` | `0.6395` | `0.3537` |
| **`d6_1109`** | `0.022085` | `-0.4094` | `+0.0190` | `+0.8723` | `+0.4819` | `0.7180` | `0.4886` |
| **`d6_M1120`** | `0.024751` | `-0.3726` | `-0.0167` | `+0.8879` | `+0.4986` | `0.7964` | `0.6141` |

`A_3` locks tightly near `+0.88..+0.91` ($\approx \ln\sigma_3(u_1) = 0.8096$) and `A_2` hovers near `0`, so the rising Galois norm sum `+0.00 → +0.50` is consumed by shrinking $|A_1|$ (`-1.74 → -0.37`). Thus AM-GM Galois norm alone does not yet lower-bound $|\psi-1|$ away from `1` without an upper bound on $\sum A_j$ or $A_2+A_3$.

### (a4) Nonlinear Bilinear Idempotence Defect on $w_3 = 0$ (`checked`)
Normalized defect $D_{w_3=0}(g) := \|P_{w_3=0}(\widehat{g^2} - \hat{g})\|_2^2 / \|P_{w_3=0}\hat{g}\|_2^2$ (with $\hat{g} = \mathrm{FFT}(g)/7^d$):
- Real ISs with true phases: **`0.0e+00`** identically across all 9 models (`I_3..d6_M1120`, `C5_2`, `C5_4_KF`).
- Zero-phase root of true IS `p(k)`: blows up exponentially on `C_7` (`0.4200 → 2.4744 → 14.0335 → 28.6001 → 73.4674 → 463.28 → 666.55`), `0.0000` on subgroup `C5_2`, `0.9520` on nonlinear `C5_4_KF`.
- **`p_mix` surrogate (`gamma_0 = 0.36403619, alpha = 0.26874993`):** zero-phase defect grows `0.1565 → 0.4691 → 1.0556 → 2.1230 → 4.0449` (`d=1..5`), best of 5 random Hermitian $\pm 1$ sign assignments stays `0.0297–0.2849`, and autocorrelation fractionality RMS at scale $|I_n|$ stays `0.1337–0.2063`.
- **Audit caveats:** (i) $D_{w_3=0}(g) = 0$ holds identically on **every** `{0,1}` subset (independent or not) since $g^2 = g$, so it tests Booleanity rather than independence; (ii) `pmix_rs` sampled only 5 random $\pm 1$ assignments using a biased symmetrizer (`75%` `+1` / `25%` `-1` off-diagonal); (iii) on `d = 1` `p_mix`, exact minimization over all complex Hermitian phases $(\phi_1, \phi_3) \in [0, 2\pi)^2$ achieves **`0.121310`** at `(0, pi)` (vs `0.1565` zero-phase), and optimal complex phases at `d >= 2` remain untested (`d = 2` dropped `0.4691 -> 0.0297` even under 5 biased signs!).

**Verdict (a):** `NEEDS SPECIFIC REPAIR` — $\sigma_3$ operator norms and AM-GM norms alone do not force `liminf H_2 > 0`; the **nonlinear bilinear idempotence defect** (`0.0` vs `>0`) is the live algebraic invariant separating real $\{0,1\}$ sets from `p_mix`.

---

## Part (b) — Extensive Cut-MI (`Thm A.1`) & `(C7)` Weight-1 Exclusion

### (b1) Balanced-Cut Mutual Information (bits) (`checked`)

| Model | $I_p(K_S;K_{S^c})$ mean | min | `mean/n` | $I_{\pi_{\mathrm{IS}}}$ mean | `mean/n` | `w_1` $L^2$ mass (`exact C7?`) |
|---|---:|---:|---:|---:|---:|---:|
| **`I_10`** | `1.4189` | `1.4189` | `0.7095` | `0.3243` | `0.1622` | `0.048980` (`false`) |
| **`I_33`** | `1.3235` | `1.2679` | `0.4412` | `0.3832` | `0.1277` | `0.003887` (`false`) |
| **`I_108`** | `2.3938` | `2.2602` | `0.5984` | `0.5913` | `0.1478` | `0.000185` (`false`) |
| **`I_367`** | `2.7437` | `2.7381` | `0.5487` | `0.4881` | `0.0976` | `0.000137` (`false`) |
| **`d6_1109`** | `2.2518` | `2.2460` | `0.3753` | `0.6022` | `0.1004` | `0.009876` (`false`) |
| **`d6_M1120`** | `1.8214` | `1.6272` | `0.3036` | `0.7294` | `0.1216` | `0.000765` (`false`) |
| **`PTS30_VFREE_H1`** | `0.8528` | `0.8062` | `0.2843` | `0.5768` | `0.1923` | `0.013800` (`false`) |
| **`PTS32_GLOBAL_LIFT`** | `0.8004` | `0.7930` | `0.2668` | `0.3737` | `0.1246` | `0.018586` (`false`) |
| **`C5_2`** | `2.3219` | `2.3219` | `1.1610` | **`0.0000`** | **`0.0000`** | `0.000000` (`true`) |
| **`C5_4_KF`** | `1.9793` | `0.3651` | `0.4948` | **`0.0000`** | **`0.0000`** | `0.000000` (`true`) |
| **`H_5`** | `4.4117` | `2.3219` | `0.8823` | `1.9931` | `0.3986` | `0.000000` (`true`) |
| **`p_mix` (`d=4`)** | **`0.0531`** | `0.0531` | `0.0133` | — | — | `>0` ($\le H_2(\alpha)=0.8397$ all $n$) |

- **Critical distinction (audit caveat):** All real `C_7` witnesses have strictly positive `w_1` mass (so `(C7)` is NOT literally satisfied by `I_10..d6_M1120`, though small: `1.37e-4` on `I_367`). Meanwhile, `I_p/n` is **also** large on `C5_2`/`C5_4_KF`/`H_5`, whereas `I_{\pi_{\mathrm{IS}}}/n` is `0.098–0.192` bits/coord on the tested non-product `C_7` witnesses vs `0.0000` on `C5_2`/`C5_4_KF` and `O(1/n)` on `p_mix` — **note** that `C_7` product codes like `I_3^n = {0,2,4}^n` also have `I_{\pi_{\mathrm{IS}}} = 0.0000` identically for all $n$ (despite $\pi_{I_3}[0] = 0.904250$, $H_2 = 0.100650 > 0$), so `I_{\pi_{\mathrm{IS}}}/n > 0` characterizes *non-product* high-rate `C_7` witnesses rather than all `C_7` independent sets!

### (b2) Exact `(C1)–(C7)` Krawtchouk LP (`g = g_Ocean = 0.01788479`) (`checked`)
- At `eta_min = 0.0294890`: **`(C1)–(C7)` is infeasible** for all `n = 3..8` because $d_\perp \ge 2 \implies \frac{1}{n}\mathbb{E}_\pi[w_1+w_2] \ge \frac{2}{n}(1-e^{-ng}) > 0.029489$ (e.g. `0.03333` at `n=8`).
- At `eta_T = 0.0978347` (`n=3..5` infeasible):
  - `n=6`: `C6=0.012484`, `C7=0.012539` (**`1.0044x`**), `d_perp>=3: 0.012585`, `nH_2=0.07523`
  - `n=7`: `C6=0.011749`, `C7=0.012011` (**`1.0223x`**), `d_perp>=3: 0.012234`, `nH_2=0.08408`
  - `n=8`: `C6=0.011094`, `C7=0.011539` (**`1.0401x`**), `d_perp>=3: 0.011919`, `nH_2=0.09231`
  - `n=9`: `C7=0.011117` (`nH_2=0.10005`); `n=10`: `C7=0.010738` (`nH_2=0.10738`).
- At minimal-feasible $\bar{\eta} = \frac{2}{n}(1-e^{-ng}) + 10^{-6}$ (`g = g_OC`): `C7/C6` rises `1.0908x` (`n=4`) → `1.1723x` (`n=6`) → `1.2444x` (`n=8`) → `1.3074x` (`n=10`). (We did **not** reproduce `1.81–1.82x` at `n=3..8` under `(C1)–(C7)` with fixed `eta_T` or `eta_min`.)
- Parity-conditioning `p_mix` on $\sum k_j \equiv 0 \pmod 7$ yields `d_perp>=2` and `I_p = 1.61–2.22` bits, **but violates `(C6)`** (`max|A_edge| = 1.00000`).

### (b3) Exact Closed-Form Non-Product `(C1)–(C7)` + `d_perp >= 2` Counter-Model (`proved (written)`, `checked`)
Define on $\mathbb{Z}_7^2$:
$$B_2(0,0) = p_0^2, \quad B_2(\pm 1, \pm 3) = B_2(\pm 3, \pm 1) = \frac{p_0^2 u_1}{2}, \quad B_2(\pm 2, \pm 3) = B_2(\pm 3, \pm 2) = \frac{p_0^2 u_1^2}{2}$$
(all other 32 entries `0`). **Exact checks:**
- $\sum B_2 = p_0^2(1 + 4u_1 + 4u_1^2) = p_0^2(1+2u_1)^2 = 1$ identically; `b_1 = 0.0623303814`, `b_2 = 0.0345907520`.
- $A_{B_2}(0,1) = A_{B_2}(1,1) = 0$ (`err <= 7.3e-17`), $A_{B_2} \ge -1.04\times 10^{-16}$, `B_2(k) <= B_2(0,0) = p_0^2`, `d_perp >= 2`, and $\pi_{B_2} = \delta_{(0,0)}$ (`g = 0`, `eta = 0`, `H_2 = 0`).
- Paired with LP-verified `C_2` (`d_perp >= 2`, `C_2(0,0) = 1/7 = 0.14285714`, `eta = gamma_0 = 0.36403619`, `sum_pi = 1`, `A_edge = 0`, `A >= 0`), the all-even-$n$ ($n=2m$) mixture
  $$p_{\mathrm{mix}}^{(d_\perp\ge 2)} := (1-\alpha)\, B_2^{\otimes m} + \alpha\, C_2^{\otimes m} \qquad (\alpha = \bar{\eta}_T/\gamma_0 = 0.26874993)$$
  passes full `7^4` FFT verification (`w1_mass = 0`, `max|A_edge| = 5.1e-17`, `min_A = -1.5e-16`, `p(k) <= p(0)`), obeys **all `(C1)–(C7)` + `d_perp >= 2` + $\vartheta'$**, has Cut-MI $\le H_2(\alpha) + \log_2 49 = 6.45$ bits ($I_p/n \to 0$), and collapses **`H_2^{fiber} = -\ln(1-\alpha)/n = 0.313000/n → 0`** (`n=100: 0.003130`, `n=500: 0.000626`). At fixed `g = g_OC`, replacing `C_2` by `C_{2,L}` (`g_L = 0.008942 < g_OC`, `eta = gamma_L`) gives `H_2 → 0.004592 = O(g)`. (And `B_3` at `d_perp>=2, g=0` is feasible for odd $n$.)

**Verdict (b):** `(C7)` + `d_perp >= 2` + `O(1)` Cut-MI is **`CLOSED`** by `B_2 + C_2` (and `C_{2,L}`). Only **`I_{\pi_{\mathrm{IS}}} = \Omega(n)`** (or $d_\perp = \Omega(n)$) remains open — and `I_{\pi_{\mathrm{IS}}}/n` is the sharper metric because it vanishes on `C5_2`/`C5_4_KF`.

---

## Part (c) — Global Relational `Band` Arc-Consistency & `Thm 12.1` $H_0$-Chain Hinge

### (c1) Witness Calibration & Exact Pure Bitwise `Band` AC-3 (`checked`)
- All witnesses satisfy the exact ring ceilings (`C_5`: `<= 10`, tight on `C5_2` and `C5_4_KF`; `C_7`: `<= 20`, tight on `I_10..d6_M1120`). Realized `eps`: `C5_2: 0.000`, `C5_4_KF: 0.100`, `I_10: 0.100`, `I_33: 0.202`, `I_108: 0.305`, `I_367: 0.353`, `d6_1109: 0.412`, `d6_M1120: 0.493`.
- Exact `{0,1}` transition table encodes `Thm P1.4` verbatim (`k>=1 => |d7|!=1`, `k>=2 => d7 in {0,+-2}`, `k=3 => d7=0`, and exact `k>=2` vortex impossibility since sums of 4 values in `{0, ±2}` are even).
- **AC-3 Sweep (`C_5` calibration `SAT` at `eps = 0` for both `plain: 7,776 rings` and `req_adj: 7,625 rings`):**
  - On `C_7`, **both `plain` and `req_adj` stay `SAT` all the way to `eps = 0.00`**:
    - `eps = 0.45`: `dom=10 (max=7, def=2)`, `rings=9,129,737` (plain) / `8,766,394` (`req_adj`).
    - `eps = 0.15..0.05`: `dom=10`, `rings=4,943,625` / `4,913,818`.
    - **`eps = 0.00` (`dcap = 0`):** **`SAT`**, `dom=8 (max=7, def=0)`, `rings=1,273,609` (plain) / `1,270,472` (`req_adj`), `112/343` pinned pure-$U_3$ vortex plaquettes, **both** flat and vortex Bianchi-valid 3D $U_3$-cubes exist!
- **Why `Band` does not hit `UNSAT`:** Without a lower bound on global packing rate `> 3.0`, `eps = 0` is satisfied globally by `I_3^n = {0,2,4}^n` (rate `3.0 < 3.258859`), and locally even adjacent `U_3` pairs allow `k=0, d_7 = \pm 2` and `k=1` weak-wall transitions with zero defects in the cube itself.

### (c2) `Thm 12.1` Actual-Set $H_0$-Chain Squared-Hinge Drop (`checked`)

| Model | `H_0 = 2`: `dens` | `mean_deg` | `sq_hinge` | `frac_deg=1` | `H_0 = 3`: `dens` | `mean_deg` | `sq_hinge` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`I_3`** | `0.6667` | `1.5000` | `0.5000` | `0.5000` | `1.0000` | `1.0000` | `0.0000` |
| **`I_10`** | `0.5000` | `2.0000` | `1.2000` | `0.1000` | `0.0000` | `0.0000` | `0.0000` |
| **`I_33`** | `0.3030` | `2.4667` | `2.5333` | `0.0333` | `0.0000` | `0.0000` | `0.0000` |
| **`I_108`** | `0.0972` | `3.0238` | `4.5000` | `0.0000` | `0.0000` | `0.0000` | `0.0000` |
| **`I_367`** | `0.0240` | `4.0454` | `9.5000` | `0.0000` | `0.0000` | `0.0000` | `0.0000` |
| **`d6_1109`** | `0.1283` | `3.7846` | `13.5961` | `0.3000` | `0.0144` | `1.0000` | `0.0000` |
| **`d6_M1120`** | `0.1134` | `3.3453` | `7.6057` | `0.0849` | `0.0000` | `0.0000` | `0.0000` |
| **`C5_2`, `C5_4_KF`** | `0.0000` | `0.0000` | `0.0000` | `0.0000` | (impossible) | — | — |

- `H_0 = 3` chains disappear (`0.0000`) on `I_10..I_367` and `d6_M1120` (and only `0.0144` neutral on `d6_1109`). By contrast, `H_0 = 2` chains remain non-negligible (`0.024–0.128`, rising again on `d=6`) with growing `sq_hinge_drop` (`0.50 → 13.60`), while vanishing identically on `C5_2` and `C5_4_KF`. Note `I_367` dips to `0.0240` before `d=6` jumps back to `0.113–0.128`, so `H_0 = 2` density is strongly non-monotone across `d = 1..6` and needs an all-$n$ lower bound (not just finite-$d$ extrapolation).

**Verdict (c):** Pure `Band` AC-3 without a rate `> 3.0` density constraint is **`CLOSED`** (`SAT` at `eps = 0`); `H_0 = 3` chains are **`CLOSED`** on optimal `d=2..6` sets; **`H_0 = 2` chain squared-hinge drop** and **density-coupled `Band`** need specific repair (coupling global occupancy $\ge (3.2589)^n$ or `B_2` non-existence into `Band`).

---

## Next Concrete Steps (Only on Live Seams)
1. **Bilinear $\{0,1\}$-idempotence on $w_3 = 0$ (from (a4)):** Lower-bound $\|P_{w_3=0}(\widehat{s^2} - \hat{s})\|_2^2$ directly for any autocorrelation root of `B_2 + C_2` (and general $p$ with $H_2 \to 0$) to rule out phase assignments attaining $s \in \{0,1\}$.
2. **Asymptotic `I_{\pi_{\mathrm{IS}}}` vs $H_2^{\mathrm{fiber}}$ (from (b1)):** Prove or refute whether $H_2^{\mathrm{fiber}}(I_n^*) \to 0$ on a true $\{0,1\}$ independent set forces $I_{\pi_{\mathrm{IS}}}(K_S; K_{S^c}) = o(n)$ (note `C5` gives `0.0` identically, while `C_7` witnesses hold `0.098–0.192` bits/coord).
3. **`H_0 = 2` endpoint-hinge lower bound (from (c2)):** Prove an unconditional lower bound on `H_0 = 2` pair density for any $I_n \subseteq C_7^{\boxtimes n}$ with $|I_n| \ge 3.2589^n$ (note: since $3.2589 > 3$? No, maximal 1D fiber in $C_7$ has size 3, and on `C_7` a size-2 fiber has `H_0 = 2` whenever its two points are at distance `2`, vs distance `3`!).

## Reproduction
```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move118-atg-mod2haemers-galois-ocean/checks/check_track2.py
```
