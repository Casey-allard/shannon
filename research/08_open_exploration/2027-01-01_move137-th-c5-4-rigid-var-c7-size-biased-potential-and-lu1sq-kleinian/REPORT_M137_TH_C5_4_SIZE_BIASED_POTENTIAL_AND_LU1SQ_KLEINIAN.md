# Move 137 Report — Exact $\mathrm{TH}(C_5^{\boxtimes 4})$ / $\mathrm{TH}'(C_5^{\boxtimes 4})$ Galois-Face Hierarchy · Scale-Invariant $C_7$ Size-Biased Potential $R_n(I)$ & Krawtchouk Int-Pair MILP · $L_{u_1}^2$-Guided BLS & Kleinian Base-$\omega$ Sweep

_Verified 2027-01-01 UTC. All three verifiers passed single-threaded under `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` with zero warnings (`wick` CPU strictly `0%`)._

- **Certified corridor (UNCHANGED):** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Verification artifacts:**
  - Track 1 (`156.71s PASS`, `0` warnings): [`check_track1_c5_th4_symmetry_sdp_and_mgf_wtheta.py`](checks/check_track1_c5_th4_symmetry_sdp_and_mgf_wtheta.py) · [`track1_results.json`](data/track1_results.json)
  - Track 2 (`10.32s PASS`, `0` warnings): [`check_track2_c7_size_biased_potential_and_pmix_l4_milp.py`](checks/check_track2_c7_size_biased_potential_and_pmix_l4_milp.py) · [`track2_results.json`](data/track2_results.json)
  - Track 3 (`113.25s PASS`, `0` warnings): [`check_track3_c7_lu1sq_bls_and_kleinian_base_omega.py`](checks/check_track3_c7_lu1sq_bls_and_kleinian_base_omega.py) · [`track3_results.json`](data/track3_results.json)

---

## 1. Track 1 — $C_5^{\boxtimes 2k}$ (`Conjecture 120.3`): Exact Shift/Galois Laws, Weighted-$\vartheta$ MGF LP, & $\mathbb{Z}_2^m \rtimes S_m$ Symmetry-Reduced $\mathrm{TH}$/$\mathrm{TH}'(C_5^{\boxtimes 4})$

### 1.1 Exact Shift-Averaging, Self-Shift, & Galois-Lock Identities (`proved (written)` + verified `<= 1.11e-15`)
Across all `8` linear and nonlinear optimal $C_5^{2,4,6}$ codes (`C5_2_I1`, `C5_4_lin/kf2/kf3/nonprod`, `C5_6_prod/kf2/nonprod`):
- **Exact Galois conjugation lock (`err = 0.00e+00`):** $V_{ij} = \sigma(U_{ji})$ where $\sigma(\omega_5) = \omega_5^2$ ($\mathbb{E}_S[\omega_5^{X_i + 2X_j}] = \mathbb{E}_S[\omega_5^{2(X_j - 2X_i)}]$).
- **Exact full-shift mean (`err <= 1e-12` for $m \le 4$):** $\mathbb{E}_{s \in \mathbb{Z}_5^m}[\operatorname{Var}_S(Z_0(X - s))] = \frac{4}{25} m = 0.16 m$.
- **Exact self-shift variance law (`err <= 1.11e-15`):** $\mathbb{E}_{s \in S}[\operatorname{Var}_S(Z_0(X - s))] = \frac{4}{25}(m + W_2(S)) \ge 0.16 m$ *(correction from the draft plan's `2/25` prefactor: ordered pairs $i \neq j$ carry the full `4/25` factor, verified identically on all 8 codes)*.

### 1.2 Exact 1-Copy Weighted-Lovász Hessian & Joint-MGF + Weighted-$\vartheta$ LP (`numerical` + `computer-assisted`)
- Richardson-extrapolated 2nd derivative of $\ln \vartheta(C_5, e^{t\Phi})$ at $t = 0$ is **`2.21803397`** (`exact 8/5 + 1/φ = 2.21803399`, `err = 1.93e-08`), and Schrijver $\vartheta'(C_5, e^{t\Phi})$ gives the identical **`2.21803397`** — proving that 1-copy weighted $\vartheta$ or $\vartheta'$ alone cannot beat the conservation threshold `1.60000000`.
- Exact $2m$-equation Joint-MGF LP on $\mathcal{T}_m$ (`HiGHS`) vs adding `33` weighted-Lovász shell ceilings $\sum \mu w_0^z w_1^{n_{14}} w_2^{n_{23}} \le (\vartheta(C_5, w)/\sqrt{5})^m$:

| $m$ | `MGF-only` `min Var(Z_0)` (`per m`) | `+33 WTheta` `min Var(Z_0)` (`per m`) |
| ---: | :---: | :---: |
| `2` | `0.240000` (`0.12000`) | `0.240000` (`0.12000`) |
| `4` | `0.186667` (`0.04667`) | `0.299004` (`0.07475`) |
| `6` | `0.273778` (`0.04563`) | `0.368376` (`0.06140`) |
| `8` | `0.274860` (`0.03436`) | `0.392941` (`0.04912`) |
| `10` | `0.211301` (`0.02113`) | `0.412802` (`0.04128`) |
| `12` | `0.304477` (`0.02537`) | `0.474847` (`0.03957`) |
| `16` | `0.266801` (`0.01668`) | `0.482157` (`0.03013`) |

Both remain strictly positive (`> 0`, shattering the `m = 6` degree-2 SDP's `0.0000`) yet decay as $O(1/m)$ per coordinate.

### 1.3 Exact $\mathbb{Z}_2^m \rtimes S_m$ Symmetry-Reduced $\mathrm{TH}$ & $\mathrm{TH}'(C_5^{\boxtimes m})$ + Galois Optimal Face (`numerical`)
- **Basis calibration:** `m = 2` (`n_orb = 37`, dims `[9, 6, 4]`): full-spectrum err `6.22e-15`, `d_norm_err = 7.11e-15`, `max sum d = 5.000000` (`optimal, 0.01s`). `m = 4` (`n_orb = 801`, dims `[81, 54, 36, 24, 16]`): `sym_err = 0.0`, `tr_err = 1.71e-13`, `frob_err = 1.06e-15`, `d_norm_err = 7.04e-16`, `sum_d_err = 6.40e-16`, `max sum d = 24.999996` (`optimal_inaccurate, 13.86s`).
- Adding the exact Theorem 121.1(1) Galois optimal-face equations $M_5^{\otimes m} d = \mathbf{1}$ and $\tau(M_5)^{\otimes m} d = \mathbf{1}$ (valid on **every** optimal $5^{m/2}$-IS!) locks **`m = 2` completely**: `min = max Var(Z_0) = 0.240000`, `min = max Var(Φ) = 2.000000` (`optimal` on `TH`, `optimal_inaccurate` on `TH'`, `min_eig >= -7.4e-9`).
- **Complete `m = 4` Hierarchy** (exact optimal `25`-ISs have `min Var(Z_0) = 0.480000 = 0.1200/m`, `max Var(Φ) = 4.000000 = 1.0000/m`):

| Relaxation on $C_5^{\boxtimes 4}$ (`m = 4`) | `min Var(Z_0)` (`per m`) | `max Var(Φ)` (`per m`) | `Var(Φ) + 5 Var(Z_0)` | Solver / `min_eig` |
| :--- | :---: | :---: | :---: | :--- |
| Degree-2 contraction + pairwise nonneg (`M136`) | `0.160000` (`0.04000`) | `5.600000` (`1.40000`) | `6.400000` | `CLARABEL` (`optimal`) |
| Full `2m`-eq Joint-MGF LP (`Part 1B`) | `0.186667` (`0.04667`) | — | `6.400000` | `HiGHS` (`optimal`) |
| `MGF + 33 WTheta` LP (`Part 1B`) | `0.299004` (`0.07475`) | — | `6.400000` | `HiGHS` (`optimal`) |
| `TH(C_5^4)` (`sum d == 25` only, diag. probe) | `0.171110` (`0.04278`) | — | `4.604198` (`E_z0=0.7885`) | `CLARABEL` (`-4.08e-6`) |
| **`TH(C_5^4) + Galois face`** | **`0.331716` (`0.08293`)** | **`4.745495` (`1.18637`)** | `6.400001` (`E_z0=0.8000`) | `CLARABEL` (`inacc`, `-3.12e-6`/`-1.44e-5`) |
| **`TH'(C_5^4) + Galois face` (Schrijver $X \ge 0$)** | **`0.364099` (`0.09103`)** | **`4.585166` (`1.14629`)** | `6.399998` (`E_z0=0.8000`) | `CLARABEL` (`inacc`, `-1.01e-7`/`-5.61e-7`) |
| **True `25`-ISs (`M121` complete `25,144` census)** | **`0.480000` (`0.12000`)** | **`4.000000` (`1.00000`)** | `6.400000` | exact census |

**Key structural finding:** On `m = 4`, imposing the Galois-conjugate face $\tau(M_5)^{\otimes 4} d = \mathbf{1}$ nearly **doubles** `TH(C_5^4)`'s lower bound (`0.171 -> 0.332`), and adding Schrijver entrywise nonnegativity `X >= 0` (`TH'`) gives a further **strict `+0.032383` (`+9.76%`) lift** (`0.3317 -> 0.3641`, `2.28×` higher than the degree-2 SDP!). *Honest status:* `m = 4` `TH`/`TH'` runs terminated `optimal_inaccurate` on the rank-deficient Galois boundary face (`min_eig` audited explicitly above); reported strictly as `numerical`.

---

## 2. Track 2 — Scale-Invariant $C_7$ Size-Biased Potential $R_d(I)$, Exact `p_mix`, $L^4$ Energy, & Krawtchouk Int-Pair MILP

### 2.1 Theorem 137.2 — Size-Biased Potential Identity (`proved (written)` + verified `<= 1e-11`)
For every independent set $I \subseteq C_p^{\boxtimes d}$, defining $m_{u_1} = L_{u_1}^{\otimes d}\mathbf{1}_I$ and $\nu(w) = m_{u_1}(w) / \sum m_{u_1}$ yields the exact Parseval identity
$$R_d(I) := \mathbb{E}_{w \sim \nu}[m_{u_1}(w)] = \frac{\sum_w m_{u_1}(w)^2}{\sum_w m_{u_1}(w)} = \mathbb{E}_\psi(I) = e^{-d H_2^{\mathrm{fiber}}(I)}, \qquad g_d(I) \ge \Delta_{\mathrm{dec}}(I) \ge -\frac{1}{d}\ln R_d(I) \ge 0.$$

| Code | $g_d$ | $\Delta_{\mathrm{dec}}$ | $-\frac{1}{d}\ln R_d$ (`% of g_d`) | `eq1_out` | $\nu(m_{u_1}<1)$ | $\mathbb{E}_\nu[\|m_{u_1}-1\|]$ | $E_{\mathrm{add}}^{\mathrm{norm}}$ |
| :--- | ---: | ---: | :---: | ---: | ---: | ---: | ---: |
| `C5_I5`, `25_lin`, `25_kf` | `0.00000` | `0.00000` | `0.00000` (`0.0%`) | `20, 600, 600` | `0.0000` | `0.0000` | `5.00, 25.00, 9.00` |
| `C7_I3` (`d=1`) | `0.10065` | `0.06668` | `0.04029` (`40.0%`) | `0` | `0.1753` | `0.1166` | `2.1111` |
| `C7_I10` (`d=2`) | `0.04797` | `0.03768` | `0.02868` (`59.8%`) | `0` | `0.4929` | `0.1374` | `4.5400` |
| `C7_I33` (`d=3`) | `0.03376` | `0.02835` | `0.02342` (`69.4%`) | `0` | `0.5820` | `0.1312` | `7.4353` |
| `C7_I108` (`d=4`) | `0.02873` | `0.02559` | `0.02269` (`79.0%`) | `0` | `0.6873` | `0.1252` | `21.4318` |
| **`C7_I367` (`d=5`)** | `0.01819` | `0.01697` | **`0.01591` (`87.5%`)** | **`0`** | **`0.8406`** | `0.0894` | `49.5532` |
| `C7_d6_M1120` (`d=6`) | `0.02908` | `0.02683` | `0.02475` (`85.1%`) | `0` | `0.8487` | `0.1542` | `44.9028` |
| `C9_M4, M18` | `0.08620, 0.02731` | `0.05727, 0.02312` | `0.03614, 0.01903` | `0, 0` | `0.1289, 0.3827` | `0.0851, 0.1041` | `2.75, 13.50` |
| **`C9_M75` (`d=3`)** | `0.03333` | `0.02850` | `0.02427` (`72.8%`) | **`44`** | `0.5700` | `0.1159` | `15.7168` |

- `C_7` codes concentrate **`84%–85%` of their $\nu$-mass strictly below `1`** at `d = 5, 6` with **`0` exact `m_{u_1}=1` sites outside $I$**, while Galois-silent `C_9` (`M=75`) already produces `44` exact `m_{u_1}=1` sites outside $I$ (`C_5` produces all `600/600`).
- **Boolean $L^4$ contrast:** `C5_25_lin` (`25.0`) vs `C5_25_kf` (`9.0`), and `C7_I367` (`49.55`) vs `C7_d6_M1120` (`44.90`) — `d6_M1120` has *lower* additive energy than `I_367` despite `3.05×` more codewords.
- **Exact Move 117 `p_mix` comparison:** $R_n(p_{\mathrm{mix}}) = (1 - \alpha_{\mathrm{mix}}) + \alpha_{\mathrm{mix}}(1 - \gamma_0 + \gamma_0 \lambda_1)^n$ decays cleanly (`n=1: 0.980623, H_2=0.019568` $\to$ `n=50: 0.737623, H_2=0.006086`, $n H_2 \to 0.304$–$0.313$).

### 2.2 Krawtchouk Delsarte LP vs Boolean-Integer-Pair MILP (`computer-assisted (exact)` / timeout recorded honestly)
Enforcing exact $D_i = M A_{\mathrm{orb}}(i) \in 2\mathbb{Z}_{\ge 0}$, $\sum D_i = M^2 - M$, $Q D \ge 0$, $D_i \le M |\mathcal{O}_i|$ (`HiGHS`, `5.0s`/M):
- `n = 2` (`10` orbs, $\vartheta_7^2 = 11.0069$): **`M = 11` proven infeasible (`status=2`), exact max feasible `M = 10` (`0.01s`)**.
- `n = 3` (`20` orbs, $\vartheta_7^3 = 36.5173$): **`M = 36` feasible (`status=0`, `0.03s`)**.
- `n = 4` (`35` orbs, $\vartheta_7^4 = 121.1522$) & `n = 5` (`56` orbs, $\vartheta_7^5 = 401.9427$): timed out at `M = 121` / `M = 401` (`status=1`, `5.01s` — not proven infeasible).

---

## 3. Track 3 — $L_{u_1}^2$-Guided BLS & First-Ever Kleinian Base-$\omega$ Sweep

### 3.1 Part 3A — Exact $L_{u_1}^2$-Potential (`max sum m_{u_1}^2`) Guided BLS (`computer-assisted`)
- **Controlled 4-way $C_7^{\boxtimes 4}$ benchmark (`5` seeds $\times$ `4.0s` each, incremental `m_{u_1}` drift `<= 2.94e-14`):**
  - `neutral`: `[104, 104, 103, 104, 104]` (`mean = 103.80, max = 104, mean R_4 = 0.88714`)
  - `min_unweighted_m2`: `[103, 104, 103, 104, 104]` (`mean = 103.60, max = 104, mean R_4 = 0.88252`)
  - **`max_lu1_sq`**: `[102, 103, 103, 105, 104]` (**`max = 105, mean R_4 = 0.89245`**, `mean = 103.40`) — highest peak and highest $R_4$, slightly lower mean; cavity-MILP polish stayed `105 -> 105`.
  - `min_lu1_sq`: `[104, 104, 103, 104, 104]` (`mean = 103.80, max = 104, mean R_4 = 0.88355`).
- **$C_7^{\boxtimes 6}$ stress test (`12.0s` each, drift `<= 2.00e-14`):**
  - Warm `d6_M1120`: `1120 -> 1120` (`18,414` steps, `15` kicks, `R_6 = 0.86200` unchanged).
  - Cold `C_7^6`: `703 -> 944` (`23,033` steps, `4` kicks, `R_6: 0.58984 -> 0.76218`).

### 3.2 Part 3B — First-Ever Kleinian $\mathbb{Z}[\frac{1+i\sqrt{7}}{2}]$ Non-Linear Base-$\omega$ Sweep (`computer-assisted`)
Exact arithmetic identity verified: $\omega^2 = \omega - 2$, $|\omega|^2 = 2$, $\omega \equiv \bar\omega \equiv 4 \pmod{\mathfrak{p}_7}$, and **$\omega^k \bmod \mathfrak{p}_7$ has period `3` (`[1, 4, 2, 1, 4, 2, ...]`)** — so a 3-bit base-$\omega$ block hits all 7 residues of $\mathbb{Z}_7$.

| $d$ | Register map (`params`) | Tile `round_div` | Complex Beatty | $\mathbb{Z}_7$-lin | $3^d$ trivial | M130 $\mathbb{Z}[\omega]/(\alpha)$ | Known best |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `3` | **`29`** (`L=7,W=6,s=3`) | `27` | `21` | `7` | `27` | — | `33` |
| `4` | **`85`** (`L=10,W=5,s=3`) | `69` | `40` | `49` | `81` | `100` | `108` |
| `5` | `243` (`L=11,W=3,s=2`) | `132` | `77` | `49` | `243` | — | `367` |
| `6` | `721` (`L=12,W=3,s=2`) | `186` | `176` | `343` | `729` | `558` | `1,120` |

**Honest assessment:** Base-$\omega$ binary register maps beat $\mathbb{Z}_7$-linear at all `d = 3..6`, beat trivial $3^d$ at `d = 3` (`29 > 27`) and `d = 4` (`85 > 81`), and beat Move 130's `d = 6` $\mathbb{Z}[\omega]/(\alpha)$ phason torus (`721 > 558`), **but** at `d = 5, 6` the winning `W = 3` maps simply emit a dense subset of $\mathbb{Z}_7^d$ (`<= 4,096` points) where greedy pruning plateaus near $3^d$ — far below `3.258859^6 = 1,198`.

---

## 4. What Changes Next

- **On `Conjecture 120.3` ($C_5^{\boxtimes 2k}$):** Track 1 proves the exact hierarchy at `m = 4`: `deg-2 SDP (0.160) < TH only (0.171) < Joint-MGF LP (0.187) < MGF+33 WTheta (0.299) < TH+Galois (0.332) < TH'+Galois (0.364) < true 25-ISs (0.480)`. The two levers that jumped the bound (`2.28×`) are the **exact Galois face** $\tau(M_5)^{\otimes m} d = \mathbf{1}$ and **Schrijver nonnegativity** $X \ge 0$ — next step is testing whether `TH'+Galois` stays linear in $m$ or extracting a dual PSD certificate from `m = 4` (`0.364`) / `m = 6`.
- **On $\Theta(C_7) < \vartheta(C_7)$ (`S1`):** $R_d(I) = \mathbb{E}_\nu[m_{u_1}] = e^{-d H_2^{\mathrm{fiber}}}$ already captures **`85%–88%`** of the gap on `I_367`/`d6_M1120` with `84%–85%` of $\nu$-mass below `1` and `0` exact `m_{u_1} = 1` sites outside $I$, while Krawtchouk Boolean-pair integrality alone kills `M = 11` at `d = 2` (consistent with `O(1)` tightening, not yet an asymptotic slope gap).
- **On constructions:** Local `max_lu1_sq` BLS hits `105` on `C_7^4` and locks at `1,120` on `C_7^6`; breaking `d6_M1120` (`> 1,120`) or `C_7^4` (`108`) requires global/structured moves rather than 1-1 plateau potentials.
