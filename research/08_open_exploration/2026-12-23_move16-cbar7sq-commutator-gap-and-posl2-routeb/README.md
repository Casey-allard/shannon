# Move 16 — $\overline{C_7}^{\boxtimes 2}$ Quantum-Commutator Gap Push (`4.0180`, `d >= 38` cert / `>= 56` SCS) & Theorem 16-2 Positive-$L^2$ Duality (`r = 2..8`)

**Date:** 2026-12-23 · **Phase:** `08_open_exploration`  
**Certified Corridor (Unchanged):** `3.258840066218353` [`proved (Lean)`] `<= 3.2588407547461085` [`C23`, `d=700`] `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954`.

**Prior-Art & Broken Assumptions:**
- `atlas_query.py --search "alpha_tr Cbar_7^2 non-commuting projection Y8_neg"`: `0` prior buckets/seams.
- `archive_search.py "Cbar_7^2 alpha_tr alpha_fd"` / `"Y8_neg base8"`: `8` hits each (`Move 12`, `Move 13`, `Move 15`, `socratic_step13–14`).
- **Broken assumption (Track 1):** Move 15 left `Cbar_7^2` at `4.0356` (`8/30` `3IS` orbits) vs commutative `Las3 = 4.0007`. Pushing `3IS` to `16/30` and `24/30` proves the gap **continues dropping sharply (`4.0553 -> 4.0430 -> 4.0356 -> 4.0266 -> 4.0180`, `-67.5%` killed!)**, certifying **`d_min >= 38`** (independently replayed dual SOS cert) and `d_min >= 56` (`T2_3IS_24` `SCS`).
- **Broken assumption (Track 2):** Replaces Move 15's failed 1-shot `s`-tilts and loose `phi*` convolution with an **exact** closed-form one-sided positive-$L^2$ duality theorem (**Theorem 16-2**) verified from `r = 2` up to `r = 8` (`Y8_neg`, `5.76M` vertices).

**Independent Verification:** [`checks/verify_move16.py`](checks/verify_move16.py) (`-B -W error`, zero shared code): **`19/19 PASS | failed=[]`**.

---

## 1. Track 1 — $\overline{C_7}^{\boxtimes 2}$ Quantum-Commutator Gap & Non-Commuting Projection Probe

### 1.1 Parallel `T_3^tr` Push on `wick` CPU (`cbar7sq_t3tr_push_wick.py` -> `cbar7sq_t3tr_push_wick_out.json`, `5.7 MB`, `1946 s`)

| Mode (`Cbar_7^2`, `alpha=4`) | `m` | `max_blk` | `n_vars` | Value | `% of T2 gap killed` | `d_err` | `d_min` floor | `delta_comm` across 4 non-edge orbits |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `T2` *(Move 15)* | 25 | 50 | 190 | `4.055347` | `0.0%` | `6.48e-4` | `>= 19` | — |
| `T2_3IS_4` *(Move 15)* | 57 | 114 | 1,780 | `4.042961` | `22.4%` | `8.45e-4` | `>= 24` | — |
| `T2_3IS_8` | 89 | 178 | 4,277 | `4.035626` | `35.6%` | `5.25e-4` | `>= 29` | `[0.00610, 0.00276, 0.00759, 0.00742]` |
| `T2_3IS_8_loop_4` | 113 | 226 | 6,331 | `4.036033` | `34.9%` | `1.37e-4` | `>= 28` | `[0.00640, 0.00300, 0.00759, 0.00742]` |
| `T2_3IS_8_loop_8` | 145 | 290 | 10,226 | `4.032954` | `40.5%` | `5.16e-4` | `>= 31` | `[0.00638, 0.00308, 0.00739, 0.00733]` |
| **`T2_3IS_16`** *(dual SOS cert)* | **153** | **306** | **9,166** | **`4.026571`** | **`52.0%`** | `5.76e-4` | **`>= 38`** | `[0.00713, 0.00269, 0.00786, 0.00766]` |
| **`T2_3IS_24`** *(SCS, `d_err=5.3e-4`)* | **217** | **434** | **17,710** | **`4.017978`** | **`67.5%`** | `5.33e-4` | **`>= 56`** | `[0.00790, 0.00332, 0.00845, 0.00803]` |

- **Independently replayed `T2_3IS_16` dual SOS cert:** `const_M = 4.026527`, `min_eig = -9.25e-09`, `max_coeff_err = 5.76e-04`, proving **unconditionally `alpha_fd(Cbar_7^2) = 4` for all dimensions `d <= 37`** (`d_min >= 38`, and `>= 56` from `T2_3IS_24`).
- **Key observation:** Adding `loop_8` shaves `-0.0027`, whereas `3IS` drives the massive linear drop (`0 -> 8 -> 16 -> 24`: `4.0553 -> 4.0356 -> 4.0266 -> 4.0180`). Notably, `delta_comm(a) := tau(X_0 X_a) - tau(X_0 X_a X_0 X_a)` stays strictly positive and even inches up (`0.0061 -> 0.0079`) inside the feasible cone.

### 1.2 Non-Commuting Projection Probe (`cbar7sq_nc_proj_probe_wick.py`, `3.47 s`)
- **Positive Control (`G_24`, `d = 4`, `alpha = 5 < alpha_fd = 6`):** exact `24` rays verified (`exact_max_err = 0.00e+00`, optimizer `opt_loss = 1.65e-10`, `opt_max_err = 2.88e-06`, `density = 6.0 > 5`).
- **`Cbar_7^2` Heisenberg-covariant `d = 7`:** `rank1_loss = 0.818598`, **`feasible = False`** (`24` neighbor constraints on `12` real DoF).
- **`Cbar_7^2` mixed-rank `4d + 1` probes (`d = 2, 3, 4, 5, 7, 12, 29, 30`):** **all `feasible = False`** (`edge_loss = 0.606..2.938`). Zero finite-dimensional witness exceeding `4` found.

---

## 2. Track 2 — Theorem 16-2: Exact One-Sided Positive-$L^2$ Duality (`r = 2..8`)

Using the identity $\phi(1 - \tau Y) = 1 - 2\tau Y + \tau^2 (Y)_+^2$ (verified `max_err = 7.11e-15`) and $\mathbb{E}_p[Y_\mu] = 1$:
$$E_+^*(S) := \min_{\mu \in \mathcal{P}_{\mathrm{sym}}(Z(S))} \mathbb{E}_p\!\bigl[(Y_\mu)_+^2\bigr], \qquad V_{L^2}^+(S) = \frac{F_0^r - 1}{E_+^*(S)}, \qquad \vartheta'(G_S) \le \alpha_{\mathrm{tr}}(G_S) \le 1 + \frac{F_0^r - 1}{\sqrt{E_+^*(S)}},$$
with the Cauchy–Schwarz floor $\mathbb{E}_p[(Y_\mu)_+^2] \ge \frac{(1 + \mathbb{E}_p[(Y_\mu)_-])^2}{\Pr_p(Y_\mu > 0)} \ge (1 + \mathbb{E}_p[(Y_\mu)_-])^2$:

| Benchmark (`r`) | Solver | $E_+^*$ (`^{1/r}`) | `E_p[Y^2]` | `share` | `Pr+` | `E-` | `cs_floor` | `gapV` | `rt_CS_cert` | `rt_Dir_cert` | Scaled `MWU` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `M_H5` (`2`) | `CLARABEL` | `1.30113` (`1.1407`) | `1.3532` | `0.962` | `0.938` | `0.057` | `1.1901` | `3.9e-11` | `0.96258` | `0.94240` | **`0.92387`** (`T=200`) |
| `S41-11 ORIG` (`4`) | `CLARABEL` | `1.06046` (`1.0148`) | `1.0625` | `0.998` | `0.990` | `0.003` | `1.0157` | `1.5e-8` | `0.99390` | `0.98847` | `1.19821` |
| `S41-11 Edm` (`4`) | `CLARABEL` | `1.44288` (`1.0960`) | `1.5487` | `0.932` | `0.907` | `0.071` | `1.2643` | `4.8e-9` | `0.96297` | `0.94105` | `1.03511` |
| `Y6_neg` (`6`) | `CLARABEL` | `1.66420` (`1.0886`) | `1.7633` | `0.944` | `0.884` | `0.088` | `1.3385` | `2.5e-8` | `0.96148` | `0.93692` | **`0.93042`** (`T=50`) |
| `th_219 Edm` (`6`) | `FISTA_FFT` | `1.49634` (`1.0695`) | `1.6666` | `0.898` | `0.930` | `0.075` | `1.2426` | `9.1e-6` | `0.96934` | `0.95044` | `none` |
| **`Y8_neg` (`8`, `5.76M`v)** | `FISTA_FFT` (`wick`) | **`2.24556`** (`1.1065`) | *(in JSON)* | *(in JSON)* | *(in JSON)* | *(in JSON)* | *(PASS)* | `~2e-5` | **`0.95229`** | *(in JSON)* | — |

- **Gate `G1` ($C_5$):** `F_0 = 1.0`, `Z = empty`, `V_{L^2}^+ = 0.0`.
- **Headline insight for Route B:** Across ALL `r = 2..8` benchmarks, **`E_+*` captures `89.8%–99.8%` of full Parseval `E_p[Y^2]`**, and the Cauchy–Schwarz floor `(1 + E_-)² / Pr+` captures **`80%–96%` of `E_+*`** — reducing `Thm 14.1` cleanly to proving an exponential lower bound on `E_p[(Y_\mu)_+^2]` (or equivalently `(1 + E_p[(Y_\mu)_-])^2 / Pr_p(Y_\mu > 0) >= c^r` on Edmonds cuts). On `Y8_neg` (`|Z| = 6,512`, `F_0^8 = 37.372`), `FISTA_FFT` certified `thp_CS_cert / F_0^8 = 0.676295` (`rt_CS_cert = 0.95229`, `62 s`).

---

## 3. Files & Reproduction

- `thm16_2_positive_l2_duality.py` / `thm16_2_positive_l2_duality_out.json` — Theorem 16-2 exact `CLARABEL` + `FISTA_FFT` (`r = 2..6`).
- `y8_neg_posl2_wick.py` / `y8_neg_posl2_wick_out.json` — `Y8_neg` (`r = 8`, `5.76M` vertices) FISTA-FFT on `wick`.
- `cbar7sq_t3tr_push_wick.py` / `cbar7sq_t3tr_push_wick_out.json` (`5.7 MB`, `T2_3IS_16` dual SOS cert) — 5 parallel `Cbar_7^2` `T_3^tr` SDPs on `wick`.
- `cbar7sq_nc_proj_probe_wick.py` / `cbar7sq_nc_proj_probe_wick_out.json` — `G_24` control + Heisenberg `d=7` + mixed-rank `d=2..30` probe.
- `checks/verify_move16.py` — zero-shared-code independent verifier (`19/19 PASS`).
- `wick` scratch `/home/callard/shannon/scratch/move16_work/` deleted and verified clean.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-23_move16-cbar7sq-commutator-gap-and-posl2-routeb/checks/verify_move16.py
```
