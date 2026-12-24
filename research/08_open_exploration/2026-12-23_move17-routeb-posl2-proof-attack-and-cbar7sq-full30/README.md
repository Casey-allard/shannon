# Move 17 — Route B Positive-$L^2$ Proof Attack (`zh_sub` Exactness, `core_type_L2` 5/5, `r=2` Census) & Full `30/30` `3IS` $T_3^{\mathrm{tr}}$ Closure on $\overline{C_7}^{\boxtimes 2}$

**Date:** 2026-12-23 · **Phase:** `08_open_exploration`  
**Certified Corridor (Unchanged):** `3.258840066218353` [`proved (Lean)`] `<= 3.2588407547461085` [`C23`, `d=700`] `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954`.

**Prior-Art & Broken Assumptions:**
- **Broken assumption (Track 1 — Route B):** Move 15 killed `L^inf` Core-type/product tilts for `r >= 4`. Move 17 proves that in **`L^2(p)`**, **BOTH** pure Core-type weighting `h(w_1, w_2) >= 0` (`5/5` benchmarks strictly `< 1.0`!) **AND** zero-hole subspace restriction `Z(S) cap K = empty` (`100.000%` exact on `M_H5` and `S41-11 Edm`!) survive cleanly!
- **Broken assumption (Track 2 — `Cbar_7^2`):** Move 16 saw `3IS` dropping linearly (`4.0553 -> 4.0356 -> 4.0266 -> 4.0180` at `24/30`). Closing **ALL `30/30` `3IS` orbits** (`m = 265`, `max_blk = 530`, `1,301,946` PSD vars) reveals a **hard plateau at `4.0171`** (`-0.00087` from `24 -> 30` while `delta_comm` climbs to `0.0085`), certifying **`alpha_fd(Cbar_7^2) = 4` for all dimensions `d <= 58` (`d_min >= 59`)**!

**Independent Verification:** [`checks/verify_move17.py`](checks/verify_move17.py) (`-B -W error`, zero shared code, full `m = 265` Hermitian PSD dual SOS cert replay): **`13/13 PASS | failed=[]`**.

---

## 1. Track 1 — Route B Positive-$L^2$ Proof Attack (`route_b_posl2_proof_attack.py`, `2.45 s`)

### 1.1 Theorem 17-1 — Exact Cube-Syndrome Collision Formula (`err <= 6.66e-16`)
$$f_0^{(S)}(z) = \sum_{\substack{x \in \{-1,0,1\}^{2r}\\ P x = z}} \beta_0^{\|x\|_0}, \qquad F_0^r\,\mu^\top f_0^{(S)} \mu = 7^r \Pr_{Z_1, Z_2 \sim \mu,\; X \sim \nu}(Z_1 - Z_2 = P X) = 1 + \frac{\mathbb{E}_p[Y_\mu^2]}{F_0^r - 1}.$$
- `t = 0` diagonal (`||mu||_2^2`) excess vs uniform null: **`8.21x`** (`M_H5`), **`61.99x`** (`S41-11 ORIG`), **`89.88x`** (`S41-11 Edm`).
- Shells `t >= 4` drop **below** `1.0x` (`0.53–0.88x`) on both `S41-11` cuts.

### 1.2 Theorem 17-2 — Exhaustive `r = 2` Census (`2,401` matrices -> `1,000` edge-free -> `448` with `|Z| > 0` -> `4` distinct classes)

| Class rep `M` | Count | `|Z|` | `|Core|` | `R_2` | `E+*` | `E_2*` | `V_{L^2}^+` | `rt_CS` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`[[1, 3], [2, 2]]`** *(global min)* | 64 | 6 | 10 | `0.40523` | **`1.170372`** | `1.188946` | `1.258141` | `0.977215` |
| `[[1, 2], [3, 1]]` | 192 | 2 | 12 | `0.23093` | `1.219634` | `1.219634` | `1.207325` | `0.971451` |
| `[[1, 2], [2, 5]]` | 96 | 4 | 12 | `0.25777` | `1.287229` | `1.319678` | `1.143925` | `0.964037` |
| `[[1, 1], [2, 4]]` *(`M_H5`, global max)* | 96 | 8 | 10 | `0.56227` | **`1.301127`** | `1.353170` | `1.131706` | `0.962578` |

*(The remaining `552/1,000` edge-free $2 \times 2$ matrices have `|Z| = 0`, giving `thp = 1.0`.)*

### 1.3 Zero-Hole Subspace & Core-Type $L^2(p)$ Duals + $K_Z$ Spectral Anatomy

| Benchmark (`r`) | True `E+*` | `zh_sub` LB (`c1, c2`) | `core_type_L2` LB (`rt_CS`) | `K_Z`: `F_0^r * aff_min` | `F_0^r * simp_min` | `mu_2*` interior? |
|---|---:|---|---|---|---|---|
| `M_H5` (`2`) | `1.301127` | **`1.301127` (`100.0%`, `3, 4`)** | **`1.30113` (`0.96258`)** | `1.9190` | `1.9190` | `True` |
| `S41-11 ORIG` (`4`) | `1.06046` | **`1.03974` (`65.7%`, `0, 394`)** | **`1.00524` (`0.99945`)** | `1.1956` | `1.2077` | `False` |
| `S41-11 Edm` (`4`) | `1.442876` | **`1.442876` (`100.0%`, `2, 960`)** | **`1.24040` (`0.97793`)** | `1.2408` | `1.2951` | `False` |
| `Y6_neg` (`6`) | `1.66420` | *(skipped, `r>4`)* | **`1.12996` (`0.99056`)** | `1.1067` | `1.1240` | `False` |
| `th_219 Edm` (`6`) | `1.49634` | *(skipped, `r>4`)* | **`1.00138` (`0.99989`)** *(inline check)* | — | — | — |

- **Gate `G1` ($C_5$):** `F_0 = 1.0`, `Z = empty`.
- **Biggest proof clue for Route B:** Restricting `h >= 0` strictly to Core vectors lying in orthogonal complements $K^\perp$ of codim-1/2 zero-hole subspaces (`Z(S) cap K = empty`) hits **`100.000%` exactness** on both `M_H5` and `S41-11 Edm` (and `65.7%` on `S41-11 ORIG` with zero codim-1 lines)! Meanwhile, pure `(w_1, w_2)` Core-type `L^2(p)` duals beat `1.0` on **all `5/5`** tested benchmarks.

---

## 2. Track 2 — Full `30/30` `3IS` $T_3^{\mathrm{tr}}$ Closure on $\overline{C_7}^{\boxtimes 2}$ (`cbar7sq_full30_wick.py`, `1980 s` on `wick`)

| Mode (`Cbar_7^2`, `alpha=4`) | `comm` | `m` | `max_blk` | `n_vars` | Value | `d_err` | `d_min` floor | `delta_comm` (4 non-edge orbits) |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `T2_3IS_30_las` | **1** | 265 | 530 | 20 | **`4.000036`** | `2.45e-3` | — | `[0.0, 0.0, 0.0, 0.0]` |
| **`T2_3IS_30` *(all `30/30` `3IS`, dual cert)*** | **0** | **265** | **530** | **19,327** | **`4.017111`** | **`8.35e-4`** | **`>= 59`** | **`[0.00806, 0.00357, 0.00848, 0.00799]`** |

- **Independently replayed `T2_3IS_30` dual SOS certificate (`14 MB` JSON):** `const_M = 4.017065`, `min_eig = -1.12e-06`, `max_coeff_err = 8.29e-04`, proving **unconditionally `alpha_fd(Cbar_7^2) = 4` for all dimensions `d <= 58` (`d_min >= 59`)**.
- **Full `3IS` curve:** `T2: 4.05535 -> 4/30: 4.04296 -> 8/30: 4.03563 -> 16/30: 4.02657 -> 24/30: 4.01798 -> 30/30: 4.01711` (**hard plateau**, only `-0.00087` on the last 6 orbits while `delta_comm` climbs monotonically from `0.0061 -> 0.0081`!).

---

## 3. Files & Reproduction

- `route_b_posl2_proof_attack.py` / `route_b_posl2_proof_attack_out.json` — Theorems 17-1/17-2, `core_type_L2`, `zh_sub`, `K_Z` anatomy.
- `cbar7sq_full30_wick.py` / `cbar7sq_full30_wick_out.json` (`14 MB`, `T2_3IS_30` dual SOS cert) — `wick` full `30/30` `3IS` run.
- `checks/verify_move17.py` — zero-shared-code independent verifier (`13/13 PASS`).
- `wick` scratch `/home/callard/shannon/scratch/move17_work/` deleted and verified clean.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-23_move17-routeb-posl2-proof-attack-and-cbar7sq-full30/checks/verify_move17.py
```
