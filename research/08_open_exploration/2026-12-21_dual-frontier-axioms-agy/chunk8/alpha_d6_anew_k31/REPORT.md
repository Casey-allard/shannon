# Team `Alpha-D6-Anew-K31-And-SmallK` — Chunk 8 Report: `k = 13` Rigorously Proved by `P_3` SDP, `59/232` `k = 31` Profiles Enumerated, Tight-Face Witnesses Verified

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_d6_anew_k31/`  
**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Zero compiled binaries, zero `__pycache__`, zero temp files.

---

## Executive Summary

**Overall Verdict on `a_new`:** **`OPEN`** (undefeated; NOT globally proved, NOT refuted).  
We **pushed the rigorous low-$k$ proof floor upward from $k = 12$ to $k = 13$** — **`17 / 35` sizes are now `PROVED`** ($k \in \{1, \dots, 13\} \cup \{32, 33, 34, 35\}$, plus $k \ge 36$ empty; **`k = 14..31`** remain **`OPEN`**) — AND we **rigorously proved `59 / 232` $D_7$-unique $k = 31$ layer profiles** (`304,362,559` independent sets, max `-0.168183`), tightened the upper bound across the entire open range by **`-0.129` to `-0.469`**, captured & 0-conflict-verified exact vertex lists for $k \in \{13, 26, 27, 28, 31\}$, and improved the best known $k = 13$ witness by **`+3.3126`** (`-4.376779` $\to$ `-1.064174`).

| Result | Method | Bound / Value (`pure` / `w3w5`) | Verdict |
|---|---|---|---|
| **$k = 12$** | `B_3` `P_3 + 1D + P_2` SDP (dual-residual bounded) | `RIG_UB = -0.198462` / `-0.181753` (`dv = -0.207275` vs LP `-0.105997`) | **`PROVED`** |
| **$k = 13$ (NEW!)** | `B_3` `P_3 + 1D + P_2` SDP (dual-residual bounded) | **`RIG_UB = +0.001784` / `+0.001817`** ($< \tau = +0.022992$, margin **`+0.0212`**) | **`PROVED`** |
| **$k = 14..31$** | `B_3` `P_3 + 1D + P_2` SDP + `break_26_31` hunt | SDP UB `+0.2078` ($k=14$) to `+2.9235` ($k=31$); `0` CE | **`OPEN`** |
| **$k = 31$ partial** | Exact C++ layer enum (`bnb_anew.cpp`, $\le 8\,$s/prof) | **`59 / 232`** profiles, **`304,362,559` ISs**, max `-0.168183`, `0` CE | **`OPEN`** (`59/232` **`PROVED`**) |
| **$k = 32, 33$** | Soundness check vs Chunk 7 exact enum | SDP UB `+2.8922` / `+2.7715` (vs LP `+3.3616` / `+3.2371`) | **`PROVED`** (Chunk 7) |

---

## 1. Part A — Rigorous Closure of $k = 13$ via `B_3`-Symmetric `P_3(C_7^3) + 1D + P_2(C_7^2)` SDP

### 1.1 Soundness Audit & Bug Caught
An initial `P_3` SDP prototype returned `PrimalInfeasible` at $k = 26, 31, 32, 33$. Auditing **every single constraint** directly against the exact real $k = 32$ and $k = 33$ $C_7^{\boxtimes 3}$ witnesses immediately caught two exact bugs (both fixed before trusting any bound):
1. Clarabel's `PSDTriangleConeT` requires **column-major upper-triangle `svec` with $\sqrt{2}$ off-diagonal scaling** (whereas `terwilliger_sdp.py` stores row-major `np.triu_indices` without $\sqrt{2}$).
2. The 1D $A_1$ inequalities apply **only to 1D axis-parallel lines** (`(0,0,0), (0,0,2), (0,0,3)`), not summed over all 17 orbits.

After both fixes:
- On the real $k = 32$ tight-face witness, **all 40 PSD blocks** (`M_0`, `L(1-y_0)`, `M_1`, `L(y_0)` across all 10 `B_3` irreps), `P_2(C_7^2)`, `A_ub_2pt`, `p_hat >= 0`, `phi = 1`, `ee = 0`, `M_n`, and `c_n` verified exact to `~1e-16` (`min_eig >= -1.47e-17`, `P_2 L1_dist = 0.0`).
- The fixed `A1_n` holds on **all `32,199` vectors of `pool_v5`** (`max_viol <= 1e-12`).
- Every `triple_var` entry in `terwilliger_sdp.py` has exact `|scale| == 1.0`.

### 1.2 Rigorous Dual-Residual-Bounded Proof (`k = 12, 13`)
For any dual iterate `z_proj` projected exactly into `K^*` (strictly positive eigenvalues and inequality multipliers on all certified solves — **zero projection actually triggered**!), we proved:
$$\max_{|I| = k} Q(I) \;\le\; \underbrace{b^\top z_{\mathrm{proj}} + c_{\mathrm{obj}}}_{\mathrm{dv\_proj}} \;+\; \underbrace{k\,\|\mathrm{stat}_z\|_1 + \|\mathrm{stat}_\lambda\|_\infty}_{\mathrm{err\_bnd}}$$
using the exact bounds $0 \le \hat{p}(\xi) \le k$, $|t_f(\eta_1,\eta_2,\eta_3)| = |\mathrm{Re}(\hat{x}_{\eta_1}\hat{x}_{\eta_2}\hat{x}_{\eta_3})|/k^2 \le k$, and $\lambda \in \Delta_{3185}$.

| $k$ / Mode | `dv_proj` | `minZ` (raw) | `miny` (raw) | `err_bnd` | **`RIG_UB`** | Margin below $\tau$ | Verdict |
|---|---:|---:|---:|---:|---:|---:|---|
| $k=12$ `pure` | `-0.202462` | `+8.22e-6` | `+2.48e-6` | `4.00e-3` | **`-0.198462`** | `+0.221454` | **`PROVED`** |
| $k=12$ `w3w5` | `-0.189653` | `+1.72e-5` | `+5.19e-6` | `7.90e-3` | **`-0.181753`** | `+0.204745` | **`PROVED`** |
| **$k=13$ `pure`** | **`-0.003917`** | **`+1.16e-5`** | **`+3.49e-6`** | `5.70e-3` | **`+0.001784`** | **`+0.021208`** | **`PROVED`** |
| **$k=13$ `w3w5`** | **`+0.001184`** | **`+5.65e-6`** | **`+1.69e-6`** | `6.33e-4` | **`+0.001817`** | **`+0.021175`** | **`PROVED`** |

*(An independent solve of $k=13$ `pure` at `ruiz_it=0, eq=True` also certified `RIG_UB = +0.002255 < tau`, margin `+0.020738`.)*

### 1.3 `P_3 + 1D + P_2` SDP vs Chunk 7 `d=3` LP (`pure`, `EXACT_NUMERICAL`)

| $k$ | `d=3` LP UB | `P_3 + 1D + P_2` Primal | `P_3 + 1D + P_2` Dual UB | Gain vs LP | `minZ` |
|---:|---:|---:|---:|---:|---:|
| 12 | `-0.105997` | `-0.207290` | **`-0.207275`** | `-0.1013` | `+4.18e-7` |
| **13** | `+0.118271` | `-0.010526` | **`-0.010505`** | **`-0.1288`** | `+5.30e-7` |
| 14 | `+0.346004` | `+0.207620` | **`+0.207780`** | `-0.1382` | `+3.77e-6` |
| 20 | `+1.727458` | `+1.562860` | **`+1.562879`** | `-0.1646` | `+4.22e-7` |
| 26 | `+2.659254` | `+2.439268` | **`+2.439400`** | `-0.2199` | `+3.72e-6` |
| 31 | `+3.357986` | `+2.922972` | **`+2.923541`** | **`-0.4344`** | `+1.84e-5` |
| 32 | `+3.361622` | `+2.891884` | **`+2.892180`** | **`-0.4694`** | `+1.07e-5` |
| 33 | `+3.237065` | `+2.771116` | **`+2.771473`** | **`-0.4656`** | `+1.41e-5` |

*(For $k=13$ `w3w5`, the `P_3` dual UB dropped from LP `+0.128560` to `-0.000157`.)*

### 1.4 Structural Forced-Orbit LP Bounds & `bnb_lowk.cpp`
- At $k = 13$, any hypothetical counterexample $Q_{\mathrm{pure}}(I) \ge \tau$ must satisfy **$n_{002} \in \{10, 12, \dots, 26\}$** (`ub(n_002=0)=-2.2743`, `ub(n_002=8)=-0.0202 < tau`, `ub(n_002=28)=+0.0120 < tau`), **$n_{012} \ge 8$**, **$n_{112} \ge 28$**, and **$n_{002} + n_{012} + n_{112} \ge 78$**.
- `bnb_lowk.cpp` (self-tested exact on $k=2$: `-1.335125054449`, $k=3$: `-1.702046276742`, $k=4$: `-1.513588644847`) is provided in-repo as source (binary deleted).

---

## 2. Part B — Partial Exact $k = 31$ Profile Enumeration & Counterexample Hunt

### 2.1 $k = 31$ Layer Profiles (`232` $D_7$-unique total)
- `n_10` histogram: `{0: 1, 1: 12, 2: 57, 3: 92, 4: 57, 5: 12, 6: 1}` (the unique $n_{10}=0$ profile is `(4,4,5,4,5,4,5)`).
- Axis-0-fixed `Z_2 x D_4` `d=3` LP (`k31_profiles.py`) separated profiles dramatically (`[1,1,9,1,9,1,9]` dropped to `+0.5969` vs `[4,4,4,4,5,5,5]` at `+4.4087`), though none pruned `< tau` by LP alone.
- Exact C++ layer enumeration (`bnb_anew.cpp`, $\le 8\,$s per profile, `6` threads) **rigorously proved `59 / 232` profiles** covering **`304,362,559` independent sets**, with **max `a_new_pure = -0.168183`** (on `prof 180`: `(4,6,4,6,4,3,4)`) and **zero counterexamples**. All 59 proved profiles are recorded in `results.json` (`k31_partial_exact_enumeration.proved_profiles`).

### 2.2 Multi-Threaded Counterexample Hunt (`break_26_31.cpp`) & Exact Witnesses
Across $k \in \{13, 14, 15, 16, 18, 20, 22, 24, 25, 26, 27, 28, 29, 30, 31\}$ using multi-threaded SA + Tabu + ILS + 1-for-k + 2-for-k + layer-rebuild + guided-ruin + exact 2-2 polish + `B_3` memetic crossover: **`found_ce = NO`** at every size.
- **New best $k = 13$ independent set:** **`-1.064174078218853`** (`w3w5`: `-1.056837392488548`), beating Chunk 7 `pool_v5` (`-4.376779`) by **`+3.3126`**.
- **Exact 0-conflict vertex lists captured & independently verified** in `results.json` (`verified_exact_witnesses`):
  - `k = 13`: layers `[2, 5, 2, 3, 0, 0, 1]`, `pure = -1.064174078218853`, `w3w5 = -1.056837392488548`
  - `k = 26`: layers `[7, 2, 7, 1, 4, 3, 2]`, `pure = 0.0`, `w3w5 = 0.0` (tight face)
  - `k = 27`: layers `[4, 4, 2, 7, 2, 7, 1]`, `pure = 0.0`, `w3w5 = 0.0` (tight face)
  - `k = 28`: layers `[4, 4, 3, 6, 2, 6, 3]`, `pure = 0.0`, `w3w5 = 0.0` (tight face)
  - `k = 31`: layers `[3, 7, 3, 5, 5, 3, 5]`, `pure = -0.022204696377113`, `w3w5 = -0.022320903275453`

*Structural observation:* All three $k = 26, 27, 28$ tight-face `0` witnesses share a **`M_1 - 2 - M_2` two-layer sandwich motif** (`7,2,7` at $k=26,27$; `6,2,6` at $k=28$), concentrating cross-layer pairs into the strongly positive `002/012/112` orbits at `dx = 2`.

---

## 3. Deliverables & Immediate Next Frontier
- **Files in `chunk8/alpha_d6_anew_k31/`:** `script.py`, `results.json`, `REPORT.md`, `p3_certify.py`, `certify_k13_tight.py`, `p3_probe.py`, `k31_profiles.py`, `break_26_31.cpp`, `bnb_lowk.cpp` (+ receipt JSONs `p3_audit_results.json`, `k12_k13_rigorous_cert.json`, `k13_cert_final.json`, `k31_proved_59.json`, `witnesses_captured.json`). **Zero binaries, zero `__pycache__`.**
- **Next highest-leverage step:** Add factorized **3-point physical-space cutting planes** ($T_{0,u,v} \ge 0$, $T_{0,u,v} = 0$ on edges $v - u \in E$, and 3-point $K_8$ clique-RLT) into `p3_certify.py` — only `d >= 3` returns `None` in `terwilliger_sdp.py`, so even 50–200 violated cuts can push **`k = 14`** (`+0.2078` $\to$ `< tau`) and materially compress the `k = 26..31` peak (`+2.44` to `+2.92`).
