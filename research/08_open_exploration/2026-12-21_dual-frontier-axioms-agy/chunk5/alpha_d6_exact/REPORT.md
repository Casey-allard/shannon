# Team `Alpha-D6-Exact-Close` — Chunk 5 Report: Refutation of `a_frozen` & `cand_d6`, Re-Separated `d = 6 @ vartheta` Candidate, and Exact $\mathbb{Q}(\rho)$ `B_6` `w > 64` Census

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk5/alpha_d6_exact/`  
**Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk5/alpha_d6_exact/script.py) — clean, self-contained, `-B -W error` zero-warning reproduction (`68.91 s`, exit `0`)
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk5/alpha_d6_exact/results.json) — exact `I*` refutation witness, `cand_d6` audit, `pool_v3` re-separation & `rho_max` LB, diagnostic upper bounds on `a_new`, exact $\mathbb{Q}(\rho)$ `B_1..B_8` census, `d = 6` code spectra, and LP `w > 64` bounds
- Supporting artifacts: [`c7_3_pool_v3.npz`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk5/alpha_d6_exact/c7_3_pool_v3.npz) (`31,061` unique exact $C_7^{\boxtimes 3}$ 2-point integer vectors, `+142` over chunk4's `30,919`), [`break_sa.cpp`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk5/alpha_d6_exact/break_sa.cpp), [`break_sz.cpp`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk5/alpha_d6_exact/break_sz.cpp) (all compiled binaries removed; zero `__pycache__`)
- `REPORT.md`

**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

---

## Executive Summary

| Finding | Core Result | Verdict |
|---|---|---|
| **Goal A1: Chunk 4 `a_frozen` & `cand_d6` candidates** | **BOTH decisively refuted** by explicit 0-conflict exact $C_7^{\boxtimes 3}$ independent sets. An `\|I\| = 27` witness `I*` achieves **`a_frozen @ n(I*) = +0.032360 > +0.02584209 = LP_min(d = 6 @ vartheta)`** (`+0.006518` violation, `279×` above chunk4's SA max `+0.000116`!). On `pool_v3`, `cand_d6['a_n']` achieves **`+3.646604 > +3.283030 = LP_min(d = 6 @ vartheta)`** (`+0.363574` violation). | **`REFUTED`** (explicit exact witnesses) |
| **Goal A2: Enlarged `pool_v3` & stabilized `a_new` candidate** | Merging `I*` + targeted ILS/SA sweeps (`+142` vectors $\to$ `31,061` unique exact vectors) lifts `d = 6` inner-pool LB from `3.317546` (`M >= 1333.22`) to **`3.317618` (`M >= 1333.39`)**, cutting the gap to $\vartheta^6 = 1333.51$ by **more than half (`0.29 -> 0.12`)**. Re-separation freezes on a rotated 6-rank conical candidate `a_new` (`L1 = 1.832e-05` pure / `1.830e-05` w3+w5, `samp = +0.000000`, `pseudo = +0.023864`, `LP_min = +0.022992`). | **`EXACT_NUMERICAL`** (`pool_v3` LB) / **`OPEN`** (`a_new` NOT proved!) |
| **Goal A3: Why `a_new` cannot be certified by degree $\le 3$ relaxations** | `TH'` (`B_3`-symmetric 2pt SDP) gives `+179.92`; compact McCormick LP (`0 ∈ I`, `316+316` vars) gives `+52.55`; exact `d=3` `pure_1D_P2_a33` gives `+1.53..+3.36`; and chunk4's full 10-block `P_3(C_7^3)` SDP contains `d = 6 @ vartheta` (`L1 = 1.72e-10`). Settling `a_new < +0.022992` requires either exact global IP/B&B over $\mathrm{IS}(C_7^{\boxtimes 3})$ or a stronger non-product adversarial search. | **`PROVED`** (`P_3` barrier) / **`OPEN`** (exact `max a_new`) |
| **Goal B1: Exact $\mathbb{Q}(\rho)$ `B_6` `w > 64` census + boundary theorem** | `B_6` has **`84` orbits (`83` nonzero)** vs `B_5`'s `56` (`55` nonzero). Exact $\mathbb{Q}(\rho)$ arithmetic proves **`w(3,1,1,1) = 64` identically** because $w_1(1)w_1(2)w_1(3) = 1$, resolving `chunk2/alpha_d5`'s float-rounding `8 / 3,996` to **`7` orbits / `3,036` modes strictly `> 64`** (+ `1` exact boundary orbit `(3,1,1,1)` / `960` modes with `w = 64`). Galois theorem: $w(\chi) = 2^d$ in $B_{\ge 1}$ **iff $6 \mid d$** (unique orbit $(3m,m,m,m)$). | **`PROVED`** (exact $\mathbb{Q}(\rho)$) |
| **Goal B2: `d = 6` real-code, linear-code, and `s_6(ϑ)` `w > 64` spectra** | Real nonlinear codes put **more** energy in `w > 64 (B>=1)` than `s_6(ϑ)`: **`d6_M1120`: `6.87%`**, **`d6_M1118`: `6.78%`**, `lin5xC7_M1029`: `6.65%`, `lin6_pad0_M343`: `5.85%`, **`s_6(ϑ)`: `4.81%`**, `lin6_nondeg_M343`: `3.51%`, best scanned `G5+(2,5,6)` (`M=343`): **`1.75%`**. Unlike `d = 5` (where `lin5_M343` had `0.00%`), linear codes in `d = 6` all carry positive `w > 64` energy, while the `d = 6` LP allows `0.00%..19.9%`. | **`EXACT_NUMERICAL`** |

---

## 1. Goal A — Exact Audit of `a_frozen`, `cand_d6`, and `d = 6 @ vartheta`

### 1.1 Decisive Refutation of `a_frozen` and `cand_d6['a_n']` (`REFUTED`)
In `break_sa.cpp`, adding force-insert (`1-for-k`, `k <= 3`), ILS periodic reheats, and quasi-lattice / objective-biased starts shattered chunk4's `a_frozen` on the very first run (`|I| = 27`, found independently twice across `1..33` and `20..29`):
- **Witness `I*` (`|I| = 27`, `0` conflicts verified in `script.py`):**
  - Vertex indices (`x*49 + y*7 + z`): `[121, 226, 110, 135, 186, 280, 34, 308, 107, 1, 63, 245, 29, 88, 212, 16, 126, 124, 257, 221, 240, 98, 161, 19, 292, 4, 6]`
  - Exact 17-orbit count vector (`sum = 729 = 27^2`): `[27, 26, 26, 92, 8, 14, 76, 26, 78, 24, 26, 140, 22, 26, 36, 70, 12]`
  - Axis layer counts: `x: [7, 2, 7, 2, 4, 4, 1]`, `y: [5, 3, 6, 3, 4, 4, 2]`, `z: [7, 2, 7, 0, 4, 5, 2]` (strongly non-product; concentrated on Fourier mode `(0,0,3)` with `|xhat|^2/27 = 4.8003`, where `Kh(a_frozen)[0,0,3] = +0.8086`).
  - **`a_frozen @ n(I*) = +0.032360`** vs **`LP_min(d = 6 @ vartheta) = +0.02584209`** (`pure` AND `w3+w5` identical; `LP_max = +0.801220`) $\implies$ **REFUTED by `+0.006518`**.
- **`cand_d6.npz` (`a_n`) audit:** On `c7_3_pool_v3.npz`, `max(pool_v3 @ a_cand) = +3.646604` vs **`LP_min(d = 6 @ vartheta) = +3.283030`** $\implies$ **REFUTED by `+0.363574`**.

### 1.2 Enlarged `c7_3_pool_v3.npz` & Re-Separated Candidate `a_new` (`OPEN`)
Iterating `min_l1_mode` with `break_sa` (plus `break_sz.cpp` soft-penalty sweeps across `k = 28..33`, which fixed a blind spot in `break_facet.cpp`/`break_sa.cpp` where random greedy starts skipped `k >= 30`) grew the verified pool from `30,919` to **`31,061` unique vectors** (`+142` new exact vectors):
- **`d = 6` inner-pool `rho_max` lower bound:** `3.317546` (`M >= 1333.22`) $\to$ **`3.317618` (`M >= 1333.39`)** — less than `0.12` below $\vartheta^6 = 1333.512$!
- **Stabilized separating vector `a_new` (`pure` and `w3+w5` virtually identical):**
  `a_new = [-1.0, 0.332437, -0.192366, 0.158270, -0.084728, -0.043272, 0.036457, -0.043097, 0.090477, -0.034864, -0.015240, 0.017869, -0.026562, 0.024352, -0.011903, 0.007345, -0.002465]`
  - `pure`: `L1 = 1.831640e-05`, `pool_max = +0.000000`, `pseudo_val = +0.023864`, `LP_min = +0.022992`
  - `w3+w5`: `L1 = 1.829696e-05`, `pool_max = +0.000000`, `pseudo_val = +0.023856`
  - Tight face on `pool_v3` (`|val| < 1e-4`): **`7` vectors, matrix rank `6`** (`k = 0`, `k = 26`, `k = 27` (`I*`), `k = 28`, and three distinct `k = 32` vectors).
  - Exact size-by-size `break_sa` + `break_sz` maxima (`a_new` slightly rounded in sweeps): `k=19: -0.145`, `k=22: -0.084`, `k=25: -0.050`, `k=26: +0.000`, `k=27: +0.000`, `k=28: -2.4e-7`, `k=29: -0.026`, `k=31: -0.022`, `k=32: -4.0e-8`, `k=33: -0.105` (note `break_sz` at `k=30` only reached `-0.112` vs pool's `-0.049`, illustrating narrow basins remain possible at high `k`).
- **Diagnostic upper bounds on $\max_{\emptyset \neq I \in \mathrm{IS}(C_7^3)} a_{\text{new}} \cdot n(I)$ (explaining why `a_new` stays `OPEN`):**
  - Fourier spectrum of `a_new`: `Kh_max = +2.696`, `Kh_min = -3.885`, positive on **only `6` $B_3$-orbits** (`73/343` frequencies): `(0,0,0), (0,0,1), (0,0,3), (0,1,1), (0,1,3), (1,1,3)`.
  - `TH'` (`B_3`-symmetric 2pt SDP cone, `n_0 <= 33`, `sum n <= 33 n_0`): **`+179.92`**
  - Compact McCormick LP root (`0 ∈ I`, `316` binary + `316` continuous, exact cube+slab+tube bounds `L_u in [-1.21,-1.02]`, `U_u in [+2.29,+2.60]`): **`+52.55`**
  - Exact `d = 3` `pure_1D_P2_a33` LP: `M=19: +1.527`, `M=22: +2.062`, `M=25: +2.518`, `M=27: +2.803`, `M=32: +3.362`, `M=33: +3.237`
  - Full 10-block `P_3(C_7^3)` SDP (chunk4): contains `d = 6 @ vartheta` (`L1 = 1.72e-10`), so **no degree $\le 3$ Lasserre SDP** can prove `a_new < +0.022992`.
- **Verdict:** **`a_new` is `OPEN` (NOT proved)**; `d = 6 @ vartheta` remains unresolved inside $\mathcal{P}_2(C_7^{\boxtimes 3})$ with a rapidly shrinking inner-pool gap (`M >= 1333.39 / 1333.51`).

*(Structured product/periodic checks: `{0,2,4}^3` scores `-3.292 / -3.277`, `s10 x {0,2,4}` scores `-3.067 / -3.037`, best shifted `s10(z=0)+s10(z=2)` scores `-1.433 / -1.371`, `s7 x {0,2,4}` scores `-10.232 / -10.340` — confirming the extremal basin is genuinely non-product.)*

---

## 2. Goal B — Exact $\mathbb{Q}(\rho)$ `B_6` `w > 64` Orbit Census & `d = 6` Spectra

### 2.1 Exact $\mathbb{Q}(\rho)$ Boundary Theorem & `B_1..B_8` Orbit Census (`PROVED`)
Using `Alpha-Audit`'s exact cubic field $\mathbb{Q}(\rho)$ ($\rho = 2\cos(\pi/7)$), with $w_1(k) = 2 + 2\cos(2\pi k/7)$:
$$w_1(1)\,w_1(2)\,w_1(3) = 1 \quad\text{identically in }\mathbb{Q}(\rho), \qquad\text{so}\quad w(3,1,1,1) = 4^3 \cdot 1 = 64.$$
Since $\operatorname{Gal}(\mathbb{Q}(\rho)/\mathbb{Q}) \cong \mathbb{Z}_3$ permutes $\{w_1(1), w_1(2), w_1(3)\}$ transitively, a mode weight $w(o) = 4^{o_0} w_1(1)^{o_1} w_1(2)^{o_2} w_1(3)^{o_3}$ is rational **iff** $o_1 = o_2 = o_3 = m$, yielding $w(o) = 2^{2d - 6m}$. Therefore:
> **Exact Theorem (`PROVED`):** An orbit in $B_{\ge 1}$ satisfies $w(\chi) = 2^d$ **if and only if $6 \mid d$**, with unique boundary orbit $(3m, m, m, m)$.

*(Resolution of `chunk2/alpha_d5/REPORT.md` L104: float64 evaluated $w(3,1,1,1) = 64 + 5.68 \times 10^{-14}$, counting it as an 8th orbit (`3,996` modes). The exact count in $\mathbb{Q}(\rho)$ is **`7` orbits / `3,036` modes strictly `> 64`**, plus **`1` boundary orbit `(3,1,1,1)` / `960` modes with $w = 64$ exactly**.)*

| $d$ | Total `B_d` orbits (nz) | `B>=1` `w > 2^d` orbits / modes | `B>=1` `w = 2^d` orbits / modes | `B_0` `w > 2^d` orbits / modes |
|---:|---:|---:|---:|---:|
| 1 | `4` (`3`) | `0 / 0` | `0 / 0` | `1 / 2` |
| 2 | `10` (`9`) | `0 / 0` | `0 / 0` | `4 / 20` |
| 3 | `20` (`19`) | `0 / 0` | `0 / 0` | `7 / 92` |
| 4 | `35` (`34`) | `0 / 0` | `0 / 0` | `11 / 512` |
| 5 | `56` (`55`) | **`3 / 330`** | `0 / 0` | `17 / 2,852` |
| **6** | **`84` (`83`)** | **`7 / 3,036`** (`2.58%` of nz) | **`1 / 960`** (`(3,1,1,1)`) | `23 / 14,024` |
| 7 | `120` (`119`) | `12 / 45,654` | `0 / 0` | `30 / 71,276` |
| 8 | `165` (`164`) | `19 / 374,352` | `0 / 0` | `38 / 371,168` |

The 7 strictly positive `B_6` (`B >= 1`, `w > 64`) orbits: `(5,0,0,1)` (`12`, `w=202.82`, `3.169×`), `(4,1,0,1)` (`120`, `164.63`, `2.572×`), `(3,2,0,1)` (`480`, `133.64`, `2.088×`), `(2,3,0,1)` (`960`, `108.48`, `1.695×`), `(1,4,0,1)` (`960`, `88.06`, `1.376×`), `(4,0,1,1)` (`120`, `78.84`, `1.232×`), `(0,5,0,1)` (`384`, `71.48`, `1.117×`).

### 2.2 `d = 6` Real-Code, Linear-Code, and `s_6(ϑ)` Fourier Energy Spectra

*(All codes verified 0-conflict in $C_7^{\boxtimes 6}$. `s_5(ϑ)` cross-checked against `chunk2/alpha_d5`: `w > 32 = 0.03704`.)*

| Code / Moment | $M$ | `b0` | `b1` | `b2` | `b3` | `b4` | `b5` | `b6` | **`w > 64` (`B>=1`)** | `w = 64` (`B>=1`) | `w > 64` (all) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `d6_M1118` | `1118` | `0.04590` | `0.37207` | `0.34655` | `0.17100` | `0.05078` | `0.01297` | `0.00074` | **`0.06777`** | `0.00804` | `0.09989` |
| `d6_M1120` | `1120` | `0.04530` | `0.37104` | `0.35022` | `0.17010` | `0.04968` | `0.01296` | `0.00069` | **`0.06870`** | `0.00791` | `0.10001` |
| `lin5xC7_M1029` | `1029` | `0.06600` | `0.32582` | `0.34448` | `0.16313` | `0.08078` | `0.01980` | `0.00000` | `0.06646` | `0.00000` | `0.12873` |
| `lin6_pad0_M343` | `343` | `0.09942` | `0.39181` | `0.28655` | `0.14620` | `0.06433` | `0.01170` | `0.00000` | `0.05848` | `0.00000` | `0.13450` |
| `lin6_nondeg_M343` | `343` | `0.11111` | `0.37427` | `0.27485` | `0.16959` | `0.06433` | `0.00585` | `0.00000` | `0.03509` | `0.00000` | `0.13450` |
| `lin6_best_c6_256_M343` | `343` | `0.11696` | `0.35088` | `0.30994` | `0.14620` | `0.07018` | `0.00585` | `0.00000` | **`0.01754`** | `0.01754` | `0.11696` |
| `s_6(ϑ)` | `1333.51` | `0.00000` | `0.59359` | `0.09428` | `0.27428` | `0.02576` | `0.01173` | `0.00036` | **`0.04806`** | `0.01520` | `0.04806` |

*(Here `G5 = [[1,0,0,1,2],[0,1,0,1,4],[0,0,1,3,1]]`; scanning all `342` nonzero 6th-column extensions `c6 ∈ F_7^3` gives `w > 64 (B>=1) ∈ [0.01754, 0.05848]`, min at `c6=(2,5,6)`, max at `c6=(2,4,1)`. Note $M = 343 = 7^3$ is the exact maximum size of any $\mathbb{F}_7$-linear code in $C_7^{\boxtimes 6}$ since $7^4 = 2401 > \vartheta(C_7)^6$.)*

**`d = 6` LP (`1D + P_2 + a33`) `w > 64 (B>=1)` bounds:** `M1120`: `[0.00000, 0.19852]` (`b0=0.07028` at min); `3.250`: `[0.00000, 0.19926]` (`b0=0.12403`); `3.300`: `[0.00000, 0.19500]` (`b0=0.05467`); `vartheta`: `[0.00000, 0.16933]` (`b0=0.00000`).

**Key spectral contrast `d = 5` vs `d = 6`:** At `d = 5`, `lin5_M343` put `0.00%` in `w > 32` while `d5_M367` put `1.77%` and `s_5(ϑ)` put `3.70%`. At `d = 6`, the best nonlinear codes (`d6_M1120`: **`6.87%`**, `d6_M1118`: **`6.78%`**) actually **exceed** `s_6(ϑ)` (`4.81%`), and every scanned `M = 343` linear code carries positive `w > 64 (B>=1)` energy (`1.75%..5.85%`).
