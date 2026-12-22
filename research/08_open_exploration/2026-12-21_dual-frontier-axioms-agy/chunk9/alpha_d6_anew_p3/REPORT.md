# Team `Alpha-D6-Anew-Factorized-P3` — Chunk 9 Report: `k = 14` Rigorously Proved, Clean `Solved` `k = 13`, Massive `k = 15..33` Compression via Factorized 3-Point & Conditioned `P_2(C_7^2)` Slab Cuts

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3/`  
**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Zero compiled binaries, zero `__pycache__`, zero iCloud `* 2.*`, zero temp files.

---

## Executive Summary

**Overall Verdict on `a_new`:** **`OPEN`** (undefeated; NOT globally proved, NOT refuted).  
We **pushed the rigorous low-$k$ proof floor upward from $k = 13$ to $k = 14$** — **`18 / 35` sizes are now `PROVED`** ($k \in \{1, \dots, 14\} \cup \{32, 33, 34, 35\}$, plus $k \ge 36$ empty; **`k = 15..31`** remain **`OPEN`**) — AND we obtained **clean `Solved` Clarabel certificates for $k = 13$ (`pure` & `w3w5`)** (cutting `err_bnd` by **388×** vs Chunk 8), **built & witness-audited the exact 564-orbit physical 3-point map $S_{\mathrm{map}}$ + 12 unique 3-point cut families + 8 conditioned $P_2(C_7^2)$ 2-layer slab / 1-layer slice convex-hull maps**, and **compressed the entire range $k = 13..33$ by `-0.230` to `-0.435` vs Ruiz-10 base (`-0.417` to `-0.712` vs `d=3` LP)**.

| Milestone | Method | `pure` / `w3w5` `RIG_UB` (vs $\tau = +0.022992203$) | Verdict |
|---|---|---|---|
| **$k = 13$ base** | Symmetric Ruiz-10 + cost scaling (`tol=1e-7, eq=False`) | **`-0.010708` / `-0.002308`** (**`Solved`**, `err = 1.47e-5 / 1.49e-5`) | **`PROVED`** |
| **$k = 13$ full** | `P_3 + 3pt + conditioned slab-P_2` | **`-0.298963` / `-0.294367`** (margins `+0.3220` / `+0.3174`) | **`PROVED`** |
| **$k = 14$ (NEW!)** | `P_3 + 3pt` (active-set) | **`+0.005462` / `+0.012902`** (margins `+0.0175` / `+0.0101`) | **`PROVED`** |
| **$k = 14$ (NEW!)** | `P_3 + 3pt + conditioned slab-P_2` | **`-0.087631` / `-0.079902`** (margins **`+0.1106` / `+0.1029`**) | **`PROVED`** |
| **$k = 15..31$** | `P_3 + 3pt + conditioned slab-P_2` | `+0.1328` ($k=15$) to `+2.6817` ($k=31$) | **`OPEN`** |
| **$k = 31$ profiles** | $Z_2 \times D_4$ coupled to $B_3$ `P_3 + 3pt + slab-P_2` | `0 / 5` lowest truly `OPEN` (of 173) pruned (`-0.64` to `-0.98` vs LP) | **`OPEN`** |

---

## 1. Symmetric Ruiz-10 Equilibration & Clean `Solved` `k = 13`

In `p3_solver.py` (`ruiz_scale_sym`), we implemented symmetric PSD-congruence Ruiz-10 equilibration (`D_b M_b D_b ≽ 0`) paired with objective cost scaling (`cost_scale=True`, `equilibrate_enable=False`, `iterative_refinement_enable=True`, `tol=1e-7`, `max_iter=300`). Every dual-residual receipt uses strictly positive raw duals (`n_proj_lin = 0`, `n_proj_blk = 0`) and:
$$\max_{|I|=k} Q(I) \;\le\; b^\top z_{\mathrm{proj}} + c_{\mathrm{obj}} + k\,\|\mathrm{stat}_z\|_1 + \|\mathrm{stat}_\lambda\|_\infty = \mathrm{RIG\_UB}.$$

| $k=13$ Mode | Chunk 8 Status / `RIG_UB` | Chunk 9 Status / `RIG_UB` | `err_bnd` | `minZ_raw` | `miny_raw` | `iters` / Time |
|---|---|---:|---:|---:|---:|---:|
| **`pure`** | `AlmostSolved` / `+0.001784` | **`Solved` / `-0.010708`** | **`1.47e-5`** (`388×` tighter) | `+3.72e-8` | `+1.11e-8` | `31` / `31.3s` |
| **`w3w5`** | `NumericalError` / `+0.001817` | **`Solved` / `-0.002308`** | **`1.49e-5`** (`42×` tighter) | `+3.76e-8` | `+1.12e-8` | `31` / `31.0s` |

---

## 2. Exact Physical 3-Point Map, Cut Families & Mandatory Witness Audits

For $C_7^{\boxtimes 3}$ (`eff_only=False`), the `B_3`-symmetric Fourier formulation has `n_vars = 563` (`19` 2-pt + `544` 3-pt) and **`564` total physical 3-point orbits**: `{'diag0': 1, 'diag2': 19, 'edge': 138, 'indep': 406}`.

`p3_phys_tools.py` builds the exact `564 × 563` inverse-DFT map `S_map` (`s(0,u,v) = T_{0,u,v}/c = S_map @ z + s_const`) in **`0.4–0.7s`**, and `slab_p2_cuts.py` builds **8 exact $x_0$-conditioned 2D pair maps** (`lay_a0..lay_a3`, `slab_a0..slab_a3` in `0.08s`) whose images lie in $\mathrm{conv}(V_7) = P_2(C_7^{\boxtimes 2})$ (and in $\mathrm{conv}(V_7 \cap \{|J|\ge 1\})$ for `lay_a0, slab_a0`), separated with zero extra SDP variables via 9-variable HiGHS LPs.

- **Deduplication catch:** `k8_off_ly` (`1,291` rows, $\sum_{w \in C_0} s(w, u', v') \le p(v'-u')$) is identically equal to `k8_u_C` (`1,291` rows, $\sum_{v \in C} s(0, u, v) \le p(u)$) under translation by $-u'$; removed to leave **12 unique 3-pt physical cut families**: `edge_eq` (`276`), `s_ge_0` (`406`), `s_le_p` (`1,087`), `rlt_11x` (`1,087`), `rlt_111` (`406`), `k8_u_C` (`1,291`), `k8_1m_u_C` (`2,453`), `k8_111_C` (`2,453`), `k8_2clq_lo` (`646`), `slab_10` (`4`), `slab_u_10` (`136`), `cond_1d_A1` (`36`).
- **Mandatory bug caught by audit before trusting any bound:**
  1. Initial `S_map` omitted the `× sigma` factor on the `(0,0,0)` constant column (`s_const` off by `31·32/343² = 0.008432`); fixed.
  2. Initial `slab_p2_cuts` skipped `diag2` triples (`u=0` or `v=0`), breaking `lay_a0` and `slab_a0` by `0.0175 / 0.0195`; fixed.
- **Verified Post-Fix Audits (`results.json`):**
  - All 6 exact real witnesses (`k32, k33, k31, k28, k26, k13`): `max|S_map z - s_true| <= 6.66e-16`, `max_cut_viol <= 7.43e-15`, `slab_p2 conv(V7) max_viol == 0.0`.
  - Exact `k=32` tight-face witness PSD consistency: `M0_min_eig = -9.34e-18`, `M1_min_eig = +1.69e-17`, `Ly_min_eig = +7.03e-19`, `L1my_min_eig = -2.17e-18`, `max|(M0+M1)-(Ly+L1my)| = 3.47e-18`, `p_phys_max_err = 0.0`.
  - All `32,199` vectors of `c7_3_pool_v5.npz`: `A1_max_viol = 4.77e-18`, `slab_10_max_viol = 0.0`.

*(Active cutting-plane rounds took only `4.4–8.8s` per Clarabel solve; dominant active families were `s_ge_0`, `k8_u_C`, `s_le_p`, `slab_u_10`, and `7–15` conditioned `P_2(C_7^2)` slab/layer cuts.)*

---

## 3. Complete Upper-Bound Table (`pure`, `EXACT_NUMERICAL` / Certified `RIG_UB`)

| $k$ | `d=3` LP | Chunk 8 `P_3` | Ruiz-10 Base | `P_3 + 3pt` `RIG_UB` | **`P_3+3pt+slabP_2` `dv` / `RIG_UB`** | Drop vs Base / vs LP | `minZ` / `miny` | Verdict |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **13** | `+0.1183` | `-0.0105` | **`-0.0107`** (`Solved`) | `-0.1933` | **`-0.3037` / `-0.2990`** | `-0.2882` / `-0.4172` | `+7.0e-8` / `+2.3e-8` | **`PROVED`** |
| **14** | `+0.3460` | `+0.2078` | `+0.2061` (`Solved`) | **`+0.0055`** | **`-0.0916` / `-0.0876`** | `-0.2938` / `-0.4336` | `+1.1e-7` / `+3.6e-8` | **`PROVED`** (NEW!) |
| 15 | `+0.5549` | — | `+0.4262` (`Solved`) | `+0.2152` | **`+0.1294` / `+0.1328`** | `-0.2934` / `-0.4221` | `+9.3e-8` / `+3.1e-8` | `OPEN` |
| 16 | `+0.7844` | — | `+0.6513` | `+0.4279` | **`+0.3467` / `+0.3483`** | `-0.3030` / `-0.4361` | `+6.7e-8` / `+2.3e-8` | `OPEN` |
| 17 | `+1.0348` | — | `+0.8772` | `+0.6312` | **`+0.5509` / `+0.5541`** | `-0.3231` / `-0.4807` | `+8.6e-8` / `+3.0e-8` | `OPEN` |
| 18 | `+1.2844` | — | `+1.1062` | `+0.8350` | **`+0.7431` / `+0.7460`** | `-0.3601` / `-0.5383` | `+7.0e-8` / `+2.5e-8` | `OPEN` |
| 20 | `+1.7275` | `+1.5629` | `+1.5628` | `+1.2420` | **`+1.1246` / `+1.1274`** | **`-0.4353` / `-0.6001`** | `+7.9e-8` / `+2.7e-8` | `OPEN` |
| 26 | `+2.6593` | `+2.4394` | `+2.4376` | `+2.2292` | **`+2.1481` / `+2.1481`** | `-0.2895` / `-0.5112` | `+2.6e-8` / `+8.2e-9` | `OPEN` |
| 31 | `+3.3580` | `+2.9235` | `+2.9142` | `+2.6925` | **`+2.6787` / `+2.6817`** | `-0.2325` / `-0.6763` | `+4.8e-8` / `+3.3e-8` | `OPEN` |
| 32 | `+3.3616` | `+2.8922` | `+2.8869` | `+2.6618` | **`+2.6496` / `+2.6500`** | `-0.2369` / **`-0.7116`** | `+5.4e-8` / `+1.6e-8` | **`PROVED`** (C7) |
| 33 | `+3.2371` | `+2.7715` | `+2.7648` | `+2.5446` | **`+2.5347` / `+2.5350`** | `-0.2298` / `-0.7020` | `+5.4e-8` / `+1.4e-8` | **`PROVED`** (C7) |

- **`w3w5` rigorous certificates (`k = 13, 14`):**
  - `k = 13 [w3w5]`: `P_3 + 3pt` `RIG_UB = -0.187099`; `P_3 + 3pt + slab-P_2` **`RIG_UB = -0.294367`** (margin `+0.317359`, `minZ = +9.98e-8`, `miny = +3.32e-8`).
  - `k = 14 [w3w5]`: `P_3 + 3pt` `RIG_UB = +0.012902`; `P_3 + 3pt + slab-P_2` **`RIG_UB = -0.079902`** (margin **`+0.102894`**, `minZ = +1.15e-7`, `miny = +3.77e-8`).

---

## 4. `k = 31` Open Profile Pruning Check (`173 / 232` Remaining `OPEN`)

Ranking all **173 genuinely `OPEN`** $D_7$-unique `k = 31` profiles (canonicalized under $D_7$ so Chunk 8's 59 proved profiles are properly excluded — note the 10 lowest-LP profiles including `[1,1,9,1,9,1,9]` at `LP = +0.3188` were already proved in Chunk 8!) showed the lowest truly `OPEN` profile starts at `LP = +2.7122`. Coupling the exact $Z_2 \times D_4$ 40-orbit profile polytope to $B_3$ `P_3 + 3pt + slab-P_2` (`M_n z_{B_3} + c_n = P_{B_3} n_{40}`, `k31_profile_p3.py`) achieved large drops (`-0.64` to `-0.98`), but **pruned `0 / 5` profiles `< τ`**:

| Profile | Tag | Chunk 8 `d=3` LP | `P_3+3pt+slab-P_2` `RIG_UB` | Drop vs LP | Pruned? |
|---|---|---:|---:|---:|---|
| `[1, 4, 6, 1, 9, 1, 9]` | `open_rank1` | `+2.7122` | **`+1.8094`** | `-0.9028` | No |
| `[1, 5, 5, 1, 9, 1, 9]` | `open_rank2` | `+2.8143` | **`+1.8347`** | **`-0.9796`** | No |
| `[1, 7, 3, 2, 8, 1, 9]` | `open_rank5` | `+3.0822` | **`+2.1656`** | `-0.9167` | No |
| `[1, 4, 6, 2, 8, 1, 9]` | `open_rank4` | `+3.0777` | **`+2.3026`** | `-0.7751` | No |
| `[1, 4, 6, 3, 7, 1, 9]` | `open_rank3` | `+3.0261` | **`+2.3843`** | `-0.6419` | No |
| `[3, 7, 3, 5, 5, 3, 5]` | `witness_k31` | (true `-0.0222`) | `+2.6706` | (soundness check) | — |

---

## 5. Deliverables & Next Highest-Leverage Step

- **Files in `chunk9/alpha_d6_anew_p3/`:** `script.py`, `results.json`, `REPORT.md`, `p3_phys_tools.py`, `p3_solver.py`, `slab_p2_cuts.py`, `k31_profile_p3.py`, `exp_k14.py`, `exp_sweep_and_slabp2.py`, `exp_p3_plus_slabp2.py`, `run_remaining_and_k31.py`, `run_final_checks.py` (+ full receipt JSONs `sweep_results.json`, `slab_p2_sweep.json`, `k31_profile_p3_results.json`). **Zero binaries, zero `__pycache__`.**
- **Next step (`k = 15` is only `+0.106` above $\tau$!):** Add the **joint 16D $(q_J, e_{2\mathrm{d}}(J))$ polytope** for `lay_a0` and `slab_a0` (linking `p(0, δ)` directly to `s(0, u, v)` over all $C_7^{\boxtimes 2}$ independent sets containing `(0, 0)`) — or exact $d=3$ `P_2` slab convex-hull vertices / `k = 15` forced-orbit branching — to close **`k = 15`** (`+0.1294 → < τ = +0.0230`) and keep pushing upward into `k = 16..18` while finishing the remaining `173` `k = 31` profiles in C++!
