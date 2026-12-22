# Team `Alpha-D6-Anew-Joint16D-P3` — Chunk 10 Report: Exact Joint 16D `(has0/non0)` & General Joint 17D `(IS(C_7^2))` Polytopes on `P_3(C_7^3)`

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_d6_anew_joint16d/`  
**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Zero compiled binaries, zero `__pycache__`, zero iCloud `* 2.*`, strict RFC 8259 JSON (`allow_nan=False`).

---

## Executive Summary

**Overall Verdict on `a_new`:** **`OPEN`** (undefeated; NOT globally proved, NOT refuted).  
**Size Coverage:** **`18 / 35` sizes `PROVED`** ($k \in \{1,\dots,14\} \cup \{32,33,34,35\}$, plus $k \ge 36$ empty; **`k = 15..31`** remain **`OPEN`**).  
We built, verified (including full no-symmetry-breaking cross-check, ALL `32,198` nonzero `pool_v5` vectors, and ALL 6 real `C_7^3` witnesses at `max_viol == 0.0`!), and integrated:
1. The **exact Joint 16D `(q_J, e_{2d}(J))` polytope** (`27,012` unique 14D/16D vertices, `1,622` unique `Q7` vertices) for `lay_a0`, `slab_a0` (`(0,0) ∈ J`), and `lay_a1` (`J ∩ N[(0,0)] = ∅`).
2. The **exact General Joint 17D `(q_J[10], 49*e_{2d}(J)[1..7])` polytope** (`197,298` unique vertices, `8,671` unique `Q10` vertices, complete 5-case cover of `IS(C_7^2)`) for `lay_a2`, `lay_a3`, `slab_a1`, `slab_a2`, `slab_a3` — which delivered **2.4× more drop** on `k = 15` than `lay_a0 + slab_a0` alone!
3. **Key Finding:** `k = 14` tightened by **`-0.0371`** (`pure RIG_UB = -0.124701`, `w3w5 RIG_UB = -0.117044`, margins `+0.1477` / `+0.1400` below `τ = +0.022992203`). **`k = 15`** dropped **`-0.0290`** to **`RIG_UB = +0.103783`** (`dv = +0.099681`; `+0.098687 / +0.102560` with `k8_111_C + k8_2clq_lo + tube/strip` cuts), remaining **`OPEN`** (`+0.0757` above `τ` even after testing diagonal $C_7^{\boxtimes 2}$ slices `D_0..D_3` and `2×2×7` tube / `2×1×7` strip 1D cuts). Every single `k ∈ {14..33}` showed a **strict `dv` drop** (`-0.0021` to `-0.0366`), and all **5 lowest truly `OPEN` `k = 31` profiles** dropped by **`-0.0119` to `-0.0446`** vs Chunk 9 (`-0.6756` to `-0.9915` vs `d=3` LP), with **100%** of joint cuts firing on the 2-layer slabs `slab_a0..a3`.

---

## 1. Part A — Exact Joint 16D & 17D Polytopes and Mandatory Audits

### Polytope Construction (`joint_p2.py`)
- **`has0` / `non0` Joint 16D (`lay_a0`, `slab_a0`, `lay_a1`):**
  - `has0`: $J \in \mathrm{IS}(C_7^{\boxtimes 2})$ with $(0,0) \in J$. Exact affine isomorphism to `(q_J[1..7], 49*e_{2d}(J)[1..7]) ∈ R^14` since `q_J[0] = 1` and `e_{2d}(J)[0] = (1 + mult[1:] · q_J) / 49`.
  - `non0`: $J \subseteq \mathbb{Z}_7^2 \setminus N[(0,0)]$ (obtained directly by dropping `(0,0)` from `has0`; `e_non0 = e_has0 - 2*q`).
  - `D_4`-symmetry-broken DFS: `75,904` nodes (`0.09–0.12s`). **Full no-symmetry-breaking cross-check:** `242,972` nodes (`0.27–0.34s`), **`exact_match = True`**, **`27,012` unique 14D/16D vertices**, **`1,622` unique 7D `Q7` vertices**.
- **`gen17` General Joint 17D (`lay_a2`, `lay_a3`, `slab_a1`, `slab_a2`, `slab_a3`):**
  - Complete 5-case cover of $\mathrm{IS}(C_7^{\boxtimes 2})$: `{∅}`, `{J' \ {0}}`, `{J'}`, `{J' + (0,1)}`, `{J' + (1,1)}` over all `242,972` $J' \ni (0,0)$.
  - **`197,298` unique 17D vertices** `(q_J[0..9], 49*e_{2d}(J)[1..7])`, **`8,671` unique `Q10` vertices** (`1.11–1.44s` enumeration).
- **Exact HiGHS Separation:** `PolytopeSeparator` enforces a rigorous post-solve RHS safety bound `g_exact = max(V @ f)` before adding any inequality.

### Mandatory Audits (`full_audit.json`)
- **All `32,198` nonzero vectors of `c7_3_pool_v5.npz` (`1` empty vector `n_0=0` skipped):**
  - `lay_a0_q7`, `slab_a0_q7`, `lay_a1_q7`, `lay_a2_q10`, `lay_a3_q10`, `slab_a1_q10`, `slab_a2_q10`, `slab_a3_q10`: **`max_support_viol = 0.0`**, **`top10_exact_lp_viol = 0.0`** on ALL 8 slices!
- **All 6 exact real `C_7^3` witnesses (`k32, k33, k31, k28, k26, k13`) across ALL 8 slices:**
  - `k32`: `max_viol_all_8 = 0.0` (`diag2_err = 3.89e-16`, `e0_id_err <= 2.8e-17`)
  - `k33`: `max_viol_all_8 = 0.0` (`diag2_err = 3.89e-16`)
  - `k31`: `max_viol_all_8 = 0.0` (`diag2_err = 3.75e-16`)
  - `k28`: `max_viol_all_8 = 0.0` (`diag2_err = 3.89e-16`)
  - `k26`: `max_viol_all_8 = 0.0` (`diag2_err = 4.02e-16`)
  - `k13`: `max_viol_all_8 = -1.09e-15` (`diag2_err = 3.90e-16`)
- **Extra `k = 32` witness audits for `diag_c0..c3` and `2×2×7` tube / `2×1×7` strip cuts:**
  - `diag_c0..c3` on `k32, k31, k13`: `max_viol <= 0.0` (`-1.87e-15` to `0.0`).
  - `tube_strip` (`130` rows): `k32 max_viol = -2.865e-02`.

---

## 2. `k = 15` Ablation Ladder (`pure`, `τ = +0.022992203`)

| Variant | `final_dv` | `best_RIG_UB` | Delta `dv` vs Chunk 9 | Active Poly Cuts | Verdict |
|---|---:|---:|---:|---|---|
| Chunk 9 `P_3 + 3pt + slab-P_2` | `+0.129440` | `+0.132785` | `0.000000` | `12` (`P_2` only) | `OPEN` |
| `+ joint16D (lay_a0, slab_a0)` + `P_2` others | `+0.116698` | `+0.121184` | `-0.012742` | `j_slab_a0: 7, j_lay_a0: 1, p2: 11` | `OPEN` |
| `+ joint16D (lay_a0, slab_a0, lay_a1)` + `P_2` others | `+0.116689` | `+0.122329` | `-0.012751` | `+ j_lay_a1: 1` | `OPEN` |
| **Full Joint 16D + Gen-17D (all 8 slices)** | **`+0.099681`** | **`+0.103783`** | **`-0.029759`** | `24` (mostly `slab_a0..a3`) | `OPEN` |
| Full Joint + `k8_111_C + k8_2clq_lo + tube/strip` | **`+0.098687`** | **`+0.102560`** | **`-0.030753`** | `+5 s_ge_0, +5 slab` (`k8_111_C/2clq/tube` = `0` viol) | `OPEN` |
| Full Joint + diagonal `C_7^2` slices `diag_c0..c3` | `+0.098794` | `+0.102978` | `-0.030646` | `j_slab_a0: 9, a2: 6, a1: 3, a3: 3, diag_c0: 1` | `OPEN` |

**Diagnosis of the `k = 15` floor (`+0.0987`):** `k8_111_C` (`-13.0`), `k8_2clq_lo` (`-5.35e-2`), `tube_strip` (`-7.72e-2`), `lay_a2` (`0.0`), `lay_a3` (`0.0`), and `diag_c1..c3` are completely inactive at `z*`, while **21 of 27** active polynomial cuts lie on the **2-layer slabs `slab_a0..a3`**. The optimal `k = 15` moment vector puts heavy mass on the 2-step shell (`p(0,0,2)=0.1589`, `p(0,1,2)=0.1194`, `p(1,1,2)=0.1166`, average layer size `s_2/15 = 2.775`).

---

## 3. Complete Upper-Bound Table (`EXACT_NUMERICAL` / Certified `RIG_UB`, `part_b_sweep.json`)

Every reported `RIG_UB` satisfies `minZ_raw > 0`, `miny_raw > 0`, `n_proj_lin = n_proj_blk = 0`, and `RIG_UB = b_full^T z_proj + obj_const + k * ||stat_z||_1 + ||stat_lam||_inf`.

| $k$ | Mode | `d=3` LP | Chunk 9 `RIG_UB` | **Chunk 10 `final_dv`** | **Chunk 10 `RIG_UB`** | Drop `dv` / `RIG` vs C9 | `err_bnd` | `minZ` / `miny` | Verdict |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---|
| **14** | `pure` | `+0.3460` | `-0.087631` | **`-0.128128`** | **`-0.124701`** | **`-0.0366` / `-0.0371`** | `2.8e-3` | `+7.7e-8` / `+2.6e-8` | **`PROVED`** |
| **14** | `w3w5` | — | `-0.079902` | **`-0.120451`** | **`-0.117044`** | **`-0.0371` (RIG)** | `3.4e-3` | `+7.4e-8` / `+2.5e-8` | **`PROVED`** |
| 15 | `pure` | `+0.5549` | `+0.132785` | **`+0.099681`** | **`+0.103783`** | **`-0.0298` / `-0.0290`** | `3.7e-3` | `+9.3e-8` / `+3.1e-8` | `OPEN` |
| 16 | `pure` | `+0.7844` | `+0.348281` | **`+0.323339`** | **`+0.328634`** | **`-0.0233` / `-0.0196`** | `3.5e-3` | `+8.6e-8` / `+2.9e-8` | `OPEN` |
| 17 | `pure` | `+1.0348` | `+0.554129` | **`+0.531669`** | **`+0.541337`** | **`-0.0193` / `-0.0128`** | `9.7e-3` | `+1.8e-7` / `+6.2e-8` | `OPEN` |
| 18 | `pure` | `+1.2844` | `+0.746020` | **`+0.730767`** | **`+0.735477`** | **`-0.0124` / `-0.0105`** | `4.7e-3` | `+1.0e-7` / `+3.6e-8` | `OPEN` |
| 20 | `pure` | `+1.7275` | `+1.127406` | **`+1.122465`** | `+1.131647` | `-0.0021` / `+0.0042`* | `9.2e-3` | `+1.3e-7` / `+6.3e-8` | `OPEN` |
| 26 | `pure` | `+2.6593` | `+2.148058` | **`+2.142976`** | `+2.148091` | `-0.0051` / `+0.0000`* | `4.3e-3` | `+1.1e-7` / `+3.6e-8` | `OPEN` |
| 31 | `pure` | `+3.3580` | `+2.681726` | **`+2.675160`** | **`+2.677365`** | **`-0.0035` / `-0.0044`** | `1.6e-3` | `+5.3e-8` / `+1.7e-8` | `OPEN` |
| 32 | `pure` | `+3.3616` | `+2.650041` | **`+2.646041`** | **`+2.647648`** | **`-0.0036` / `-0.0024`** | `6.0e-4` | `+5.2e-8` / `+1.5e-8` | **`PROVED`** (C7) |
| 33 | `pure` | `+3.2371` | `+2.535041` | **`+2.531514`** | **`+2.532005`** | **`-0.0032` / `-0.0030`** | `4.9e-4` | `+4.9e-8` / `+1.3e-8` | **`PROVED`** (C7) |

*(\*At `k = 20, 26`, `final_dv` strictly improved over Chunk 9, while `RIG_UB` was slightly looser solely due to `tol=1e-7` dual-residual `err_bnd`.)*

---

## 4. `k = 31` Open Profile Pruning Check (`k31_profiles_joint.json`)

Coupling the `Z_2 × D_4` 40-orbit profile polytope (`M_n z_{B_3} + c_n = P_{B_3} n_{40}`) to `P_3 + 3pt + Joint-16D + Gen-17D` strictly tightened **all 5 lowest truly `OPEN` profiles** (`-0.0119` to `-0.0446` vs Chunk 9; **`0 / 5` pruned `< τ`**). Notably, **100%** of active joint cuts on all 6 profiles fired on the 2-layer slabs `slab_a0..a3` (`0` cuts on `lay_a0..a3`).

| Profile | Tag | C8 `d=3` LP | C9 `RIG_UB` | **C10 `RIG_UB`** | Drop vs C9 / vs LP | Active Slab Cuts (`a0/a1/a2/a3`) | Pruned? |
|---|---|---:|---:|---:|---:|---|---|
| `[1, 4, 6, 1, 9, 1, 9]` | `open_rank1` | `+2.7122` | `+1.8094` | **`+1.7813`** | `-0.0280` / **`-0.9309`** | `9 / 5 / 8 / 3` | No |
| `[1, 5, 5, 1, 9, 1, 9]` | `open_rank2` | `+2.8143` | `+1.8347` | **`+1.8228`** | `-0.0119` / **`-0.9915`** | `9 / 7 / 9 / 2` | No |
| `[1, 4, 6, 3, 7, 1, 9]` | `open_rank3` | `+3.0261` | `+2.3843` | **`+2.3506`** | `-0.0337` / `-0.6756` | `3 / 4 / 7 / 2` | No |
| `[1, 4, 6, 2, 8, 1, 9]` | `open_rank4` | `+3.0777` | `+2.3026` | **`+2.2741`** | `-0.0285` / `-0.8036` | `8 / 5 / 8 / 3` | No |
| `[1, 7, 3, 2, 8, 1, 9]` | `open_rank5` | `+3.0822` | `+2.1656` | **`+2.1210`** | **`-0.0446`** / `-0.9612` | `8 / 5 / 9 / 2` | No |
| `[3, 7, 3, 5, 5, 3, 5]` | `witness_k31` | (true `-0.0222`) | `+2.6706` | `+2.6669` | `-0.0037` / (soundness) | `7 / 4 / 5 / 6` | — |

---

## 5. Deliverables & Next Highest-Leverage Step

- **Files in `chunk10/alpha_d6_anew_joint16d/`:** `script.py`, `results.json`, `REPORT.md`, `joint_p2.py`, `exp_joint16d.py`, `diag_k15.py`, `test_diag_slices.py`, `run_part_b.py`, `k31_profiles_joint.py`, plus full receipt JSONs (`full_audit.json`, `probe_k15.json`, `diag_k15.json`, `k15_diag_test.json`, `part_b_sweep.json`, `k31_profiles_joint.json`).
- **Next step:** Single-layer `lay_a0..a3` constraints are nearly saturated while **2-layer slabs `slab_a0..a3` drive virtually all remaining gain** (78% of `k=15` cuts, 100% of `k=31` profile cuts). The highest-leverage attack on **`k = 15`** (`+0.0987 → < +0.0230`) is the **exact 2-colored 2-layer slab polytope** `(q_a, q_{a+1}, e_{aa}, e_{a+1,a+1}, e_{a,a+1})` linking the inter-layer cross-term `e_{a,a+1}` directly to `q_a, q_{a+1}, e_{aa}, e_{a+1,a+1}`, paired with a `4-pt` / pair-conditioned `C_7^2` lift or `s_2`-bucketed branching (`k = 15` has `3,276` `D_7` profiles across `40` `s_2` buckets).
