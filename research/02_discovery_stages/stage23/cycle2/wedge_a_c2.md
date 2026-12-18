# Stage 23 Cycle 2 — Wedge A (`wave27-gpu-forge`) GPU Campaign Report

**Status:** Complete & Independently Verified (**`42/42 ZERO-SHARED-CODE PASS, 0 FAIL`** post-cleanup via [wa_s23c2_verify_all.py](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wa_s23c2_verify_all.py) -> [wa_s23c2_verify_all_out.json](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wa_s23c2_verify_all_out.json)).  
**Primal Gate:** Primary window `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (`Wave26Lower`, `LovaszC7`) and finite-power world records unchanged — **no `[breakthrough]` claimed**.

---

## 1. Zero-Spill Stage 23 Cycle 2 CUDA Engine Suite (RTX 4090, `sm_89`)

Three new/upgraded zero-spill CUDA engines were built, `compute-sanitizer --tool memcheck` verified (`0` errors), and deployed across `54` GPU runs:

1. **[c7_d7_z7_quotient_superfluid_forge.cu](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle2/c7_d7_z7_quotient_superfluid_forge.cu)** (`40` regs, `0` spills, `18.6 KB` SMEM): Zero-CSR on-the-fly **full $C_7^7 / \mathbb{Z}_7$** (`116,809` independent orbits = `7` fixed `w=1` + `116,802` free `w=7`, NO `-I`, NO $D_7$ reversal!) Superfluid Forge using a `3.3 MB` L2-resident `canon_orb[823543]` LUT + lock-free `4,096`-slot SMEM `atomicCAS` deduplication hash table (guaranteeing exact simple-graph quotient degrees with zero multiplicity drift), `deg==2` pocket melts, $L_\infty \le 2$ cavity melts, and exact **84-way $N_{\mathrm{Aut}(C_7^7)}(\mathbb{Z}_7)$-aligned bit-sliced `XOR + POPCOUNT` crossover** (`~2.7s/rd` at `B=256, 15k` steps, `scan_div=1`). Supports arbitrary $\mathbb{Z}_7$-invariant `--mask-file` subboxes ($W_{6^7}/Z_7$).
2. **[s23c2_highN_weighted_csr_forge.cu](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle2/s23c2_highN_weighted_csr_forge.cu)** (`44–56` regs, `0` spills): Upgraded weighted dynamic SMEM cap from `16,384` to **`29,200`** vertices via `__ldg(&d_w[u])` read-only cache, putting ALL four $d = 8$ `.qgraph` feeds (up to `28,880` orbs / `10.79M` edges) and ALL ten $d = 7$ coherent `.qgraph` feeds 100% into dynamic SMEM (`1.29s/rd` on `28,880` orbs!).
3. **[s23c2_strongprod_quotient_forge.cu](file:///home/callard/shannon/research/02_discovery_stages/stage23/cycle2/s23c2_strongprod_quotient_forge.cu)** (`44` regs, `0` spills, `2.2 KB` SMEM, `MAX_SLIST = 5120`): Zero-CSR on-the-fly strong-product $(G_1/H_1) \boxtimes (G_2/H_2)$ engine exploiting exact closed-neighborhood factorization $C_A[a] \times C_B[b] \setminus \{(a,b)\}$ (`< 2 MB` read-only adjacency), running up to **`140,567` orbits** (`W_L/Z_3 \boxtimes C_7^5/Z_5`, `W_L/Z_3 \boxtimes W_{55555}`) at `0.81s/rd` in `< 72 MiB` VRAM.

---

## 2. Verified Campaign Results (`34/34` Witnesses `0` Conflicts Directly Verified)

### 2.1 Strike 2 — Full $C_7^7 / \mathbb{Z}_7$ (`116,809` Orbs) Chiral `3,426` Record & Coherent `(1,3,6)` $5^7/6^7$ Ladder

| Target / Circulant Quotient | `sym_mode` | Active Orbs | Exact `LP` | Verified Lifted $|S|$ | `-I` Overlap | Fiber Profile (`max_fib`, `dbl`) | Verified Witness |
|---|---|---:|---:|---:|---:|---|---|
| **Full $C_7^7 / \mathbb{Z}_7$ (`w4b` multi-basin 96rd)** | `Z7` (`7`) | `116,809` | — | **`3,426`** (`492` orbs) | **`0` (chiral!)** | `max=3`, `dbl=[250]*7` | `witness_wa_s23c2_w4_C7_7_Z7_multibasin_deep.{json,txt}` |
| **Full $C_7^7 / \mathbb{Z}_7$ (`w4c` chiral surge 96rd)** | `Z7` (`7`) | `116,809` | — | **`3,426`** (`492` orbs) | `17` | `max=3`, `dbl=[255]*7` | `witness_wa_s23c2_w4_C7_7_Z7_chiral_surge.{json,txt}` |
| **$W_{6^7}(1,3,6,0,0,0,0) / (\mathbb{Z}_7 \times \mathbb{Z}_2)$** | `Z7Z2` (`14`) | `19,705` | — | **`3,404`** (`244` orbs) | symmetric | `K_6={1..6}` box ok | `witness_wa_s23c2_d7_c7_7_W67_coh_Z7Z2_1360000.json` |
| **$W_{6^7}(6,1,3,6,0,0,0) / \mathbb{Z}_7$ (`w4a`)** | `Z7` (`7`) | `39,724` | — | **`3,404`** (`488` orbs) | `338` | **0 triples**, `dbl=[65]*7` | `witness_wa_s23c2_w4_W67_6136000_Z7.{json,txt}` |
| **$W_{5^7}(6,1,3,6,0,0,0) / \mathbb{Z}_7$ (`9.5%` vol!)** | `Z7` (`7`) | `11,113` | **`4,034.29`** | **`3,403`** (`487` orbs) | — | `K_5` box ok | `witness_wa_s23c2_d7_c7_7_W57_coh_Z7_6136000.json` |
| Full $C_7^7 / \mathbb{Z}_7$ (100% pure cold 48rd) | `Z7` (`7`) | `116,809` | — | **`3,398`** (`488` orbs) | `3` (chiral) | `max=3`, `dbl=[246]*7` | `witness_wa_s23c2_C7_7_Z7_cold.{json,txt}` |
| $W_{5^7}(6,1,3,6,0,0,0) / (\mathbb{Z}_7 \times \mathbb{Z}_2)$ | `Z7Z2` (`14`) | `5,519` | `4,034.29` | **`3,389`** (`243` orbs) | symmetric | `K_5` box ok | `witness_wa_s23c2_d7_c7_7_W57_coh_Z7Z2_6136000.json` |
| $W_{6^7}(1,3,6,0,0,0,0) / \mathbb{Z}_7$ (pure cold) | `Z7` (`7`) | `39,736` | — | **`3,363`** (`483` orbs) | `310` | **0 triples**, `dbl=[182]*7` | `witness_wa_s23c2_d7_c7_7_W67_coh_Z7_1360000.{json,txt}` |
| $W_{5^7}(1,3,6,0,0,0,0) / \mathbb{Z}_7$ & `Z7Z2` | `Z7 / Z7Z2` | `11,107 / 5,502` | `3,808.00` | **`3,321` / `3,321`** | — | `K_5` box ok | `witness_wa_s23c2_d7_c7_7_W57_coh_{Z7,Z7Z2}_1360000.json` |
| $W_{6^7}(1,3,6,6,0,0,0) / \mathbb{Z}_7$ & `Z7Z2` | `Z7 / Z7Z2` | `39,732 / 19,692` | — | **`3,320` / `3,320`** | `266` | **0 triples**, `dbl=[72]*7` | `witness_wa_s23c2_d7_c7_7_W67_coh_{Z7,Z7Z2}_1366000.*` |
| Full $C_7^7 / \mathbb{Z}_7$ (`release3320`) | `Z7` (`7`) | `116,809` | — | **`3,320`** (`476` orbs) | `0` | **0 triples**, `dbl=[73]*7` | `witness_wa_s23c2_C7_7_Z7_release3320.{json,txt}` |
| $W_{5^7}(1,3,6,0,6,0,0) / \mathbb{Z}_7$ & `Z7Z2` (gapped) | `Z7 / Z7Z2` | `11,091 / 5,508` | `3,984.52` | `3,068` / `3,067` | — | `K_5` box ok | `witness_wa_s23c2_d7_c7_7_W57_coh_{Z7,Z7Z2}_1360600.json` |
| $W_{5^7}(1,3,6,1,6,0,0) / \mathbb{Z}_7$ & `Z7Z2` (wt-5) | `Z7 / Z7Z2` | `11,090 / 5,502` | `4,263.62` | `2,831` / `2,845` | — | `K_5` box ok | `witness_wa_s23c2_d7_c7_7_W57_coh_{Z7,Z7Z2}_1361600.json` |
| Full $C_7^7$ cross-basin (`3686+3564+3426`) | None | `823,543` | — | **`3,686`** (`192/192` sat) | `2` | **0 triples**, `17` ax-6 dbl | `witness_wa_s23c2_w4d_d7_full_mix3564_3426_3686.txt` |

**Key Structural Discoveries ($d = 7$):**
1. **Strictly Chiral Full-$C_7^7/\mathbb{Z}_7$ `3,426` Record (`+106` over Cycle 1 `3,320`, `+427` over $C_7^7/(D_7 \times \mathbb{Z}_2)$ `2,999`):** Breaking `-I` & $D_7$ reversal on full `116,809`-orbit $C_7^7/\mathbb{Z}_7$ allowed pure-cold Superfluid to climb spontaneously to `3,398` (Wedge B `#523`: #1 deepest hyperplane across all `77,659` $\mathbb{F}_7^7/\mathbb{Z}_7$ directions is `(1,3,6,0,0,0,0)` with `3.770x` raised-cosine contrast!), and our 96-round multi-basin (`w4b`) & chiral (`w4c`) surges both reached **`3,426`** (`492` orbs = `489*7 + 3*1`), where `w4b` is **strictly chiral (`|S ∩ (-S)| = 0`)** and sharpens the continuous `(1,3,6,0,0,0,0)` raised-cosine wave to **`4.337x`** (`[199, 360, 659, 863, 723, 385, 237]`, zero empty planes).
2. **Contiguous `(6,1,3,6)` & Pure wt-3 `(1,3,6)` Dominance:** Contiguous $W_{5^7}(6,1,3,6,0,0,0)/\mathbb{Z}_7$ (`11,113` orbs, `9.5%` torus volume) leaped **`+83`** over Cycle 1's `1366000` (`3,320 -> 3,403`), relaxing to zero-triple `3,404` (`dbl=[65]*7`, `h(6136000)=[0,11,271,1015,1197,790,120]`) in $W_{6^7}(6,1,3,6,0,0,0)/\mathbb{Z}_7$, matched by $W_{6^7}(1,3,6,0,0,0,0)/(\mathbb{Z}_7 \times \mathbb{Z}_2) = 3,404$ — while gapped `(1,3,6,0,6)` (`3,068`) and higher-LP wt-5 `(1,3,6,1,6)` (`LP=4,263.6 -> 2,845`) drop sharply, sharpening the Coherent `(1,3,6)` Contiguity Law.

---

### 2.2 Strike 1 — $d = 8 \ge 12,144$ Strong-Product Quotient Campaign (`16` Runs Across `9` Quotients, `0` Conflicts)

| $d = 8$ Strong-Product Quotient | $n_A \times n_B = N$ | Engine / Mode | Seeded $|S|$ | Pure-Cold $|S|$ | Verified Witnesses |
|---|---:|---|---:|---:|---|
| $(W_L / \mathbb{Z}_6) \boxtimes W_{55555}$ *(unquotiented $W_{55555}$!)* | `19 × 3,125 = 59,375` | Zero-CSR SP (`w<=6`) | **`12,111`** (`2,569` orbs) | **`11,995`** (`2,500` orbs) | `witness_wa_s23c2_d8_c7_8_WL_Z6_x_W55555_unq_{seeded,cold}.json` |
| $(W_L / \mathbb{Z}_3) \boxtimes W_{55555}$ *(unquotiented $W_{55555}$!)* | `43 × 3,125 = 134,375` | Zero-CSR SP (`w<=3`) | **`12,111`** (`4,771` orbs) | `11,805` (`4,489` orbs) | `witness_wa_s23c2_d8_c7_8_WL_Z3_x_W55555_unq_{seeded,cold}.json` |
| $(W_L \boxtimes W_{66666}) / (\mathbb{Z}_6 \times \mathbb{Z}_5)$ | `19 × 1,520 = 28,880` | **100% SMEM** (`86.6 KB`) | **`12,111`** (`525` orbs) | **`11,980`** (`500` orbs) | `witness_wa_s23c2_d8_c7_8_WLxW66666_Z6xZ5_{seeded,cold}.json` |
| $(W_L \boxtimes W_{66666}) / (\mathbb{Z}_3 \times \mathbb{Z}_5)$ | `43 × 1,520 = 65,360` | Zero-CSR SP (`103 deg1`) | **`12,111`** (`975` orbs) | `11,840` (`926` orbs) | `witness_wa_s23c2_d8_WLxW66666_Z3xZ5_{seeded,cold}.json` |
| $(W_L \boxtimes C_7^5) / (\mathbb{Z}_6 \times \mathbb{Z}_5)$ | `19 × 3,269 = 62,111` | Zero-CSR SP (full $C_7^5/\mathbb{Z}_5$) | **`12,111`** (`525` orbs) | — | `witness_wa_s23c2_d8_WLxC75_Z6xZ5_seeded.json` |
| $(W_L \boxtimes C_7^5) / (\mathbb{Z}_3 \times \mathbb{Z}_5)$ | `43 × 3,269 = 140,567` | Zero-CSR SP (no `-I`, full $C_7^5$) | **`12,111`** (`975` orbs) | — | `witness_wa_s23c2_d8_WLxC75_Z3xZ5_seeded.json` |
| $(W_L \boxtimes W_{55555}) / (\mathbb{Z}_6 \times \mathbb{Z}_5)$ | `19 × 619 = 11,761` | **100% SMEM** | `11,946` (`33×362`) | **`11,916`** (`513` orbs) | `witness_wa_s23c2_d8_c7_8_WLxW55555_Z6xZ5_{seeded,cold}.json` |
| $(W_L \boxtimes W_{55555}) / (\mathbb{Z}_3 \times \mathbb{Z}_5)$ | `43 × 619 = 26,617` | **100% SMEM** | `11,946` (`33×362`) | `11,841` (`939` orbs) | `witness_wa_s23c2_d8_c7_8_WLxW55555_Z3xZ5_{seeded,cold}.json` |
| $(W_L \boxtimes W_{55555}) / (\mathbb{Z}_3 \times \mathbb{Z}_{10})$ | `43 × 303 = 13,029` | **100% SMEM** | `11,913` (`33×361`) | `11,872` (`476` orbs) | `witness_wa_s23c2_d8_c7_8_WLxW55555_Z3xZ10_{seeded,cold}.json` |

Every seeded run across all 9 $d = 8$ quotients — including the zero-$\mathbb{Z}_5$-penalty hybrids $(W_L/\mathbb{Z}_3) \boxtimes W_{55555}$ (`134,375` orbs, `avg_deg ~ 305`) and $(W_L/\mathbb{Z}_3) \boxtimes (C_7^5/\mathbb{Z}_5)$ (`140,567` orbs) — saturated cleanly at the `33 × 367 = 12,111` (or `33 × 362 = 11,946`) Cartesian product ceiling, while pure cold reached `11,995` on $(W_L/\mathbb{Z}_6) \boxtimes W_{55555}$ and `11,980` on $(W_L \boxtimes W_{66666})/(\mathbb{Z}_6 \times \mathbb{Z}_5)$. This demonstrates that quotienting the `W_L` factor by $\mathbb{Z}_3 / \mathbb{Z}_6$ freezes the 2-vertex integrality slack (`bar_chi(W_L) = 35` vs `quot_LP(W_L/Z_6) = 33.0`, `quot_LP(W_L/Z_3) = 34.0`), explaining why unquotiented `W_L \boxtimes W_L` broke out to `1,108` while quotiented `W_L/H \boxtimes W_{55555}` locks at `33 × 367 = 12,111`.

---

### 2.3 Strike 3 — $C_7^5 / \mathbb{Z}_5$ Distinct-`367` Crystal Hunt (`wa_s23c2_d5_z5_gpu_hunt_results.json`)

- **Positive Control (`posctrl_03`, unblocked `(0,3)` fixed pair, `3,206` active `w=5` orbs):** Recovered **`367`** (`k = 73`, `in_ref56 = True`) in **`1.02s`**.
- **Exhaustive Fixed-Point Strata Sweep:**
  - `r = 3` (`(0,2,4)` -> chasing `368`): caps hard at `k = 71` -> **`358`** (`8.93s`).
  - `r = 0` (`empty` -> chasing `370`): caps hard at `k = 73` -> **`365`** (`9.02s`).
  - `r = 2` distance-2 (`(0,2)`, `0` `ref367` images -> chasing distinct `367`): caps hard at `k = 72` -> **`362`** (`1.47B` SMEM ops, `13.37s`).
- **Hitting-Set Blocked `(0,3)` Trials (`16/16` independent 8-orbit blocks excluding ALL 8 `ref367` copies containing `(0,3)`):** **`16/16` trials capped hard at `k = 72` (`W = 362`)** — dropping immediately by `-5` the moment `ref367`'s 56-copy $N_{\mathrm{Aut}(C_7^5)}(\mathbb{Z}_5)$ orbit is blocked (`0` distinct `367` crystals found).

---

## 3. Clean Pure-Kernel Lean 4 Promotion Candidates (`Stage23C2.lean`)

1. **`thm_A23C2_C7_7_Z7_chiral_3426`:** Compact `492`-orbit $\mathbb{Z}_7$-symmetric witness (`witness_wa_s23c2_w4_C7_7_Z7_multibasin_deep.json`) certifying a strictly chiral (`|S ∩ (-S)| = 0`) independent set of size **`3,426`** in $C_7^{\boxtimes 7}$ (`+106` over Cycle 1's `3,320`, `+427` over $C_7^7/(D_7 \times \mathbb{Z}_2)$ `2,999`, `4.337x` continuous `(1,3,6,0,0,0,0)` raised-cosine wave condensation).
2. **`thm_A23C2_W67_6136000_Z7_3404_zero_triple` & `thm_A23C2_W57_6136000_Z7_3403`:** Compact `488`-orbit (`6^7`) & `487`-orbit (`5^7`, `9.5%` torus volume) coherent `(6,1,3,6)` $\mathbb{Z}_7$-symmetric witnesses certifying `3,404` (all-axes zero-triple, `dbl=[65]*7`) and `3,403`.

---

## 4. Independent Audit & Hygiene Checklist

- **Zero-Shared-Code Audit:** `PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B research/02_discovery_stages/stage23/cycle2/wa_s23c2_verify_all.py --strict-hygiene` -> **`42/42 PASS, 0 FAIL`** (`34/34` exact witnesses + `1` $d=5$ strata/blocked hunt check + `6/6` campaign JSONs + `1/1` strict hygiene check).
- **Cleanup:** `.tmp_work_wa/` deleted; `0` ELF binaries, `.bin`, `.gbin`, `.o`, `.so`, `.spgraph`, `.pyc`, or `__pycache__` files; `0` edits to `research/02_discovery_stages/stage23/cycle1/`, `research/02_discovery_stages/stage22/`, or any read-only path.
