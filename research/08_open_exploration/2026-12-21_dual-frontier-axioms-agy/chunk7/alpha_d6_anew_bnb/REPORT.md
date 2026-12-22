# Team `Alpha-D6-Anew-Exact-BnB` — Chunk 7 Report: Partial Exact Closure of `a_new` on $C_7^{\boxtimes 3}$

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb/`  
**Deliverables:**
- [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb/script.py) — clean, self-contained, `-B -W error` zero-warning verification (`36.49 s`, exit `0`)
- [`bnb_anew.cpp`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb/bnb_anew.cpp) — exact symmetry-reduced MRV + $I_{10}$-extension layer enumerator (`std::thread`, 64-bit bitmasks, zero compiled binaries left)
- [`bnb_anew_i9.cpp`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb/bnb_anew_i9.cpp) — extended exact MRV + $I_{10}$ + CSR $I_9$-by-$I_4$ layer enumerator (`81,095` $I_9$ sets, `63,553` $I_4$-keys, `10,217,970` entries, `0.28–0.40 s` build)
- [`c7_3_pool_v5.npz`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb/c7_3_pool_v5.npz) — `32,199` unique verified exact $C_7^{\boxtimes 3}$ 2-point integer vectors (`+964` new exact $k = 33$ vectors over Chunk 6's `31,235`)
- [`results.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb/results.json)
- `REPORT.md`

**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Zero compiled binaries, zero temp dumps, zero `__pycache__`.

---

## Executive Summary

**Overall Verdict on `a_new`:** **`OPEN`** (undefeated, NOT globally proved, NOT refuted).  
We **rigorously proved `16 / 35` sizes** ($k \in \{1, \dots, 12\} \cup \{32, 33, 34, 35\}$, plus all $k \ge 36$ empty) satisfy $Q(I) = a_{\mathrm{new}} \cdot n(I) < \tau = +0.022992203$ for **both** `pure` and `w3+w5` — including the entire **`k = 32` tight face** (`32,908,031` independent sets enumerated exhaustively across all `76/76` $D_7$-unique layer profiles!) — while **`k = 13..31`** (`19` sizes) remain **`OPEN`**.

| Size / Range | Method | Result (`pure` / `w3+w5`) | Verdict |
|---|---|---|---|
| **$k = 0$** | Trivial ($\emptyset$) | $0.0$ / $0.0$ ($< \tau$) | **`PROVED`** |
| **$k = 1..12$** | `HiGHS` fixed-$k$ `d=3` LP (`p_hat>=0` + `K_8` clique-RLT + `1D` + `2D_P2`) | $\le -0.105997$ / $\le -0.096968$ ($< 0 < \tau$) | **`PROVED`** |
| **$k = 13..31$** | Open (LP upper bound ranges from $+0.118$ at $k=13$ to $+3.362$ at $k=32$) | `pool_v5` max $= 0.0$ ($k=26,27,28$ tight) | **`OPEN`** |
| **$k = 32$** | Exact C++ layer enumeration (`76/76` $D_7$-unique profiles, `32,908,031` ISs) | **`-8.84e-15`** / **`+5.03e-15`** (tight face $0$, `found_ce = NO`) | **`PROVED`** |
| **$k = 33$** | Exact C++ layer enumeration (`20/20` profiles, `4,568` ISs, `1,013` unique vecs) | **`-0.103759129747`** / **`-0.104983094617`** (`4`-way byte-exact!) | **`PROVED`** |
| **$k = 34$** | Exact C++ layer enumeration (`4/4` profiles, `0.196 s`) | **`0` independent sets** | **`PROVED`** (empty) |
| **$k = 35$** | Exact C++ layer enumeration (`1/1` profile, `0.016 s`) | **`0` independent sets** | **`PROVED`** (empty) |
| **$k \ge 36$** | Layer inequality $s_t + s_{t+1} \le 10$ on $C_7$ | **`0` valid profiles** | **`PROVED`** (empty) |

---

## 1. Exact Specification & Spectrum of `a_new`

- **Normalization:** $Q(I) = \sum_{o=0}^{16} a_o n_o(I)$ is an **unnormalized quadratic form** $x^T A x$ over $x \in \{0, 1\}^{343}$ an independent set of $C_7^{\boxtimes 3}$ (no division by $|I|$): $n_0 = |I|$ (`a[0] = -1.0`), and $n_o$ ($o \ge 1$) counts ordered pairs $(u, v) \in I^2$ with $\mathrm{orb}_{B_3}(u - v) = o$.
- **Threshold to prove `d = 6 < ϑ(C_7)`:** $\tau = \mathrm{LP}_{\min}(d=6 @ \vartheta) = +0.022992202635787606$.
- **Spectrum of $\mathbb{Z}_7^3$-circulant matrix $A$ (`pure`):** `eig_min = -3.887259`, `eig_max = +2.698860`, **`73` positive eigenvalues** (sum `+44.916118`) and **`270` negative eigenvalues**. The 6 positive $B_3$ frequency orbits are `(0,0,0): +2.6989`, `(0,0,1): +1.7636`, `(0,0,3): +0.8343`, `(0,1,1): +0.8069`, `(0,1,3): +0.4788`, `(1,1,3): +0.2273` — **every positive frequency orbit avoids coordinate `2`**.

---

## 2. Progressive Sound Upper-Bound Hierarchy on $C_7^{\boxtimes 3}$

| Relaxation (`a_new_pure`) | Global Max Upper Bound | Key Finding |
|---|---:|---|
| Lovász $\vartheta'$ ($B_3$-symmetric, Chunk 5) | `+179.917802` | Very loose without PSD + layer structure |
| Pure $2\times 2\times 2$ `K_8` clique-RLT LP (no `p_hat>=0`, no 1D/2D) | **`+52.516566`** ($k=33$) | `3.4×` tighter than $\vartheta'$ |
| **PSD-shifted $B = A + W y$ ($y \ge 0$, $B_{\mathrm{ne}} \le 0$)** | **`+8.179123`** ($33 B_0$) | **`22×` tighter than $\vartheta'$, `6.4×` tighter than `K_8` RLT!** (`B_0 = +0.247852`, `pool_max(B) = +6.990418`) |
| `d=3` LP (`p_hat>=0` + `K_8`-RLT + `1D` + `2D_P2`, fixed $k$) | **`+3.361622`** ($k=32$) | **Proves $k = 1..12$ strictly `< 0 < tau`** (`k=12`: `-0.105997` `pure`, `-0.096968` `w3+w5`) |
| `d=3` LP + exact $L_7(10, k)$ + Chunk 4 $\alpha_0(W_S)$ | **`+3.356484`** ($k=31$) | Trims $k=32$ to `+3.333498`, $k=33$ to `+3.217045` |
| Exact `K_8` clique LP for local score $f_0(0)$ | `+1.626927` | Local vertex score can be strongly positive (e.g. all 6 of `002`) |

*Note:* Adding an explicit adjacent-pair projection $Z_t \cup Z_{t+1} \in \mathrm{conv}(V_7)$ to `s4.assemble_lp` left all `k = 12..33` bounds unchanged to 12 decimals (already implied by Chunk 4's `2D_P2`).

---

## 3. Exact C++ Layer Enumeration (`k = 35, 34, 33, 32`)

### 3.1 Symmetry-Reduced Soundness & Mandatory Self-Test
Any $I \in \mathrm{IS}(C_7^{\boxtimes 3})$ of size $k$ partitions along axis 0 into 7 independent sets $Z_0, \dots, Z_6 \subseteq C_7^{\boxtimes 2}$ satisfying $Z_t \cap N_{C_7^2}[Z_{t+1}] = \emptyset$ and $s_t + s_{t+1} \le 10$ ($\sum s_t = k$).
- Applying $D_7$ on axis 0 maps $(s_0, \dots, s_6)$ to its canonical profile representative, oriented so $s_0 + s_1 = 10$ (which holds for **100% of all profiles with $k \ge 32$**!).
- Applying $D_4 \ltimes \mathbb{Z}_7^2$ on $(x_1, x_2)$ maps $Z_0 \cup Z_1$ to **one of the `3` canonical $I_{10}$ orbits** (`980` total $I_{10}$ sets, `200` containing `0`).
- **Self-test (`bnb_anew selftest`):** **`PASS`** — exact $C_7^{\boxtimes 2}$ independent-set counts containing `0` for $k = 1..10$: `[1, 40, 636, 5188, 23460, 59592, 82408, 56552, 14895, 200]`, $\alpha(C_7^{\boxtimes 2}) = 10$, `|all_I10| = 980`, `|canon_I10| = 3`.
- **Zero lossy pruning:** Every conflict check runs both via closed-neighborhood bitmasks and explicitly during leaf orbit counting.

### 3.2 Exact Results
1. **$k = 35$ (`1` profile, `0.016 s`):** **`0` independent sets** (`PROVED_EMPTY`).
2. **$k = 34$ (`4` profiles, `0.196 s`):** **`0` independent sets** (`PROVED_EMPTY` — independent sub-0.2 s proof of $\alpha(C_7^{\boxtimes 3}) \le 33$!).
3. **$k = 33$ (`20/20` profiles, `0` skipped, `4,568` ISs, `1,013` unique orbit vectors):**
   - **4-way byte-for-byte cross-verification:** `bnb_anew` (orig, `37.86 s`), `bnb_anew` ($I_{10}$-ext, `66.25 s`), `bnb_anew` (MRV + $I_{10}$-ext, `15.88 s`), and `bnb_anew_i9` (MRV + $I_{10}$ + $I_9$-CSR, `87.90 s`) produced **byte-identical** `1,013` unique orbit vectors.
   - **Pool coverage:** **`49 / 49` (`0` missing)** of Chunk 6's `pool_v4` $k = 33$ vectors lie inside our exact `1,013`-vector set (`+964` new verified exact vectors!).
   - **`EXACT_MAX_PURE = -0.103759129747045`**, **`EXACT_MAX_W3W5 = -0.104983094616769`** (verified `0`-conflict witness: layers `[6, 4, 6, 4, 4, 5, 4]`, counts `[33, 30, 4, 116, 48, 16, 66, 68, 142, 114, 50, 152, 36, 24, 58, 120, 12]`).
4. **$k = 32$ (`76/76` profiles, `0` skipped, `32,908,031` ISs, `3,457.86 s` total):**
   - `profs [0, 40)` (`bnb_anew`, `44.34 s`): `3,250,221` ISs, `max_pure = -0.142927`, `max_w3w5 = -0.143224`, `found_ce = NO`.
   - `profs [40, 60)` (`bnb_anew`, `176.18 s`): `6,565,939` ISs, `max_pure = -8.84e-15`, `max_w3w5 = +5.03e-15`, `found_ce = NO`.
   - `profs [60, 76)` (`bnb_anew_i9`, `3,237.34 s`): `23,091,871` ISs, `max_pure = -8.84e-15`, `max_w3w5 = +5.03e-15`, `found_ce = NO`.
   - **`EXACT_MAX_PURE = -8.84e-15` (tight face `0`), `EXACT_MAX_W3W5 = +5.03e-15` (tight face `0`)** (verified `0`-conflict witness: layers `[5, 5, 5, 4, 4, 5, 4]`, counts `[32, 30, 0, 106, 48, 14, 62, 70, 142, 112, 42, 134, 26, 22, 58, 116, 10]`, matching Chunk 5's `pool_v3` tight-face vertex identically!). Tight face `0` was attained on `prof 50`, `51`, `66`, and `72`, with **zero violations** across all `32,908,031` sets.

---

## 4. Pool Expansion (`c7_3_pool_v5.npz`) & `d = 6 @ ϑ` Re-Separation

Adding the **`+964` brand-new exact $k = 33$ orbit vectors** expands the verified pool from `31,235` (`pool_v4`) to **`32,199` (`pool_v5`)**:
- `pool_v5_max(a_new_pure) = 0.0`, `pool_v5_max(a_new_w3w5) = +7.11e-15`.
- `d = 6 @ ϑ` re-separation on `pool_v5`:
  - `pure`: **`L1 = 1.838056e-05`**, `pseudo = +0.023949` (down slightly from `pool_v4`'s `1.840738e-05`)
  - `w3+w5`: **`L1 = 1.829696e-05`**, `pseudo = +0.023856`
- `d = 6` inner-pool lower bound: **`rho_max >= 3.317618` (`M >= 1333.3937`)**, unchanged to 6 decimals.

---

## 5. Exact Open Gap (`k = 13..31`)

- **`k = 13..31`** (`19` sizes) remain **`OPEN`**, with the `d=3` LP upper bound rising from **`+0.118271`** (`k = 13`) to **`+3.357986`** (`k = 31`; `+3.356484` with `L_7(10,31)+alpha_0`).
- **Why pure enumeration stops at $k = 32$:** $k = 32$ already contains `32.9M` symmetry-reduced independent sets (`prof 76` alone had `9.43M` ISs in `798 s`). For $k = 31$, `231/232` profiles still have $n_{10} \ge 1$ (and the single $n_{10} = 0$ profile `(4,5,4,5,4,5,4)` has six $I_9$ pairs), while `k = 13..30` require a **much tighter sound quadratic upper bound** (e.g., exact `P_3`/Lasserre cuts or a branch-and-bound lower-relaxation bound strictly sharper than the $+3.36$ `d=3` LP and $+8.18$ PSD shift).
- **Immediate target:** $k = 13$ (`LP_ub = +0.118271`) and $k = 14$ (`LP_ub = +0.346004`) are close enough to $\tau = +0.022992$ that a single sharper 3D/2-layer valid inequality could close them next; $k = 26, 27, 28$ sit on the `a_new = 0` tight face and are the decisive combinatorial frontier.
