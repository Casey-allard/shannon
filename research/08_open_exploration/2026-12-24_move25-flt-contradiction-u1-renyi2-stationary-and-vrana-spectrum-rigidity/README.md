# Move 25 — FLT-Contradiction Dual Attack: `u_1`-Face Rényi-2 Collision Floor & Stationary Polytope $\mathcal{P}_k^{\mathrm{stat}}$ (Dir 1) + Vrana Rigidity LP & New `H <= C_7` Pinch Graphs Beating `H_8` (Dir 2)

| Field | Value |
| :--- | :--- |
| Status | closed (`PASS 56/56`, zero-shared-code `-B -W error`) |
| Started | 2026-12-24 |
| Question | FLT-contradiction dual attack: (1) assume $\Theta(C_7) = \vartheta(C_7)$ -> test `||p||_2^2 <= 7^{-2n/3}` & stationary cylinder polytope $\mathcal{P}_k^{\mathrm{stat}}$ (`k = 2, 3, 4`); (2) assume $\Theta(C_7) < \vartheta(C_7)$ -> Vrana asymptotic-spectrum $\Delta(\mathcal{G})$ rigidity LP around $C_7$ & exact clique-chain co-homomorphism pinch hunt $H \le C_7$ beyond `H_8 = 3.301694` |
| Builds on | [`Move 24`](../2026-12-24_move24-routeb-bt-towers-and-s1-p2star-symmetrized-u1face/README.md) · `PHASE 8` (`||p||_2^2 <= 7^{-2n/3}`) · Bucket 43 (`H_8 <= C_7`) |
| Assumption it breaks | Replaces fixed-$k$ Sherali-Adams relaxations (sealed by `Thm 24-1`) with full-spectrum `u_1`-face collision/stationarity rigidity (Dir 1); replaces blind graph guessing with the exact 1-line clique-chain characterization $H \le C_7 \iff V(H) = \bigsqcup_{i \in \mathbb{Z}_7} K_i$ with every $K_i \cup K_{i+1}$ a clique (Dir 2). |

## Summary of Results (`wick` CPU, `CUDA_VISIBLE_DEVICES=""`)

Verified independently locally by [`checks/verify_move25.py`](checks/verify_move25.py) (**`56/56 PASS`**, single-threaded `-B -W error`). Remote `wick:/home/callard/shannon/scratch/move25_work/` deleted and `wick` git tree clean.

---

### 1. Track 25A — Direction 1 ($\Theta = \vartheta \implies$ Contradiction): Rényi-2 Floor & $\mathcal{P}_k^{\mathrm{stat}}$

Script: [`move25a_dir1_renyi2_and_stationary_wick.py`](move25a_dir1_renyi2_and_stationary_wick.py) · Output: [`move25a_dir1_renyi2_and_stationary_wick_out.json`](move25a_dir1_renyi2_and_stationary_wick_out.json) (`192.8 KB`, `10.93s`).

#### 1.1 Exact Frank-Wolfe `max ||p||_2^2` vs `7^{-2n/3}` (**Zero `C_7` Violations Across `16/16` Tests!**)

| Family | `n` | `max ||p||_2^2` | Ratio vs `q^{-2n/3}` | `H_2 / n` | `H_2 / n - ln vt` | `supp` | `marg_err` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `full_C7` | `1` | `0.230851` | `0.8448x` | `1.465983` | `+0.266721` | `5` | `3.0e-16` |
| `full_C7` | `2` | `0.063173` | `0.8459x` | `1.380938` | `+0.181676` | `21` (`p_2*`) | `7.6e-16` |
| **`full_C7`** | `3` | **`0.020408`** | **`1.0000x`** | **`1.297273`** | **`+0.098012`** | **`49` (`H_3`)** | `6.9e-17` |
| `G_neg_C7` | `2, 3, 4` | `0.0632, 0.0168, 0.00415` | `0.8459, 0.8212, 0.7436x` | `1.381, 1.363, 1.371` | `>= +0.1637` | `21, 125, 625` | `<= 5.7e-14` |
| `S_n_C7` | `2, 3, 4` | `0.0613, 0.0163, 0.00442` | `0.8205, 0.7987, 0.7918x` | `1.396, 1.372, 1.356` | `>= +0.1564` | `23, 134, 646` | `<= 2.5e-14` |
| `B_n_C7` | `2..4` | `p_1^n` (`0.0533, 0.0123, 0.00284`) | `0.7136 -> 0.5092x` | `1.4660` | `+0.2667` | `25, 137, 625` | `<= 2.3e-16` |
| **`B_n_C7`** | `5, 6, 7, 8` | `6.84e-4 .. 9.77e-6` | **`0.4487 -> 0.3140x`** | **`1.458 -> 1.442`** | **`+0.258 -> +0.243`** | `4.5K .. 1.05M` | `<= 8.0e-8` |
| `full_C5 (G1)` | `2, 3, 4` | `0.2, 0.0657, 0.04` | `1.71, 1.64, 2.92x` | `0.8047, 0.9077, 0.8047` | **`0, +0.103, 0`** | `5, 18, 25` | `<= 9.6e-16` |
| `B_n_C5 (G1)` | `2..8` | `p_1^n` | `1.064 -> 1.282x` | `1.041892` | `+0.237174` | `9 .. 6,561` | `<= 4.1e-16` |

- **Notable discovery on `B_n_C7`:** Unlike `min Lambda_n` and `min H_gap` (where `p_1^{\otimes n}` held through `n = 8` in Move 24B), for **`max ||p||_2^2`**, `B_n`-symmetric vertices **strictly beat `p_1^{\otimes n}` starting at `n = 3` and `n = 5..8`** (`H_2/n`: `1.4660 -> 1.4421` at `n = 8`), yet still stay **far below** `7^{-2n/3}` (`0.3140x` at `n = 8`, `+0.2428` above `ln vt_7`!).

#### 1.2 Exact Stationary Shift-Invariant Cylinder Polytope $\mathcal{P}_k^{\mathrm{stat}}$

| Case | `max ||p||_2^2` (`ratio`) | `min H(mu_k)/k - ln vt` (`supp`) | `min h_k = H(mu_k) - H(mu_{k-1})` (`vs ln vt`) | `stat_err` |
| :--- | :---: | :---: | :---: | :---: |
| `stat_full_C7^2` | `0.063173` (`0.8459x`) | **`0.224005`** (`21`, `p_2*`) | `0.914422` (`-0.284840`) | `2.8e-17` |
| **`stat_full_C7^3`** | **`0.020408` (`1.0000x`)** | **`0.098012`** (`49`, **`H_3`**) | **`0.000000`** (`-1.199262`) | `0.0e+00` |
| `stat_C4inv_C7^4` | `0.004155` (`0.7450x`) | `0.236399` (`619`) | `0.568683` (`-0.630579`) | `0.0e+00` |
| `stat_full_C5^2 (G1)` | `0.200000` (`1.7100x`) | **`0.000000`** (`5`, `I_5`) | **`0.000000`** (`-0.804719`) | `4.2e-16` |
| `stat_full_C5^3 (G1)` | `0.061944` (`1.5486x`) | `0.167004` (`25`) | `0.217312` (`-0.587407`) | `6.0e-16` |
| `stat_C4inv_C5^4 (G1)` | `0.023183` (`1.6947x`) | `0.165962` (`73`) | `0.000000` (`-0.804719`) | `0.0e+00` |

- **Key structural insight:** Both `p_2*` (`n=2`) and `H_3` (`n=3`) are **exact shift-stationary** processes (`stat_err <= 2.8e-17`). Finite-order conditional entropy rate $h_k$ can drop to **`0`** (`H_3` is deterministic `X_3 = f(X_1, X_2)`), whereas the **block** entropy gap $H(\mu_k)/k - \ln \vartheta_7$ remains strictly `>= ln(49)/3 - ln vt_7 = 0.098012` everywhere tested.

---

### 2. Track 25B — Direction 2 ($\Theta < \vartheta \implies$ Contradiction): Vrana Rigidity LP & **11 New `H <= C_7` Pinch Graphs Beating `H_8`**

Script: [`move25b_dir2_vrana_rigidity_and_pinch_wick.py`](move25b_dir2_vrana_rigidity_and_pinch_wick.py) · Output: [`move25b_dir2_vrana_rigidity_and_pinch_wick_out.json`](move25b_dir2_vrana_rigidity_and_pinch_wick_out.json) (`73.2 KB`, `7.53s`).

#### 2.1 14-Graph Vrana Rigidity Polytope (`79` exact co-hom edges, exact `chi_f(Gbar)` LP)
- **Universal free Vrana bounds** (`Phi(Kbar_m)=m`, `A<=B`, `Phi(G)Phi(Gbar)>=|V|`, `alpha/Theta LB`, `chi_f(Gbar)` UB):
  - `C_7`: `[3.258841, 3.500000]` · `Cbar_7`: `[2.000000, 2.333333]` · `H_8`: `[3.000000, 3.500000]`
  - Verified `Cbar_7 <= C_7` (homomorphism `C_7 -> Cbar_7` via `x -> 2x mod 7`) and `C_7 </= Cbar_7`.
- **With `Phi <= vartheta`:** `C_7` and `Cbar_7` pin tightly to `[3.31766720, 3.31766721]` and `[2.10991626, 2.10991627]` (matching `C_7 * Cbar_7 = 7`).

#### 2.2 New Co-Homomorphism Pinch Graphs $H \le C_7$ ($C_7 \not\le H$ Unconditionally!) Strictly Beating `H_8 = 3.301694`

Using the exact 1-line clique-chain characterization $H \le C_7 \iff V(H) = \bigsqcup_{i=0}^6 K_i$ with every $K_i \cup K_{i+1}$ a clique in $H$:

| Graph | Source | `v` | Fibers | `vartheta(H)` | Gap vs `vt_7 = 3.317667` | `vartheta(Hbar)` | `alpha(H)` | `C_7 <= H`? |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`H_8` *(old Bucket 43 best)*** | `Paley(17)[S_8]` | `8` | `[1,2,1,1,1,1,1]` | `3.30169438` | `0.015973` | `3.000000` | `3` | NO |
| `Paley(29)[S_12]` | `Paley(29)` | `12` | `[2,1,2,2,2,2,1]` | `3.30635200` | `0.011315` | `4.025753` | `3` | NO |
| **`Paley(37)[S_12]`** | **`Paley(37)`** | `12` | `[1,2,2,2,2,2,1]` | **`3.30851852`** | **`0.009149` (`1.75×` tighter!)** | `4.187159` | `3` | **NO** |
| **`H_9` (`SA_v9`)** | **General `H<=C_7`** | **`9`** | `[2,1,1,2,1,1,1]` | **`3.31353864`** | **`0.004129` (`3.87×` tighter!)** | **`3.000000`** | `3` | **NO** |
| **`H_12` (`SA_v12`)** | **General `H<=C_7`** | `12` | `[2,2,2,2,2,1,1]` | **`3.31472349`** | **`0.002944` (`5.43×` tighter!)** | `5.000000` | `3` | **NO** |

- **11 distinct graphs strictly beat `H_8`** (verified independently via clique-chain certificate + exact `CLARABEL` $\vartheta(H) < \vartheta(C_7)$, which unconditionally proves $C_7 \not\le H$ by Lovász monotonicity).
- **Honest scope caveat:** `H_9` (`v = 9`, `vt_bar = 3.0` exact, gap `0.004129`) and `H_12` (`v = 12`, gap `0.002944`) dramatically tighten the **$\vartheta$-pinch** for any $\vartheta$-like / SDP-like invariant below `C_7`, while for **non-$\vartheta$ universal Vrana points $\Phi \in \Delta(\mathcal{G})$**, they only bound $\Phi(C_7) \ge \Phi(H) \ge \alpha(H) = 3$ until higher-power $\alpha(H^k)^{1/k}$ or $\Theta(H)$ is proved above `3.258841`.
- **Sub-exp 2C (`Cbar_7^2 <= W`):** None of `Paley_13, Paley_17, Circ13_124` accept `Cbar_7^2 <= W`.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| Zero `C_7` violations of `||p||_2^2 <= 7^{-2n/3}` across `16/16` tests (`full n=1..3`, `G_neg/S_n n=2..4`, `B_n n=2..8`); `full_C7^3` saturates `1.0000x` at `H_3` | numerical (exact FW vertices) | `move25a_dir1_renyi2_and_stationary_wick_out.json` | `verify_move25.py` (`PASS`, all 29 L2 replays) | `C_5 G1`: `n=2,4 -> 1.71, 2.92x` |
| `P_k^stat`: `p_2*` (`H/2-lnvt=0.2240`) & `H_3` (`H/3-lnvt=0.0980, h_3=0`) are exact shift-stationary | numerical (exact FW) | `move25a_dir1_renyi2_and_stationary_wick_out.json` | `verify_move25.py` (`PASS`, all 18 stat replays) | `C_5 G1` `P_2^stat -> I_5 (0, 0)` |
| 14-graph Vrana rigidity LP (`79` edges) & **11 new `H <= C_7` pinch graphs beating `H_8`** (`Paley(37)[S_12]=3.308519`, **`H_9=3.313539 (vt_bar=3)`**, **`H_12=3.314723`**) | computer-assisted (exact clique-chain + `CLARABEL`) | `move25b_dir2_vrana_rigidity_and_pinch_wick_out.json` | `verify_move25.py` (`PASS`, 27 maps + LP + top 4) | `H_8 = 3.301694`, `C_7 = 3.317667` |

## Closing summary

- **FLT Direction 1 (`u_1`-face):** `||p||_2^2 <= 7^{-2n/3}` survives **every single test** (`16/16`, `H_3` exact equality at `n = 3`, `B_n` down to `0.3140x` at `n = 8` even while beating `p_1^n` starting at `n = 3`!). Next: **attack a proof of `||p||_2^2 <= 7^{-2n/3}` on $\mathcal{P}_n$** (note `B_n` beats `p_1^n` at `n = 5..8` — inspect the `Bn_C7^5..8` maximizers!) and extend `P_k^stat` to `k = 4, 5` with `G_k^{\mathrm{neg}}` or `H_3`-like cyclic subgroups.
- **FLT Direction 2 (`Delta(G)` pinch):** We lifted the `H <= C_7` $\vartheta$-pinch **`5.4×` closer to $\vartheta(C_7)$** (`H_8: 3.301694 -> Paley(37)[S_12]: 3.308519 -> H_9: 3.313539 (vt_bar=3!) -> H_12: 3.314723`). Next: **compute `alpha(H_9^2)`, `alpha(H_9^3)`, `minrk_{F_p}(H_9)`, and `alpha_q(H_9^2)`** to test whether `H_9` actually lifts the *non-$\vartheta$* Vrana lower bound $\Phi(C_7) \ge \Phi(H_9)$ above `3.0` (and check whether `H_9` has `H_9 <= H_12` or `alpha(H_9^k)^{1/k} > 3.258841` — which would also be a new **lower bound** on `C_7`!!).
