# Move 1 Report — `T2-1` Piecewise-Linear Convex-Envelope `R_{conv-J}` & Stay/Move–Chiral Split

**Script:** [`move1_t2_1_rconvj.py`](move1_t2_1_rconvj.py) · **Data:** [`results_move1.json`](results_move1.json)  
**Target Seam:** `S1` (all-$n$ `u_1`-face entropy on $\mathcal{P}_n = \Delta(\mathbb{Z}_7^n) \cap \ker(A_n)$)  
**Runtime:** `2.988 s` (`python3 -B -W error`, single-threaded, zero warnings)  
**Verdict:** **`PASS`** (strictly survives every saved `n = 3, 6, 9, 12` witness AND every permutation sweep!)

---

## 1. Exact Baseline Reproduction Check

All published baselines from `PHASE27_SYNTHESIS.md` and `PHASE46_SYNTHESIS.md` reproduced to `< 1e-8` (all 23 assertions pass, plus exact `C_5^2` calibration `0.000000`):
- `phi3_conv` inequality grid (`10,001` points on `[1/3, 1]`): `max_viol(-ln c <= phi3_conv(c)) = 0.0`, `max_viol(phi3_conv(c) <= phi3(c)) = 2.22e-16`, `a_+` branch verified minimum across `[1/3, 1/2)`.
- `n=12_A`: `|S(K)| = 171` (note: `D=171` in Phase 46 denotes `|S(K)|` including `0`, `170` nonzero elements).
- `n=12_B`: 0-indexed `K_B[3][7]: 0 -> 5` yields `|S(K)| = 149`, `R_2 = -0.012314902275`, `R_phi = +0.658238108061`, `H - L = +1.176138541482` (exact match).

## 2. Exact Results Across All Witnesses (Default Order)

| Witness | `|S(K)|` | `E[a]` | `H - L` | `R_phi` | `R_conv` | **`R_conv_J`** | `R_2` | `R_J` | `R_full` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_sq_ctrl` | `1` | `0.000000` | `0.000000` | `0.000000` | `0.000000` | **`0.000000`** | `0.000000` | `0.000000` | `0.000000` |
| `n3_base` | `3` | `0.764248` | `0.294035` | `0.152491` | `0.121328` | **`0.121328`** | `0.081251` | `0.081251` | `0.081251` |
| `n6_K` | `13` | `2.012287` | `0.588069` | `0.328820` | `0.247724` | **`0.243753`** | `0.190253` | `0.105649` | `-0.065347` |
| `n6_Kstar` | `11` | `1.770392` | `0.588069` | `0.328195` | `0.172585` | **`0.172585`** | `0.030747` | **`-0.020398`** | `0.048171` |
| `n9_direct` | `27` | `2.292744` | `0.882104` | `0.457472` | `0.363984` | **`0.363984`** | `0.243754` | `0.243754` | `0.243754` |
| `n9_K+n3` | `39` | `2.776535` | `0.882104` | `0.481311` | `0.369052` | **`0.365081`** | `0.271505` | `0.186900` | `0.015904` |
| **`n12_A`** | `171` | `4.128111` | `1.176139` | `0.631184` | `0.222931` | **`0.217911`** | **`-0.091654`** | **`-0.154220`** | **`-0.200704`** |
| **`n12_B`** | `149` | `3.931517` | `1.176139` | `0.658238` | `0.295678` | **`0.293308`** | **`-0.012315`** | **`-0.053208`** | **`-0.096185`** |

## 3. Permutation Sweeps (`720` Exhaustive on `n=6`; `2,000` Seeded + Greedy Swap on `n=12`)

| Witness | `R_conv_J` `[min, max]` | `R_conv` `[min, max]` | `R_phi` `[min, max]` |
|---|---|---|---|
| `n6_K` (`720` exact) | **`[+0.163653, +0.317462]`** | `[+0.191075, +0.374436]` | `[+0.327327, +0.479989]` |
| `n6_Kstar` (`720` exact) | **`[+0.172206, +0.495550]`** | `[+0.172206, +0.495798]` | `[+0.312163, +0.558079]` |
| `n12_A` (`2000`+swap) | **`[+0.217911, +0.796232]`** | `[+0.222931, +0.873196]` | `[+0.615708, +1.043166]` |
| `n12_B` (`2000`+swap) | **`[+0.271739, +0.978105]`** | `[+0.295678, +0.980104]` | `[+0.607187, +1.122329]` |

**Striking structural finding:** Even with Jensen applied inside $\varphi_3^{\mathrm{conv}}$, the Jensen loss `R_conv - R_conv_J` is tiny (`0.0040` on `n6_K`, `0.0000` on `n6_Kstar`, `0.0050` on `n12_A`, `0.0024` on `n12_B`), while `R_conv_J` outperforms `R_2` by **`+0.309565`** on `n12_A` and **`+0.305623`** on `n12_B`!

## 4. Exact Stay/Move–Chiral Profile (`sum(S_i + chi_i) == H - L` to `<= 2.22e-16`)

| Witness | `sum_S` (Stay/Move) | `sum_chi` (Chiral $\pm 1$) | Chiral Share | Tail Deterministic Move Coords |
|---|---:|---:|---:|---|
| `n6_K` | `+0.029491` | **`+0.558578`** | **`95.0%`** | `t=4,5` (`mv1 = 0.339, 0.386`, `chi = 0`) |
| `n6_Kstar` | `+0.120655` | **`+0.467415`** | **`79.5%`** | `t=4,5` (`mv1 = 0.339, 0.196`, `chi = 0`) |
| `n12_A` | `+0.241661` | **`+0.934477`** | **`79.5%`** | `t=8..11` (`mv1 = 0.339, 0.281, 0.386, 0.281`, `chi = 0`) |
| `n12_B` | `+0.248648` | **`+0.927490`** | **`78.9%`** | `t=7..11` (`mv1 = 0.386, 0.255, 0.339, 0.149, 0.196`, `chi = 0`) |

**Key takeaway for Move 3a:** `R_conv_J` survives cleanly and unlocks a **pure 2-slope linear dual** (choice of $m_i \in \{2\ln 2,\, 6\ln(3/2)\}$ per coordinate!) directly over the scalar conditional collision expectation $\mathbb{E}_q[C_i]$ — with **almost zero Jensen loss**. Next test (Move 3a): stress-test `R_conv_J` on `d = 12..24` adversarial hitting-plane crystals (and non-crystal extreme points of $\mathcal{P}_n$) + test fixed-slope duals. *(Note: `R_conv_J` still vanishes on $\vartheta^n$-codes and does not by itself prove $\Theta(C_7) < \vartheta(C_7)$.)*
