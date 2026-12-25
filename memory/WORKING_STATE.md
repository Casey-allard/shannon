# $\Theta(C_7)$ — Live Working State

_Refreshed: 2026-12-25 (post-Move 58). Compact live state (< 6 KB); archives: [`2026-12-22`](archive/WORKING_STATE_2026-12-22.md), [`2026-12-18`](archive/WORKING_STATE_2026-12-18.md)._

## Ground Truth Corridor (Unchanged)

$$\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$

- **Lean 4 lower bound:** `3.258840066218353` ([`ShannonC7/Main.lean`](../ShannonC7/Main.lean), 74 files, 20,010 thms, `0 sorry`).
- **`d = 700` `C23` lower checkpoint:** `3.2588407547461085` (Cycle24A `3.2588407547489267`; ext `3.258840854198368...`, not re-audited).
- **Lovász theta upper:** `3.3176672073940954` (`vt(Cbar_7)=2.109916264437976...`; `F_0=1.5724165...`; `u_1=0.554958132`; log-gap `0.0178903522`).
- **Status:** Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.

## Key Verified Benchmarks (Snapshot)

- **Classical `alpha(C_7^d)`:** `d=1:3 · 2:10 · 3:33 · 4:>=108 · 5:>=367 · 6:>=1,120 · 7:>=3,686 · 8:>=12,143 (3.239968) · 10:>=134,753` (Lean where certified).
- **Quantum (`B49`):** `alpha_q(C_7^2)=10`, `alpha_q(C_7^3)<=35<vt^3`; `core_NPA2`: `C_7^2=10.302820`, `C_7^3=35.549779` (`r_{2->3}=0.4142`).
- **Quotients:** `Q_H` (`49v`, `vt=5.216755`, `alpha(Q_H^2)=21`, **one-way**: $\Theta(Q_H)=\vartheta(Q_H)\implies\Theta(C_7)=\vartheta(C_7)$); `H_8<=H_9<=H_12b<=H_12<=C_7` (`3.301694, 3.313539, 3.314723`).
- **M58 (`33/33`, `AST=0`, `WICK_CLEAN`, [`README`](../research/08_open_exploration/2026-12-25_move58-fiber-tower-proof-irreducible-codes-and-continuous-u1-cone/README.md)):** **PROVED `Thm 58-A1`** (all-$c$ fiber towers `q_k<=0, mu>=mu_hp`); `34,031` tight (`2,754` irred `wt3=0`, thru `n=18,c=6`) `0` cex; **`CONTINUOUS_CONE_HOLDS`** (`C_7^{3,6}=0.254749`); `avg_d0` **KILL**.
- **M57 (`38/38`, `eedac003a`):** `Thm 57-A1` line formula; `m_3+m_4<=c` closes `n=9`; `n=15` `6,137/6,137` `R_k<=0`.
- **M56 (`65/65`, `87af2f304`):** `n=12,c=4` `6,668/6,668` `R_k<=0` + `n=7` `5,247/5,247`; `rho_{S_2/1}` & `e58_k1/k0` **KILL**.
- **M55 (`31/31`, `8e0c91c43`):** **PROVED `Thm 55-A1`** (`n=6,c=2`, `207/207`); `n=9` `400/400` `R_k<=0`; `Cov(Y_Lov)` **KILL**.
- **M54 (`28/28`, `fa386b28e`):** **PROVED** `Thm 54-A1/A2` (`T1-C1` uniq **REFUTED**: `16` twists); `54-B` void-escape **KILL** (`g<=1.013`).
- **M53 (`43/43`, `0f0fda36b`):** `T1-C1` `0` cex `n<=10`; `V_Q`, `S_n`-carve (`k=n`), & non-prod `I+T` **KILL**.
- **M51 (`39/39`, `AST=0`, `4d0704fd8`):** `S87^2=0.0008087` (`C_7^6@0.60`), Galois `u_2=2.247>1`, `k=1` `O(1)` sat., crossover `s_0~0.62`; `51-A/B` neg; `51-D` `C_7^2=10.769@0.58/10.258@1.0`.
- **M50 (`23/23`, `6776ff24d`):** `M-T4-1 s_0=0.580 bar_mu=0.163–0.172`; `CLOSE_NAIVE_T1_RII`.
- **Conv 12 (`8/5/7/2`, `50723b2c7`):** `M-T4-1a` proved (zero `C_1/G2`); killed naive `W_B0_frac->0` & `M-T4-2 >=80% w_2/n`.
- **M49 (`35/35`, `486daa4d8`):** `49A` `DEP_QHP_COSET_LIFT` (`(Q_H^+)^2 in [17,20]`, `Q_H^+xC_7^2=43`, `Q_H^3=84`); `49B` `C_1>=0` `s>u_1`, `CLOSE_T1_2_WY_U3`.
- **M48 (`63/63`, `3d3c9acdd`, [`README`](../research/08_open_exploration/2026-12-25_move48-s29-tracial-npa2-d3-and-qhp-sq-compression/README.md)):** `48A` `d=2` `S29-A1.2` certified, `Cbar_7^3` SCS wall; **`48B`:** `(Q_H^+)^2 in [20.25,20.5]` (`RIG_UB<0`, `r_{1->2}=1.0775`) `=>` `alpha<=20<21`.
- **M47 (`47/47`, `f1654a7fb`):** `47A` `p=1` `KF_chiral`, `T4-KILL-1`, `Q_{H_0}≅Q_H`; `47B` `CLOSE_T4_C11_1`; `47C` `OUTCOME_B`.
- **Conv 11 (`6/7/5/4`, `efab448b8`):** **HALT** `H_9^k/H_12^k` polish & weaker `B49`; **`T4-KILL-1`** kills `Phi_Sh/psi_n/T2-1/M-T3-1`; `H_0^perp==H_3` (`17/32` DFT).
- **M46 (`21/21`, `43c46a775`) · M45 (`21/21`, `72fceb721`):** `H_9^4` best `119.984915`; `S_1/S_2` MILP killed `d>=4`.
- **M41–44 · Conv 10 (`270b77785`):** `Phi_R2`/`Phi_flat`/`Track M`/`RLT-3 A2`/`Cay(S_7)` killed; `Q_H^+` (`32`-reg); `B46 p*=0.1238`.
- **M38–40 · Conv 9 · M31–37 · Conv 8 · M24–30:** `H_9^{2,3}=3.3087/3.3089`, `Q_H^3>=84`, `C_7^2xQ_H>=48`, **B51** (`IDel`), PZ refuted.
- **`wick` rule:** 32 CPU cores (`CUDA_VISIBLE_DEVICES=""`); **ZERO matmul** — ternary bitshifts+XOR+popcount+`uint8 Z/256Z` ONLY.
- **Obstruction matrix:** `49 closed + B49 (pos finite-d) + B50 (closed-dup-diag) = 51` ([`MAP`](../research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md), [`MATRIX`](../docs/OBSTRUCTION_MATRIX.json)).

## Current 6 Open Seams (Active Portfolio)

| Seam | Target | Branch / Status |
|---|---|---|
| **`S1`** | All-$n$ $u_1$-face `mu/n` floor (`RLT-3+off_0=0`, `T2-2`) or keying-inv Case B (`max|phat|^2`, `1D`) | **Active** ($\Theta < \vartheta$) |
| **`S2`** | Coupled localizer $V_d(C_7)^{1/d}$ & `core_NPA2` (`r_{3->4}<=0.00195` in Move 32) | **Deprioritized** |
| **`S3`** | Global non-PSD / non-positive-map / non-rank Vrana point escaping B16+B38+B39 | Upper ($\Theta < \vartheta$) |
| **`S4`** | $Q_H$ $\vartheta$-tightness (one-way) & `H_9^4` Schrijver asymptotic limit (`33A`) | Equality / Pinch |
| **`S5`** | Coupled $\vartheta_3^{S_3}$ asymptotics (B44) & unrestricted $\alpha^*(C_7^2)\in\{10,11\}$ | Moment / Quantum |
| **`S6`** | Proportional-rank mixed kernel (Track M) & weighted $C_5$ fixed-type gap (Track W) | Non-conic / Type |

## Navigation Hub

- **Concept map:** [`docs/MATHEMATICAL_ATLAS.md`](../docs/MATHEMATICAL_ATLAS.md) · **Open seams:** [`docs/SYNTHESIS_PLAYBOOK.md`](../docs/SYNTHESIS_PLAYBOOK.md) · **Strategy:** [`PLAN.md`](../PLAN.md)
- **Zero-bloat recall:** `python3 -B scripts/atlas_query.py --open-seams` · `python3 -B scripts/archive_search.py "<concepts>"`
- **Campaign registry:** [`research/README.md`](../research/README.md) (`research/campaigns.json`)

## Maintenance Rule

Update this file **only** when the certified corridor, a major theorem/refutation, or the seam table changes — never append session diaries.
