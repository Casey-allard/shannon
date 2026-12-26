# $\Theta(C_7)$ — Live Working State

_Refreshed: 2026-12-25 (post-Move 66). Compact live state (< 6 KB); archives: [`2026-12-22`](archive/WORKING_STATE_2026-12-22.md), [`2026-12-18`](archive/WORKING_STATE_2026-12-18.md)._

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
- **M66 (`23/23`, `AST=0`, `WICK_CLEAN`, [`README`](../research/08_open_exploration/2026-12-25_move66-c99-bitwise-c7n4-binary-search-and-shell-mu-z2-probe/README.md)):** C99 bitwise `M=343` nonlin `252/210` nz (`0.4296`), `M=245,294` fiber floor (`3430/1470,2058/882`); `C_5^3` 3-shell `LP-B2` viol; `C_7^4 Z_2` holds `1/343, 0.3226`.
- **M65 (`18/18`, `82f98a545`):** `C_5^3 Z_2` catches `29/625`; `C_7^4` FW `F_7*/Z_2^4/D_4` hold `1/343, 0.3226`; MILP `494k`-nnz wall.
- **M64 (`17/17`, `06076386b`):** `Thm 64-A1` `C_5^3` `|J|>=25`; FW `29/625` refuted cont. `Conj 63-A`; `min_mu=0.1843`; `C_7^7` `49`.
- **M63 (`45/45`, `c0fae6080`):** `C_5^{2..5}`/`C_7^{3..6}` Dyk `L^2=q^-ceil` (local max trap); Marginal-$L^2$ `C_7^5=0.3633, n=12: 0.0940`.
- **M62 (`27/27`, `d1e2108fc`):** `LP-B2` sqrt neg (`31%/56%`); `u>=0` `K_n^Gal` holds (`0.3633/0.2547`); `49|M` MILP dips (`0.1322@M490`).
- **M61 (`97/97`, `145d358c3`):** `Thm 61-A1` 8 `Fraction` certs (`1/49,5/1029,5/2401,13/21609`); `Barrier 61-A2` `LP-A=B1->vt7`, `LP-B2 mu~n^-3`; `C_5` cal exact.
- **M60 (`15/15`, `350ff999d`):** `Thm 60-A1` `K_3^Gal` axis proof; `K_4^Gal` `5/1029`, PGA `=H^⊥xV_1`; `n=15` irred `+0.084`; `Thm 60-B1` `56/56` `L_6`-towers.
- **M59 (`20/20`, `1fc4e035d`):** Fixed 58B erratum; `K_3^Gal` `M=35,42` `INFEAS`; irred `+0.020->+0.056`.
- **M56 (`65/65`, `87af2f304`):** `n=12,c=4` `6,668/6,668` `R_k<=0` + `n=7` `5,247/5,247`; `rho_{S_2/1}`/`e58` **KILL**.
- **M55 (`31/31`, `8e0c91c43`):** `Thm 55-A1` (`n=6,207/207`); `n=9` `400/400` `R_k<=0`; `Cov(Y_Lov)` **KILL**.
- **M54 (`28/28`, `fa386b28e`):** `Thm 54-A1/A2` (`T1-C1` uniq **REFUTED**: `16` twists); `54-B` **KILL**.
- **M53 (`43/43`, `0f0fda36b`):** `T1-C1` `0` cex `n<=10`; `V_Q`, `S_n`-carve, non-prod `I+T` **KILL**.
- **M51 (`39/39`, `4d0704fd8`):** `S87^2=0.000809`, Galois `u_2=2.247>1`, `s_0~0.62`; `51-D` `C_7^2=10.769@0.58`.
- **M50 (`23/23`, `6776ff24d`):** `M-T4-1 s_0=0.580 bar_mu=0.163–0.172`; `CLOSE_NAIVE_T1_RII`.
- **Conv 12 (`8/5/7/2`, `50723b2c7`):** `M-T4-1a` proved; killed naive `W_B0_frac->0` & `M-T4-2`.
- **M49 (`35/35`, `486daa4d8`):** `(Q_H^+)^2 in [17,20]`, `Q_H^3=84`; `C_1>=0` `s>u_1`, `CLOSE_T1_2_WY_U3`.
- **M48 (`63/63`, `3d3c9acdd`):** `S29-A1.2` `d=2` cert, `Cbar_7^3` wall; `(Q_H^+)^2<=20`.
- **M47 (`47/47`, `f1654a7fb`):** `KF_chiral`/`I_3^ch`, `T4-KILL-1`, `CLOSE_T4_C11_1`, `OUTCOME_B`.
- **Conv 11 (`efab448b8`) · M45–46 · Conv 10 (`270b77785`) · M38–44 · M24–37:** **HALT** `H_9/H_12` polish; `T4-KILL-1`; `H_0^perp==H_3`; `Q_H^+`; `B46`/`B51`.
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
