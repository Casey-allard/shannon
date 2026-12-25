# $\Theta(C_7)$ — Live Working State

_Refreshed: 2026-12-25 (post-Move 48). Compact live state (< 6 KB); archives: [`2026-12-22`](archive/WORKING_STATE_2026-12-22.md), [`2026-12-18`](archive/WORKING_STATE_2026-12-18.md)._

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
- **M48 (`63/63`, `AST=0`, `WICK_CLEAN`, [`README`](../research/08_open_exploration/2026-12-25_move48-s29-tracial-npa2-d3-and-qhp-sq-compression/README.md)):** `48A` `d=2` `S29-A1.2` certified (`C_5^2=5.0, Cbar_7^2<=4.059, C_7^2<=10.085`), `Cbar_7^3` SCS wall (`m=482k, nnz=56.4M`); **`48B`:** `(Q_H^+)^2` `core/cl in [20.25,20.5]` (`RIG_UB(20.5)=-1.20e-5<0`, **`r_{1->2}=1.0775>1.0`**!) `=>` `alpha((Q_H^+)^2)<=20<21=alpha(Q_H^2)` (M49A `[17,20]`).
- **M47 (`47/47`, `AST=0`, `f1654a7fb`, [`README`](../research/08_open_exploration/2026-12-25_move47-calibration-repair-cg-gate-and-b49-fourier/README.md)):** `47A` `p=1` `KF_chiral`, `T4-KILL-1`, `Q_{H_0}≅Q_H`; `47B` `CLOSE_T4_C11_1`; `47C` `OUTCOME_B` (`Za_B0` keeps `99.997%`, `Y1_B0` loses `100%`; `G_27=7.000001`).
- **Conv 11 (`6/7/5/4`, `efab448b8`, [`README`](../research/08_open_exploration/2026-12-25_convocation11-post-move46-contradiction-trajectory-review/README.md)):** **HALT** `H_9^k/H_12^k` polish & weaker `B49` (`S29-A1.2`: `C_7^2=10.063, Cbar_7^2=4.054`); **`T4-KILL-1`** kills `Phi_Sh/psi_n/T2-1/M-T3-1`; `H_0^perp==H_3` (`17/32` DFT); **M48–49**: A `30%` (`s>u_1`), B `30%` (`T1-1/T2-2`), `S4` `40%`.
- **M46 (`21/21`, `43c46a775`, [`README`](../research/08_open_exploration/2026-12-25_move46-frey-legendre-fekete-and-h9-h12-wedderburn/README.md)):** `C_7^{1..6}` Fekete `1.33e-14` (`psi_n` later killed `T4-KILL-1`); `H_12 min H_0[E]=+0.0115`, `H_12^2=10.9652`; `H_9^4 raw=119.9596`.
- **M45 (`21/21`, `72fceb721`):** fiber MILP **KILLED** `d>=4`; **BEST `H_9^4`: `119.984915` (`rt=3.30965`)**.
- **M44 (`26/26`, `0c721675e`):** `Phi_R2`/`Phi_flat` **KILLED**; `H_9^4 odd-F_1=120.0933`.
- **M43 (`23/23`, `e4d03b697`):** `I_5/H_3 t*=1`, `Ribet-1<=0.146`; `M_k(1/k)>=J`, `Cbar_7^2=2.0591`; 9 Lean specs.
- **M42 (`13/13`, `919d73ba4`):** `B46 p*=0.1238`; `Track M` **KILLED**; Karp `M_1=2.0`; `T4-2/3A` retired.
- **M41 (`18/18`, `18458d0c4`):** `Q_H^+ B49=4.0`, `RLT-3 A2`/`Cay(S_7)` **KILLED**, `P_5<=0.52x`.
- **Conv 10 (`270b77785`):** `7/3/7/2`, `Q_H^+`, `Q_H[Kbar_7]<=C_7^3`, `W32.3` on `Delta_{C_5}`.
- **M40 (`34/34`, `95aa81a9f`) · M39 (`26/26`, `9b373c501`) · M38 (`53/53`, `ebefb9765`):** `H_9^{2,3}=3.3087/3.3089`, `Q_H^3>=84`, `C_7^2xQ_H>=48`, `TH(C_5bar) strict=0`, `C_7*=0.8534`.
- **Conv 9 (`08713fb0f`) · M34–37 · Conv 8 (`a8775b9b1`) · M31–33:** `T1-1*-NoGo`, `H_9^4<=119.99`, `R_U3` killed, `S2` deprior.
- **Prior:** **Conv 7** (`a716e7f37`) · **M27–30** (PZ refuted) · **M24** (**B51**). `U20-2/U22-2`: `P_4` Track M fiber.
- **`wick` rule:** 32 CPU cores (`CUDA_VISIBLE_DEVICES=""`); **ZERO matmul** — ternary bitshifts+XOR+popcount+`uint8 Z/256Z` ONLY.
- **Closed buckets:** **51** ([`MAP`](../research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md), [`MATRIX`](../docs/OBSTRUCTION_MATRIX.json)).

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
