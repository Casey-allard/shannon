# $\Theta(C_7)$ — Live Working State

_Refreshed: 2026-12-24 (post-Move 38). Compact live state (< 6 KB); archives: [`2026-12-22`](archive/WORKING_STATE_2026-12-22.md), [`2026-12-18`](archive/WORKING_STATE_2026-12-18.md)._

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
- **M38 (`53/53`, `WICK_CLEAN`, ZERO-MATMUL `33,278` AST/`0` viol, [`README`](../research/08_open_exploration/2026-12-24_move38-zero-matmul-bitwise-trackm-trackw-qh-and-thetalin/README.md)):** **38A:** Fekete `0.00e+00`, `b=1 (6,1)=1273.33, (6,3)=1223.14, (7,1)=4224.49`; `b=100 (6,3)=1217.58, (7,3)=4039.54`. **38B (2 bugs fixed):** `TH(C_5bar)` `4,185`v **`strict_below=0`**, `min_exp_h=1.2258`; `C5_5=25` exact, `C5_7_31111>=59 (vt'=63<vt=67.2)`, `C5_7_22111>=76 (vt=105)`. **38C:** `C_7^2xQ_H>=48 (lift=336)`, `Q_H^3>=84`. **38D:** `T4_R2MIN_Bstar_r8` locks `C_7*=0.853356 ([0.853262,0.853405])`; all 7 `B_4` beat `S41_x2`, `anti_1111=[0.9863,0.9882]`.
- **Conv 9 ([`README`](../research/08_open_exploration/2026-12-24_convocation9-post-move37-review-board-and-blackboard/README.md), `16,961` AST/`0` viol):** `17` proved, `11` surv, `2` wound (`T4-3`, `M37B-1`), `0` kill; blueprint M38–M40.
- **M34–M37 (`WICK_CLEAN`):** **M37** (`43/43`, `211333341`, `T1-1*-NoGo`, `H_9 k*gap=-0.0229`, `B4_diag_r8=[0.9855,0.9878]`) · **M36** (`16/16`, `9b2df9cb9`) · **M35** (`30/30`, `2c4ea10ea`, `H_9^4 ub=119.9887`, `T4-1` Case A refuted) · **M34** (`124/124`, `78a11202e`, `C_7^6 C001=0.4613`).
- **Conv 8 (`a8775b9b1`):** [`README`](../research/08_open_exploration/2026-12-24_convocation8-post-move33-review-board-and-blackboard/README.md) (`15/5/4/0`; `T1-1` `k>=3` -> `T1-1*`; `>=53` single-val bug retired by Conv 9).
- **Conv 7 moves (`WICK_CLEAN`):** **M31** (`1fd1c7543`, `35/35`, `RLT-3+off_0=0`, `R_U3` killed by `C_5^4` KF) · **M32** (`322dd701d`, `35/35`, **`S2` DEPRIORITIZED**) · **M33** (`83506f062`, `42/42`, `H_9^{1..3}`, `T3-1`, `BT r=8`).
- **Prior:** **Conv 7** (`a716e7f37`) · **M30** · **M29** · **M28** · **M27** (PZ refuted) · **M24** (**B51**). **Note:** `Thm U20-2/U22-2` already proved `P_4` Track M fiber.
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
