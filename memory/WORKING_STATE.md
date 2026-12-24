# $\Theta(C_7)$ — Live Working State

_Refreshed: 2026-12-24 (post-Convocation 8). Compact live state (< 6 KB); archives: [`2026-12-22`](archive/WORKING_STATE_2026-12-22.md), [`2026-12-18`](archive/WORKING_STATE_2026-12-18.md)._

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
- **Convocation 8 (`CLOSED`, `A1` exit `0`, `76.92s`):** [`README`](../research/08_open_exploration/2026-12-24_convocation8-post-move33-review-board-and-blackboard/README.md) · [`06_A2`](../research/08_open_exploration/2026-12-24_convocation8-post-move33-review-board-and-blackboard/memos/06_A2_conv8_blueprint.md). `15 SURVIVES (proved), 5 SURVIVES, 4 WOUNDED, 0 KILLED`. **`T1-1`** cuts `H_9^4` gap `629.81x` to **`[119.8406,119.9596]`** (`rt<=3.309472`); **`Prop T1-1a`** `B_4` Wedderburn `29.99x`; **`Prop T1-0`** `H_9+F_1↪P_{37,12}`; **`Prop T1-M0`** Track M non-DNN; **`T1-2`** `L_{u_1}+(1-u_1)A` `S`-exp; **`Thm T2-C0`** 8-cone ceilings; **`Thm T2-D`+Bernstein** (`s*=0.351443`); **`Disproof T3-1w`** (kills `r*(D)`-only) + **`Thm T3-1b`** (`n*(D)+r*(D)>=ek`); **`Thm T3-2a`** keyed blowup; **`Thm T4-1d`** all `C_7^4` hyperplanes `<=106.2311<108` (`excl_r2=0.9879`); **`Prop T4-2a`** `P_inf^stat`. Next: **Moves 34 (`S1`+`S6`), 35 (`H_9^4`+`C_7^{5..7}`+`rt_Dir*`), 36 (`T3-2a`+`Q_H`+`Track W`)**.
- **Conv 7 moves (`wick` 32c CPU, `WICK CLEAN`):** **M31** (`35/35`, `1fd1c7543`, [`README`](../research/08_open_exploration/2026-12-24_move31-rlt3-off0-keying-inv-caseb-and-t22-t21b/README.md)): `RLT-3+off_0=0` `C_7^4<=0.9870`, `edge_zero` INFEAS `C_7^{2..4}`, `R_U3` killed by `C_5^4` KF, `C_7^6` `min_mu/6=0.194034`. **M32** (`35/35`, `322dd701d`, [`README`](../research/08_open_exploration/2026-12-24_move32-s2-multicoord-localizer-v3-v4-and-qh2/README.md)): **`S2` DEPRIORITIZED** (`V_4(C_7)` `cert>=121.15050 / conv=121.15218`, `r_{3->4}<=0.00195`). **M33** (`42/42`, `83506f062`, [`README`](../research/08_open_exploration/2026-12-24_move33-h9pow4-schrijver-t31-defect-and-bt-toeplitz/README.md)): `H_9^{1..3}=3.308519,3.308652,3.308771` (`k=3 odd_F1<single_F1`), `T3-1` zero `7^{-r/3}` breaks, `BT r=8 diag=[0.97414,1.08072]` (`log/r=0.00970`).
- **Prior:** **Conv 7** (`a716e7f37`, 6 thms; killed `T4-2`); **M30** (`20/20`) · **M29** (`30/30`) · **M28** (`34/34`) · **M27** (`25/25`, PZ refuted) · **M24** (**B51**). **Note:** `Thm U20-2/U22-2` already proved `P_4` Track M fiber.
- **`wick` rule:** 32 CPU cores (`CUDA_VISIBLE_DEVICES=""`); ternary bitshifts+XOR+popcount+`uint8 Z/256Z` over dense matmul.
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
