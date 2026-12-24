# $\Theta(C_7)$ — Live Working State

_Refreshed: 2026-12-24 (post-Moves 31–33). Compact live state (< 6 KB); archives: [`2026-12-22`](archive/WORKING_STATE_2026-12-22.md), [`2026-12-18`](archive/WORKING_STATE_2026-12-18.md)._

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
- **Convocation 7 moves (`wick` 32c CPU, `WICK CLEAN`):**
  - **Move 31 (`35/35`, `1fd1c7543`):** [`README`](../research/08_open_exploration/2026-12-24_move31-rlt3-off0-keying-inv-caseb-and-t22-t21b/README.md). `RLT-3+off_0=0` lifts `min_mu/n` `+27%..+59%` (`C_7^4`: `F_0=0.987182`, `rig<=0.987456`, `psd<=0.987000`, `mu=0.012818/0.013075`; `edge_zero` INFEAS `C_7^{2..4}`). `R_U3=0.104` killed by `C_5^4` keying; survivors: `max|phat|^2` (`1.0` vs `0.44..0.55` `C_7^{2..6}`) & `1D` coset (`5/5` vs `4/7..5/7` `C_7^{2..9}`). `C_7^6`: `min_mu/6=0.194034` (`p_2*^3`), `min_Hgap=0.098012` (`H_3^2`), `F_u1sq`: `0.622192>0.600814`.
  - **Move 32 (`35/35`, `322dd701d` — `S2` DEPRIORITIZED):** [`README`](../research/08_open_exploration/2026-12-24_move32-s2-multicoord-localizer-v3-v4-and-qh2/README.md). Parseval-isometry ADMM (`iso_err=5.32e-15`): $V_d(C_7)^{1/d}\to\vartheta(C_7)$ super-exponentially: `C_7^2: 10.614924 (1.7968%) -> C_7^3: 36.321944 (0.1786%, r_{2->3}=0.0994) -> C_7^4: cert>=121.15050 / conv=121.15218 (<=0.00035%, r_{3->4}<=0.00195)`. `1+vt'(Nbar)`: `10.633271 -> 36.347979 -> [120.9306,121.1525]`. `G_27=7.0`, `Q_H^1=4.0` (`1-way`), `H_8,H_9,P29_12,P37_12 V_1=3.0`.
  - **Move 33 (`42/42`, `83506f062`):** [`README`](../research/08_open_exploration/2026-12-24_move33-h9pow4-schrijver-t31-defect-and-bt-toeplitz/README.md). **33A:** `H_9^{1..3}` `CLARABEL`: `3.308519, 3.308652, 3.308771` (`k*gap: 0.00502->0.00977->0.01430`; `k=3 odd_F1=36.227138<single_F1=36.227154`); `H_9^4` partial `TENSOR_ADMM` `[119.8406,194.7729]` (open for Anderson/2nd-order dual). **33B:** `T3-1` zero `7^{-r/3}` breaks (`[6,3]=1/7`, `[7,3]&[10,4]=p_1`, `[5,3]=p_2*`). **33C (`Theta_lin`):** `8/8` `BT` Toeplitz `rt_Dir<1.0`; `T2_S41_B4_diag_r8=[0.97414,1.08072]` (`log/r=0.00970`, `-0.0245` vs `x2`).
- **Prior milestones:** **Conv 7** (`a716e7f37`, 6 thms; killed `T4-2`); **M30** (`20/20`, `C_7^5` `0.202050`); **M29** (`30/30`); **M28** (`34/34`, `RLT-3<=0.9911`); **M27** (`25/25`, PZ refuted); **M26** (`50/50`); **M24** (**B51** sealed).
- **Standing `wick` rule:** 32 CPU cores (`CUDA_VISIBLE_DEVICES=""`); prefer ternary bitshifts+XOR+popcount+`uint8 Z/256Z` over dense matmul.
- **Closed buckets:** **51** ([`MASTER_OBSTRUCTION_MAP`](../research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md), [`OBSTRUCTION_MATRIX.json`](../docs/OBSTRUCTION_MATRIX.json)).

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
