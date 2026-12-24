# $\Theta(C_7)$ — Live Working State

_Refreshed: 2026-12-23 (repo synthesis reorganization). This is a compact live state sheet (< 6 KB), **not** a diary. Full previous log archived verbatim at [`memory/archive/WORKING_STATE_2026-12-22.md`](archive/WORKING_STATE_2026-12-22.md) and [`memory/archive/WORKING_STATE_2026-12-18.md`](archive/WORKING_STATE_2026-12-18.md)._

## Ground Truth Corridor (Unchanged)

$$\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$

- **Lean 4 pure-kernel lower bound:** `3.258840066218353` ([`ShannonC7/Main.lean`](../ShannonC7/Main.lean), 74 files, 20,010 theorems, `0 sorry`).
- **Audited `d = 700` `C23` lower checkpoint:** `3.2588407547461085` (Cycle24A local update `3.2588407547489267`; external row-dependent report `3.258840854198368...`, not re-audited here).
- **Lovász theta upper bound:** `3.3176672073940954` (`vartheta(Cbar_7) = 2.109916264437976...`).
- **Status:** Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.

## Key Verified Benchmarks (Snapshot)

- **Classical `alpha(C_7^d)`:** `d=1: 3` · `d=2: 10` · `d=3: 33` · `d=4: >= 108` · `d=5: >= 367` (Lean) · `d=6: >= 1,120` (Lean) · `d=7: >= 3,686` · `d=8: >= 12,143` (Lean, rate `3.239968`) · `d=10: >= 134,753` (Lean).
- **Exact-$\mathbb{Q}$ synchronous quantum (`alpha_q, alpha_qc`, Bucket 49):** `alpha_q(C_7^2) = alpha_qc(C_7^2) = 10` and `alpha_q(C_7^3) <= alpha_qc(C_7^3) <= 35 < vartheta(C_7^3)` (`36.517283269184`) ([`2026-12-21_quantum-alphaq-c7-exact-certs/`](../research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs/README.md)). **2026-12-23 Move 2 (`S2_COLLAPSE`):** at **both** `d=2` and `d=3`, `core == 6blk` identically (`C_7^2: 10.302820`, `def=6.397%`; `C_7^3: 35.549779`, `def=2.649%`; `cl: 10.261135 -> 35.426476`); full `d=3 k=36` dual dump proves **`Z_b, Y_2, Y_3, Y_4` all zero (`<= 4.0e-9`)**; continuous **`r_{2->3} = 0.414179 < 3/7 = 0.428571`**. `Q_H` single-power `4.000214`, `G_27` `7.000155`. Unrestricted `alpha*(C_7^2) in {10, 11}` remains open.
- **Quotients:** `Q_H` (49 verts, `vartheta(Q_H) = 5.216755`): exact `alpha(Q_H^2) = 21` (**one-way only**: $\Theta(Q_H)=\vartheta(Q_H)\implies\Theta(C_7)=\vartheta(C_7)$); `H_8 <= C_7` (`Paley(17)`): pinch `3.301694`.
- **Latest result (2026-12-23 Move 15, `PASS 32/32`, `wick` 32c/14c):** [`2026-12-23_move15-allr-phi-routeb-duals-and-t3tr-wick/`](../research/08_open_exploration/2026-12-23_move15-allr-phi-routeb-duals-and-t3tr-wick/README.md). **Thm 15-1:** exact all-$r$ Poisson/gap identity $\Phi(U,j)=\beta_0-\frac{a_1}{2}\pi_1-\frac{a_2}{2}\pi_2-\frac{\bar\vartheta_7}{2}\Pr_{\mu_W}(x_j=\pm 1)\le\beta_0$ (`13/13` `<=1.6e-58`); `wick` 32c search: max dual `r=3,4` `0.544578`, max ef `0.527268` (`H_5`). **Route B:** `phi*` LP beats `1.0` (`0.941..0.994`) but loses strictly to `q*`; 1-shot `s`-tilts fail `r>=4`; `MWU(20)` hits `0.964` on `Y6_neg`. **`wick` 14c multi-orbit `T_3^tr`:** `pal` inert (`1.8-3.0%` drop); **`Cbar_7^2 | T2_3IS_8 = 4.0356` (`-35.6%`, `3IS: 26.8%`)** vs comm `Las3 = 4.0007` (`-98.7%`); `C_7^2 | all_pal_3IS_6 = 10.0611` (`Las3=10.0123`).
- **Closed earlier (2026-12-23):** `Move 14` (`18/18`, **Bucket 51 `IDel` sealed**, `A-stab` proved `Phi_2<=0.545`); `Move 13` (`8/8, 5/5, 7/7`); `Move 12` (`78/78`); `Conv 5`; `Move 11b` (`32/32`); `Move 11a` (`24/24`); `Move 10` (`82/82`).
- **Closed buckets:** **51** documented buckets in [`MASTER_OBSTRUCTION_MAP_2026-12-20.md`](../research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md) and [`docs/OBSTRUCTION_MATRIX.json`](../docs/OBSTRUCTION_MATRIX.json) (`python3 -B scripts/atlas_query.py`).

## Current 6 Open Seams (Active Portfolio)

No active campaign is currently running; pick the next campaign from these 6 genuinely unresolved seams in [`docs/SYNTHESIS_PLAYBOOK.md`](../docs/SYNTHESIS_PLAYBOOK.md):

| Seam | Target | Branch |
|---|---|---|
| **`S1`** | All-$n$ $u_1$-face entropy gap $H(p) - n\ln\vartheta \ge cn$ or surviving $R_\varphi(p) \ge cn$ | Upper ($\Theta < \vartheta$) |
| **`S2`** | Asymptotic scaling of exact-$\mathbb{Q}$ 3-color tracial NPA-2 (`exp206`/`exp211`: 2-block core at `d=2,3`, `r_{2->3}=0.4142`) | Upper (deprioritized) |
| **`S3`** | Global non-PSD / non-positive-map / non-rank Vrana spectral point escaping Buckets 16 + 38 + 39 | Upper ($\Theta < \vartheta$) |
| **`S4`** | $\vartheta$-tightness of 49-vertex quotient $Q_H$ & non-periodic high-$d$ lower bounds | Equality / Lower |
| **`S5`** | Coupled $\vartheta_3^{S_3}$ asymptotics (Bucket 44 gap) & unrestricted $\alpha^*(C_7^2) \in \{10, 11\}$ | Moment / Quantum |
| **`S6`** | Proportional-rank mixed kernel (Track M) & weighted $C_5$ fixed-type gap (Track W) | Non-conic / Type-adaptive |

## Navigation Hub

- **Concept map (by math domain):** [`docs/MATHEMATICAL_ATLAS.md`](../docs/MATHEMATICAL_ATLAS.md)
- **Open seams & cross-angle ideas:** [`docs/SYNTHESIS_PLAYBOOK.md`](../docs/SYNTHESIS_PLAYBOOK.md)
- **Strategy & next moves:** [`PLAN.md`](../PLAN.md)
- **Structured query (0 context bloat):** `python3 -B scripts/atlas_query.py --open-seams` · `python3 -B scripts/archive_search.py "<concepts>"`
- **All campaigns registry:** [`research/README.md`](../research/README.md) (`research/campaigns.json`)

## Maintenance Rule

Update this file **only** when the certified corridor, a major theorem/refutation, or the active seam table changes — never append session diaries (write them in the campaign folder's `README.md` instead).
