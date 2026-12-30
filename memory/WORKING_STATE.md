# $\Theta(C_7)$ — Live Working State

_Updated 2026-12-30 UTC. [Research board](../docs/RESEARCH_BOARD.md) · [Atlas](../docs/MATHEMATICAL_ATLAS.md) · [Registry](../research/README.md)._

## Audited bounds

$$\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$

- **Lean 4 lower bound:** `3.258840066218353` ([`ShannonC7/Main.lean`](../ShannonC7/Main.lean), 74 files, 20,010 thms, `0 sorry`).
- **`d = 700` `C23` lower checkpoint:** `3.2588407547461085`.
- **Adaptive Ocean:** [3.2588588840205](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/OCEAN_SLOTS.md) (two integer checks).
- **Lovász theta upper:** `3.3176672073940954`.
- **Status:** Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.

## Key Verified Benchmarks (Snapshot)

- **[M96](../research/08_open_exploration/2026-12-27_move96-tilted-activity/README.md) (written).** Tilted endpoint infimum zero. M86 reduces to weighted rows at prescribed size. B52 excludes bounded-factor guarantees at fixed interior weights. [Mixed pairs](../research/08_open_exploration/2026-12-27_move96-tilted-activity/MIXED_PAIRS.md) forced in each prescribed block near theta.

- **Classical `alpha(C_7^d)`:** `d=1:3 · 2:10 · 3:33 · 4:>=108 · 5:>=367 · 6:>=1,120 · 7:>=3,686 · 8:>=12,143 (3.239968) · 9:>=39,684 · 10:>=134,753` (integrated Lean d6 is 1,109).
- **Quantum (`B49`, `S5` CLOSED):** finite-$d$ `alpha_q(C_7^2)=10`, `alpha_q(C_7^3)<=35`; **unrestricted `alpha*(C_7^2)=10`, `alpha*(C_7^3)<=35` CERTIFIED** ([`C7^2`](../research/08_open_exploration/2026-12-27_alpha-star-c7-sq-exact-rational/README.md), [`C7^3`](../research/08_open_exploration/2026-12-27_alpha-star-c7-cube-exact-rational/README.md)); **coupled two-sided `vt_3^{S_3}(C_7^d) >= 0.591009 * vt^d` PROVED all $d\ge 1$** ([`S5(a)`](../research/08_open_exploration/2026-12-27_s5a-coupled-theta3-m0bar-all-d-proof/README.md), closes B44).
- **Quotients:** `Q_H` (`49v`, `vt=5.216755`, `alpha(Q_H^2)=21`, **one-way**: $\Theta(Q_H)=\vartheta(Q_H)\implies\Theta(C_7)=\vartheta(C_7)$); `H_8<=H_9<=H_12b<=H_12<=C_7` (`3.301694, 3.313539, 3.314723`).
- **M95 ([`README`](../research/08_open_exploration/2026-12-27_move95-b49-s2-supermultiplicativity-g27-refutation-and-schur-lift/README.md)):** Numerical CLARABEL tests at `k=505` for G27 cubed and `35.24` for C7 cubed. Even exact feasibility would only bound relaxed suprema below. Product closure for continuous moments remains unproved.
- **M94 (`5/5`, `0-relax`, [`README`](../research/08_open_exploration/2026-12-27_move94-wiles-cubic-galois-tensor-s0123-sandwich-and-c5-4-switched-census/README.md)):** `T_Gal` `{-1:49,±1/3:42,0:210}` (`C_5=-J_5`), `S_{01}/S_{02}/S_{03}`, `-K2K3` PSD `d3=0`; `C_7^8`: `N_tr/dc=202`, `W+=.716`, `E/M^2=258` (`BSG=.59`); **`C_5^4` `2330/2330` `v_1=v_2=1,S_2col`, `2180/2330` chiral (`max=.144 > 5×C_7^4`)**.
- **M93 (`5/5`, `0-relax`, `0123fc36d`):** Möbius `Z(C_7)`, Sturm `5/5,10/10`, `tau_7=.6920`, `rk_F7=rk_F8=5`, `C_5^6 min_dual=3`; `C_7^8` `k_3=1` (`77–100%`), `2xi=46–64%`, `g7→.141`, `g8→.106`; **`C_5^4` exh `p1=0`, `p2=2330` `max|F|=15`**.
- **M92 (`5/5`, `0-relax`):** $\mathbb{Z}[\zeta_7]$ `1+2+4=7`, Galois 3-col, `K1K2K3=-J7`, `T_s=7`; `C_7^8`: `S_03→.0056`, `S_3col→.805`, `c(u2)=9350`.
- **M91–84 (`5/5`):** `M91` `COP_49\(PSD+NN)`; `M90` `rho_{1,1}≤3.19`; `M89` `S15=11+4z`; `M88` `CP_7`; `M86` No-Go `Phi_n`.
- **M81–70:** $\mathbb{Q}(c)$ KKT (`+.595141`); `ν_2≤1-e^{-nδ}`; `hole→2.8%`; `T4-KILL-1` immune; `C_7^{3..6}@.618`; `Thm 74-1/2`; `E1 0/560`.
- **M67–50:** `K_n^Gal` SEALED; `Conv 12/14`; `Thm 54-A1/A2, 55-A1, 60-A1/61-A1/64-A1`; `62-A u>=0`; `63-A` Parseval; `L_6`-towers.
- **Conv 10–11 · M24–49:** HALT `H_9/H_12`; `T4-KILL-1`; `Q_H^+`; `C_1>=0`; `B46/B51`.
- **`wick` rule:** 32 CPU cores (`CUDA_VISIBLE_DEVICES=""`); **ZERO matmul** — ternary bitshifts+XOR+popcount+`uint8 Z/256Z` ONLY.
- **Obstructions.** [175 records](../docs/OBSTRUCTION_MATRIX.json), with scope and evidence.

## Four open questions and two closed questions

| Seam | Target | Branch / Status |
|---|---|---|
| **S1** | [M100](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/STARS.md) Joint erasure beyond four words (B163). | Upper |
| **S2** | [Six-block root equals theta](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/TRACIAL.md). | Closed |
| **`S3`** | Global non-PSD / non-positive-map / non-rank Vrana point escaping B16+B38+B39 | Upper ($\Theta < \vartheta$) |
| **S4** | [M100](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/JOINT_WINDOWS.md) Layered joint consistency (B165–167). | Equality |
| **`S5`** | Coupled `vt_3^{S_3}` all-$d$ (`>=0.591009*vt^d`, [`S5(a)`](../research/08_open_exploration/2026-12-27_s5a-coupled-theta3-m0bar-all-d-proof/README.md)) & `alpha*(C_7^2)=10, alpha*(C_7^3)<=35` | **CLOSED** (`S5(a)` Proved / `S5(b)` Certified) |
| **S6** | [M100.335](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/FREQUENCY_TYPES.md) Off-code mass. | Primary |

## Navigation Hub

- **Handoff debrief (Astra):** [`docs/ASTRA_HANDOFF.md`](../docs/ASTRA_HANDOFF.md) · **Concept map:** [`docs/MATHEMATICAL_ATLAS.md`](../docs/MATHEMATICAL_ATLAS.md) · **Open seams:** [`docs/SYNTHESIS_PLAYBOOK.md`](../docs/SYNTHESIS_PLAYBOOK.md) · **Strategy:** [`PLAN.md`](../PLAN.md)
- **Zero-bloat recall:** `python3 -B scripts/atlas_query.py --open-seams` · `python3 -B scripts/archive_search.py "<concepts>"`
- **Campaign registry:** [`research/README.md`](../research/README.md) (`research/campaigns.json`)

## Maintenance Rule

Update this file **only** when the certified corridor, a major theorem/refutation, or the seam table changes — never append session diaries.
