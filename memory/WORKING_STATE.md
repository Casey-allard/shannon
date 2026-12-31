# $\Theta(C_7)$ — Live Working State

_Updated 2026-12-31 UTC. [Research board](../docs/RESEARCH_BOARD.md) · [Atlas](../docs/MATHEMATICAL_ATLAS.md) · [Registry](../research/README.md)._

## Audited bounds

$$\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$

- **Lean 4 lower bound:** `3.258840066218353` ([`ShannonC7/Main.lean`](../ShannonC7/Main.lean), 74 files, 20,010 thms, `0 sorry`).
- **`d = 700` `C23` lower checkpoint:** `3.2588407547461085`.
- **Interpolated Ocean:** [3.258858884021](../research/08_open_exploration/2026-12-30_move101-gemini-moonshots/phase1_moves/OCEAN_HULL.md) (two integer checks).
- **Lovász theta upper:** `3.3176672073940954`.
- Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.

- [Corners](../research/08_open_exploration/2026-12-30_move101-gemini-moonshots/phase1_moves/OVERLAP_EXCHANGE.md) · Joint overlap and Hall injections.

## Key Verified Benchmarks

- **[M102](../research/08_open_exploration/2026-12-31_move102-cross-seam-resolutions/README.md):** `OVERLAP_EXCHANGE` closed via `Model 2A` + `C_5` cal; `--blind` `||S_1||_{2->p}<=1` (num 1D) settles `C_5^{2m}`; `HARD_PHASES` $R\ge0$ resolved for $s<0.4583$, $\Phi_3\ge27.21$, $F_1(G_{27})=25/9$; `B131` I–II killed, `Thm B4` $S_9$, `G113` $d\ge9$, `Q_H^2\boxtimes\overline{C_7}\le49$; `S1<->Track M` binomial equiv, `L_{u_1}(G_{27})\in\mathcal{CP}`, `Lemma X4` (`|\hat p(\pm3e_j)|^2\le u_1^2` proved; >92% mixed num).
- **[M96](../research/08_open_exploration/2026-12-27_move96-tilted-activity/README.md):** Endpoint inf 0; M86 weighted rows; B52 no bounded-factor interior guarantee; [Mixed pairs](../research/08_open_exploration/2026-12-27_move96-tilted-activity/MIXED_PAIRS.md) forced near theta.
- **Classical `alpha(C_7^d)`:** `d=1:3 · 2:10 · 3:33 · 4:>=108 · 5:>=367 · 6:>=1,120 · 7:>=3,686 · 8:>=12,143 (3.239968) · 9:>=39,684 · 10:>=134,753` (integrated Lean d6 is 1,109).
- **Quantum (`B49`, `S5` CLOSED):** `alpha_q(C_7^2)=10`, `alpha_q(C_7^3)<=35`; `alpha*(C_7^2)=10`, `alpha*(C_7^3)<=35` CERTIFIED ([`C7^2`](../research/08_open_exploration/2026-12-27_alpha-star-c7-sq-exact-rational/README.md), [`C7^3`](../research/08_open_exploration/2026-12-27_alpha-star-c7-cube-exact-rational/README.md)); `vt_3^{S_3}(C_7^d)>=0.591009*vt^d` all $d\ge1$ ([`S5(a)`](../research/08_open_exploration/2026-12-27_s5a-coupled-theta3-m0bar-all-d-proof/README.md), closes B44).
- **Quotients:** `Q_H` (`49v`, `vt=5.216755`, `alpha(Q_H^2)=21`, **one-way**: $\Theta(Q_H)=\vartheta(Q_H)\implies\Theta(C_7)=\vartheta(C_7)$); `H_8<=H_9<=H_12b<=H_12<=C_7` (`3.301694, 3.313539, 3.314723`).
- **M95 ([`README`](../research/08_open_exploration/2026-12-27_move95-b49-s2-supermultiplicativity-g27-refutation-and-schur-lift/README.md)):** CLARABEL `k=505` ($G_{27}^3$), `35.24` ($C_7^3$); relaxed suprema LB only; moment closure open.
- **M94 (`5/5`, `0-relax`, [`README`](../research/08_open_exploration/2026-12-27_move94-wiles-cubic-galois-tensor-s0123-sandwich-and-c5-4-switched-census/README.md)):** `T_Gal` `{-1:49,±1/3:42,0:210}` (`C_5=-J_5`), `S_{01}/S_{02}/S_{03}`, `-K2K3` PSD `d3=0`; `C_7^8`: `N_tr/dc=202`, `W+=.716`, `E/M^2=258` (`BSG=.59`); **`C_5^4` `2330/2330` `v_1=v_2=1,S_2col`, `2180/2330` chiral (`max=.144 > 5×C_7^4`)**.
- **M93 (`5/5`, `0-relax`, `0123fc36d`):** Möbius `Z(C_7)`, Sturm `5/5,10/10`, `tau_7=.6920`, `rk_F7=rk_F8=5`, `C_5^6 min_dual=3`; `C_7^8` `k_3=1` (`77–100%`), `2xi=46–64%`, `g7→.141`, `g8→.106`; **`C_5^4` exh `p1=0`, `p2=2330` `max|F|=15`**.
- **M92 (`5/5`, `0-relax`):** $\mathbb{Z}[\zeta_7]$ `1+2+4=7`, Galois 3-col, `K1K2K3=-J7`, `T_s=7`; `C_7^8`: `S_03→.0056`, `S_3col→.805`, `c(u2)=9350`.
- **M91–84 (`5/5`):** `M91` `COP_49\(PSD+NN)`; `M90` `rho_{1,1}≤3.19`; `M89` `S15=11+4z`; `M88` `CP_7`; `M86` No-Go `Phi_n`.
- **M81–70:** $\mathbb{Q}(c)$ KKT (`+.595141`); `ν_2≤1-e^{-nδ}`; `hole→2.8%`; `T4-KILL-1` immune; `C_7^{3..6}@.618`; `Thm 74-1/2`; `E1 0/560`.
- **M67–50:** `K_n^Gal` SEALED; `Conv 12/14`; `Thm 54-A1/A2, 55-A1, 60-A1/61-A1/64-A1`; `62-A u>=0`; `63-A` Parseval; `L_6`-towers.
- **Conv 10–11 · M24–49:** HALT `H_9/H_12`; `T4-KILL-1`; `Q_H^+`; `C_1>=0`; `B46/B51`.
- **`wick`:** 32 CPUs (`CUDA_VISIBLE_DEVICES=""`); **ZERO matmul** (ternary bitshifts+XOR+popcount+`uint8 Z/256Z`).
- **Obstructions:** [179 records](../docs/OBSTRUCTION_MATRIX.json) with scope and evidence.

## Four open questions and two closed questions

| Seam | Target | Branch / Status |
|---|---|---|
| **S1** | [S1](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SLOPE_ENVELOPE.md) Single-graph slope test. Uniform control on growing hosts open. | Primary |
| **S2** | [Six-block root equals theta](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/TRACIAL.md). | Closed |
| **`S3`** | Global non-PSD / non-positive-map / non-rank Vrana point escaping B16+B38+B39 | Upper ($\Theta < \vartheta$) |
| **S4** | [Packing](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/DEEPEST_HOLE.md) | Equality |
| **`S5`** | `vt_3^{S_3}` all-$d$ ([`S5(a)`](../research/08_open_exploration/2026-12-27_s5a-coupled-theta3-m0bar-all-d-proof/README.md)) & `alpha*(C_7^{2,3})` certified | **CLOSED** |
| **S6** | Mixed kernels and types. | Open |

## Navigation Hub

- **Handoff:** [`ASTRA_HANDOFF.md`](../docs/ASTRA_HANDOFF.md) · **Atlas:** [`MATHEMATICAL_ATLAS.md`](../docs/MATHEMATICAL_ATLAS.md) · **Seams:** [`SYNTHESIS_PLAYBOOK.md`](../docs/SYNTHESIS_PLAYBOOK.md) · **Plan:** [`PLAN.md`](../PLAN.md)
- **Zero-bloat recall:** `atlas_query.py --open-seams` · `archive_search.py "<concepts>"` · **Registry:** [`research/README.md`](../research/README.md)

## Maintenance Rule

Update **only** when the certified corridor, a major theorem/refutation, or the seam table changes.
