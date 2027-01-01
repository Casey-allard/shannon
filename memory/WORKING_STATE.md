# $\Theta(C_7)$ — Live Working State

_Updated 2027-01-01 UTC. [Research board](../docs/RESEARCH_BOARD.md) · [Atlas](../docs/MATHEMATICAL_ATLAS.md) · [Registry](../research/README.md)._

## Audited bounds

$$\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$

- **Lean 4 lower bound:** `3.258840066218353` ([`ShannonC7/Main.lean`](../ShannonC7/Main.lean), 74 files, 20,010 thms, `0 sorry`).
- **`d = 700` `C23` lower checkpoint:** `3.2588407547461085`.
- **Interpolated Ocean:** [3.258858884021](../research/08_open_exploration/2026-12-30_move101-gemini-moonshots/phase1_moves/OCEAN_HULL.md) (two integer checks).
- **Lovász theta upper:** `3.3176672073940954`.
- Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.

- [Corners](../research/08_open_exploration/2026-12-30_move101-gemini-moonshots/phase1_moves/OVERLAP_EXCHANGE.md) · Joint overlap and Hall injections.

## Key Verified Benchmarks

- **[M114](../research/08_open_exploration/2027-01-01_move114-wake-anticonc-krein4-nonperfect-renewal/README.md):** `T1`: Parseval $H_2^{\mathrm{fiber}}\le\min(\Delta_{\mathrm{dec}},g_n)$ & $\{\psi_{u_1}=1\}=I_n$, `f_sharp`/`g_unip4`/Galois-norm killed, `SliceLoss=Delta_dec+DTC/n` (`99.5%` $N_1\cup N_2$ `d6_1109`), $\vartheta(E_{7k/3k})=k\vartheta_7$ & $E_{p_n/q_n}\to\vartheta_7/3$; `T2`: Berkowitz/CRT/Sturm, `49` $K_4$-boxes/`2401` orbits, Krein-4 $(+,+,-,-)$ closed (`S39-K(iii)` $(-1)^2=+1$), $\vartheta(\overline{\mathcal{G}_2})=7/2\implies$ uniform $s\ge 2\le 174<175$; `T3`: $k\ge 3$ non-perfect unions (`108..134753`), `(C1)+(C2)+(C3)` & Rank-2 Collapse, bisimulated `M_d` (`10.011/10.354`), `SEP7` BnB `367`/`33` ($< \text{Ocean}$).
- **[M113](../research/08_open_exploration/2026-12-31_move113-bianchi-membranes-directsum-sl-plotkin/README.md):** `T1`: 3D $\mathbb{Z}_7$ Bianchi $\sum w=0$ (`0` viol. `I_3..d6_1109`/`C_5`), $w\equiv 0\not\Rightarrow$ lift (`PTS30`), lifts $\not\Rightarrow\le 3$ (`PTS32` `3.175`), $C=6$ $\rho_V^{\mathrm{nom}}\le 18\varepsilon$; `T2`: direct-sum $K_{u_1}$ $\mathrm{off}_{C_0}\equiv 0$, $X$-SL & $e(t)$/$\mathcal{T}_3$ $\Delta_{\mathrm{dec}}$ killed (`I_3` `0`, `C5_2`/`KF` cross), $Y$-Fisher + fiber-KL $\Delta_{\mathrm{dec}}$; `T3`: Universal Snapping, Keller `0`-void, Perfect Collapse, $d=4..10$ `108/105/1109/12119/134753` (`0`-slack), $C_5^2$ $L_{\mathrm{corr}}\to\infty$, $(C_7,\overline{C_7})$ `21`.
- **[M112](../research/08_open_exploration/2026-12-31_move112-open-lemma-t2-classu-m2-tunneling7/README.md):** `T1`: `[1,s_2]` $m_n=1/\alpha_n$ & $\Phi_s-E_{\mathrm{ext}}=\Delta_{\mathrm{dec}}$, Parrilo $\mathcal{K}_{7^n}^{(r)}(s)$ Kronecker supermult. ($\mathcal{K}_{49}^{(1)}(1)=10.2691$, `DNN` $\to\vartheta_7^d$), `G-a` $r\in[2,r_0(\delta)]$ & $3e^{0.526803\delta}$; `T2`: `C_5^2` asymm. $\theta$ closed off $s\in[0.1729,0.4150]$, `G_27` Clebsch `8K_2`/`4K_2\sqcup K_1`, bipartite biclique Prop 1, W-state Krein `2.598>2.414`, Opus Thm A $\mathcal{G}_3=120C_6$ ($\le 6\cdot 5^k$); `T3`: 50 `G_v` (`wt<=2` $\le 1197$, `150`/`133`), `>=1198` forces 6-axis $\varepsilon_j$, `d6_1109` `100%` weak walls, cavity 7-sheet sat. $b/a<0.2589$.
- **[M111](../research/08_open_exploration/2026-12-31_move111-constructive-repair-hn-tunneling/README.md):** `T1`: `Thms P1.1–P1.4` (`2N_2+2N_1`), $I_{\mathrm{sep}}$ killed $s>0.5740$, $k$-axis $|I_n|\le 3^k\alpha_{n-k}$ & 9-ring $O(1/n)$, `T_MDS` kills slices, $Q(z,S)$ & `100%` weak walls, $d=6$ target `>=1198`; `T2`: `-J_s^box=1/m_n`, `C_7^3 s=.58 >=35.558634`, Baire & fixed-$b$ killed, Repair A/B (`f#` killed, `Open Lemma T2` on $(u_1,s_2]$); `T3`: $m=1$ `Class U` closed ($C_5$/unif $C_7$), $m=2$ `[10.6569,11.0069)`/`[6.6569,9)`, Voice `k+1/2`, `G x R` closed, Family 158 `a2bbc6fd` indexed.
- **Earlier (`M50–M110`):** Archived in [`WORKING_STATE_HISTORY.md`](WORKING_STATE_HISTORY.md) & [`research/README.md`](../research/README.md).
- **`wick`:** 32 CPUs (`CUDA_VISIBLE_DEVICES=""`); **ZERO matmul** (ternary bitshifts+XOR+popcount+`uint8 Z/256Z`).
- **Obstructions:** [191 records](../docs/OBSTRUCTION_MATRIX.json).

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
