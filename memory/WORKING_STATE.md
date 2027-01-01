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

- **[M113](../research/08_open_exploration/2026-12-31_move113-bianchi-membranes-directsum-sl-plotkin/README.md):** `T1`: 3D $\mathbb{Z}_7$ Bianchi $\sum w=0$ (`0` viol. `I_3..d6_1109`/`C_5`), $w\equiv 0\not\Rightarrow$ lift (`PTS30`), lifts $\not\Rightarrow\le 3$ (`PTS32` `3.175`), $C=6$ $\rho_V^{\mathrm{nom}}\le 18\varepsilon$; `T2`: direct-sum $K_{u_1}$ $\mathrm{off}_{C_0}\equiv 0$, $X$-SL & $e(t)$/$\mathcal{T}_3$ $\Delta_{\mathrm{dec}}$ killed (`I_3` `0`, `C5_2`/`KF` cross), $Y$-Fisher + fiber-KL $\Delta_{\mathrm{dec}}$; `T3`: Universal Snapping, Keller `0`-void, Perfect Collapse, $d=4..10$ `108/105/1109/12119/134753` (`0`-slack), $C_5^2$ $L_{\mathrm{corr}}\to\infty$, $(C_7,\overline{C_7})$ `21`.
- **[M112](../research/08_open_exploration/2026-12-31_move112-open-lemma-t2-classu-m2-tunneling7/README.md):** `T1`: `[1,s_2]` $m_n=1/\alpha_n$ & $\Phi_s-E_{\mathrm{ext}}=\Delta_{\mathrm{dec}}$, Parrilo $\mathcal{K}_{7^n}^{(r)}(s)$ Kronecker supermult. ($\mathcal{K}_{49}^{(1)}(1)=10.2691$, `DNN` $\to\vartheta_7^d$), `G-a` $r\in[2,r_0(\delta)]$ & $3e^{0.526803\delta}$; `T2`: `C_5^2` asymm. $\theta$ closed off $s\in[0.1729,0.4150]$, `G_27` Clebsch `8K_2`/`4K_2\sqcup K_1`, bipartite biclique Prop 1, W-state Krein `2.598>2.414`, Opus Thm A $\mathcal{G}_3=120C_6$ ($\le 6\cdot 5^k$); `T3`: 50 `G_v` (`wt<=2` $\le 1197$, `150`/`133`), `>=1198` forces 6-axis $\varepsilon_j$, `d6_1109` `100%` weak walls, cavity 7-sheet sat. $b/a<0.2589$.
- **[M111](../research/08_open_exploration/2026-12-31_move111-constructive-repair-hn-tunneling/README.md):** `T1`: `Thms P1.1–P1.4` (`2N_2+2N_1`), $I_{\mathrm{sep}}$ killed $s>0.5740$, $k$-axis $|I_n|\le 3^k\alpha_{n-k}$ & 9-ring $O(1/n)$, `T_MDS` kills slices, $Q(z,S)$ & `100%` weak walls, $d=6$ target `>=1198`; `T2`: `-J_s^box=1/m_n`, `C_7^3 s=.58 >=35.558634`, Baire & fixed-$b$ killed, Repair A/B (`f#` killed, `Open Lemma T2` on $(u_1,s_2]$); `T3`: $m=1$ `Class U` closed ($C_5$/unif $C_7$), $m=2$ `[10.6569,11.0069)`/`[6.6569,9)`, Voice `k+1/2`, `G x R` closed, Family 158 `a2bbc6fd` indexed.
- **[M110](../research/08_open_exploration/2026-12-31_move110-split-octonion-action-wake/README.md):** `T1`: `O'`/$G_{2(2)}$/$J_3(\mathbb{O}')$/Gram-cone closed (`2e_7` leak, $I_3$ rk 2, assoc. non-PSD $\Delta(\mathcal{G})$ left); 8D $Q^+(7,7)/\mathbb{F}_7\le 2401$, $H(7)\le 2451$, $E_8$ $16m^4$, $SO(4,4)\le 10^4$; $C_7\hookrightarrow C_8$ PSD-dom/WH/3pt closed; `T2`: `KKT-PSD`, `RG`/`PSD-RG_s`/2pt $T-V$ killed (`M=147`), $A_3(6)=A_3(8)=2$, Split-Wake `V_wake+Delta_dec` (`0` on $C_5^{2m},P_{13}^2,P_{17}^2$), $C_9^3$ kills odd-$k$ $\psi\neq 1$.
- **[M109](../research/08_open_exploration/2026-12-31_move109-direct-breakthrough-strike/README.md):** `T1`: `(1-t)g*+t*d0` killed $\forall t<1$ (`Q3-A/B/C`), `g_ext`/`f#` pass $2^k$-clq & `L3`; `T2`: `C_5 G_27=13`, `C_5^2 G_27<=32`, `C_5^2 G_27^2<=215`, `(2,1)`/`Class U` open, `K1'(F_p)`/`Z,F_2`/Krein $k=4$ killed; `T3`: `C_7 C_5^2=15`, `C_7^2 C_5^2<=52`, `73->1,066` & `234->10,981`, `T5` kills `(3R/7)^k`.
- **Earlier (`M50–M108`):** Archived in [`WORKING_STATE_HISTORY.md`](WORKING_STATE_HISTORY.md) & [`research/README.md`](../research/README.md).
- **`wick`:** 32 CPUs (`CUDA_VISIBLE_DEVICES=""`); **ZERO matmul** (ternary bitshifts+XOR+popcount+`uint8 Z/256Z`).
- **Obstructions:** [188 records](../docs/OBSTRUCTION_MATRIX.json).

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
