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

- **[M118](../research/08_open_exploration/2027-01-01_move118-atg-mod2haemers-galois-ocean/README.md):** Strategic reset from *Arithmetic tensor geometry* (`0%` `wick` CPU, audited): `T1`: closed finite `b=0` `H_{2,app}` (`C_7^2`: `200|B|=980k`), general `<a,b,c>` mod-2 3-tensors (`C_7^2`), & single-wire `n<=5` (`Tao` lifts `10.98->13.24`); `T2`: closed `(C1)-(C7)+d_perp>=2+O(1)` Cut-MI (`B_2+C_2` `0.313/n->0`) & plain `Band` AC-3 (`I_3^n`), resolved primal `σ_3(U_7^umbrella)⪰0` (`op=2.8629<3.3177`) vs dual `σ_3(M_7)` (`op=5.4940`, indef.), flagged `w_3=0` idempotence / `I_{π_IS}` / `H_0=2` hinges; `T3`: `Ocean` zero-default (`96/98` at `1149`, `98/98` at `1181`), `rot_helps=0/601` (`R^5->R^2`), sound external `float64` gains `+1.819e-5` (rnd 1250, `22.44x` hull) & `+2.242e-5` (`K=15` BPTT+`R^81`, `~+1.58e-14` in `t`, pending `2^-192` replay), `H_5` typo `(0,4):2->3`.
- **[M117](../research/08_open_exploration/2027-01-01_move117-opusa-685-k3excl-sep16/README.md):** `T1`: joint $(D_5\wr S_4)\times W(E_6)$ Schrijver+eq SDP `85.0554` (`3.01x`, `IS_6: 85.0010`), `3*IS_25` `8.28x`, $\alpha_2(C_5\boxtimes G_{27})=6$; `T2`: full `(C6)` Delsarte LP `gap=0`, all-$n$ `p_mix` `0.313/n -> 0` (forces nonlinear $\{0,1\}$-integrality); `T3`: `ACT16` `364`-clique, 2-gate `m=2` `363.4123`, 1-/2-gate ceilings $\le\alpha_G$ (`N+A+O=503`), `d6_M1120` `0` swaps.
- **[M116](../research/08_open_exploration/2027-01-01_move116-opusa-n1-h2fiber-global-d6cavities/README.md):** `T1`: `324`-orb $W(E_6)$ exact PSD closes ALL $n_1\le 5$ on $C_5^4\boxtimes G_{27}$ (`[6,85]`/`[7,83,1]` unique), $\alpha_1^2\le 1/9$, excess $\le 524/11025$; `T2`: $k$-tube Parseval `3.638x` `T_1`, $B_{\mathrm{Bool}}(g)$ (`0.000526` Ocean), 2-shell `(C1)-(C5)` $\to 0$ (needs $k_j=\pm 3$ excl.); `T3`: `d6_M1120` `61/353=0.1728` (`7.93x` `baseR5`), `m=2` `SEP7` `366.8912`, Collatz–Wielandt single-gate `baseR5` $\le 367.0$.
- **[M115](../research/08_open_exploration/2027-01-01_move115-tunneling-h2fiber-wittcarry-opusa/README.md):** `T1`: $e^{-n H_2^{\mathrm{fiber}}}=\sum T_c$ kills $c\le 0.011089n$ (`2(I+u_1 A)`), $\frac{1}{n}\mathbb{E}_{\pi_{\mathrm{IS}}}[w_1+w_2]=\bar{\eta}$, $T_{\ge 2}$ `0->0.1912`, phase decoupling `(O1)-(O4)` refuted; `T2`: $\mathcal{K}_2/\mathcal{K}_3/(U_3,\chi_j)$ $\mathbb{F}_2$ `freeRank` refuted (`M=30/32`, `C5_4_KF`, `I_367=0`), snapping $\alpha(E_{7m/2m}^d)=\alpha(C_7^d)$, Witt-carry `31..1050` deficit $\ge 0.1288$; `T3`: $W(E_6)$ `324`-orb int PSD closes $n_1=0$ on $C_5^4\boxtimes G_{27}$ at $\le 174<175$ ($n_1\ge 5$ for $\ge 176$), `150v` non-subgroup `1`-sets.
- **Earlier (`M50–M114`):** Archived in [`WORKING_STATE_HISTORY.md`](WORKING_STATE_HISTORY.md) & [`research/README.md`](../research/README.md).
- **`wick`:** 32 CPUs (`CUDA_VISIBLE_DEVICES=""`); **ZERO matmul** (ternary bitshifts+XOR+popcount+`uint8 Z/256Z`).
- **Obstructions:** [197 records](../docs/OBSTRUCTION_MATRIX.json).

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
