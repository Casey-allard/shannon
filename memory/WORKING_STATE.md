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

- **[M128](../research/08_open_exploration/2027-01-01_move128-asymmetric-convexity-reduction-and-2n-clique-ray-hierarchy/README.md):** `Thm 128.1` asymm-to-sym convexity reduction (`100/100`, `1.29e-10`; M127 cut = omitted star $R_0$); `Thm 128.2` $\mathrm{CLQ}_n(C_p)$+PSD: `C_5^{1..4}` exact, Baumert `h(p/2)^{n-1}` (`C_9^3=81` exact `Fraction`+`H_3`), **strict `CLQ_3(C_7)=36.33154<min(vt_7^3,36.75)`** (`2` cuts, gap `7.8e-14`), flat decay `6.1e-16`; `Thm 128.3` alt-SDP collapses $\mathrm{LL}_4^{\mathrm{all}}(C_7)=\vartheta_7^4$ (`38` cuts, `1.00000000019`) & $\mathrm{LL}_4^{\mathrm{all}}(C_9)=\vartheta_9^4$ (`1` rd); `H_2^LP` `n=2` `INFEAS`, `n=3,4` `gap=0`; `0` $C_5$ in $C_7^2$.
- **[M127](../research/08_open_exploration/2027-01-01_move127-gap-anatomy-block-ll-psi-kleinian-7adic-c9/README.md):** `Thm 127.1` $e_{\{0,1\}}^{\otimes 2}\otimes w^{(1/2)}\le 3$ kills `B_3` (`3.0787`, `+2.62%` — exposed M126 sym-only blind spot!), greedy $\Psi_I$ locks $h^d$, `1/d` `d=6~1210`; `Thm 127.2` Kleinian $\mathbb{Z}[\frac{1+i\sqrt{7}}{2}]$ period-3 law, `norm>=3` (`10,30,61`), $7$-adic Frostman (`0` viol., `sum_dim=1.1717`); `Thm 127.3` Fermat `C_5:5, C_9:81 (0.76%, neg=0, locked), C_{17}:4913 (0.65%)` vs Mersenne `C_7,C_{15},C_{31}`; `C_{11}^3=148` (`neg=0.0008`).
- **[M126](../research/08_open_exploration/2027-01-01_move126-weighted-lovasz-curvature-legendre-hierarchy-and-signed-tiling/README.md):** `Thm 126.1` Shift-Max, exact $c_2(C_p,k)$ (`20/20`, `9.1e-5`, $p^2 c_2(1)\to\pi^2/4$), & $w_1^*(C_p)=1/2$; `Thm 126.2` $\mathrm{LL}_n(G)$ kills `p_mix`/`p_3comp` (`1.1059^n`), kills `B_2` (`1.1448`), `LL_2(C_7)<=10.9367` (root `3.3071`), `B_3` flat barrier (`LL_{3,4}=vt_7^{3,4}`); `Thm 126.3` $\Psi_I=\mathbf{1}_I*\phi_1^{\otimes d}$ (`C5` flat, `I_3..I_367` excess `1.147->1.437`, neg at $d\ge 4$); `Thm 126.4` $2A_I^2\le A_I+A_3$ (`0` viol.).
- **[M125](../research/08_open_exploration/2027-01-01_move125-complete-c5-cp-cq-and-quadratic-epq-uniqueness/README.md):** `Thm 125.1` complete all-$(p,q)$ $\alpha(C_5⊠C_p⊠C_q)$ (`C_5⊠C_9` `p_0=9`, `40`-IS, Double-Stab `(9,9)..(13,13)`); `Thm 125.2` $E_{(q^2+1)/q}^2$ `2p` linear cosets (`q=2..5`), $\sigma_{\mathrm{odd}}\ge 3$ (even `q=2,4`), unconditional $\sigma_{\mathrm{odd}}\ge q+1$ ($\forall$ odd $q\ge 3$), `E_{10/3}^2⊠C_5=20`; `Thm 125.3` `C_5^3⊠C_p=5p` ($\forall$ odd $p\ge 5$), `C_5⊠E_{11/3}` `p_0=13` (`45`-IS).
- **[M124](../research/08_open_exploration/2027-01-01_move124-odd-cycle-slack-invariant-and-all-p-phase-laws/README.md):** `Thm 124.1` $\sigma_{\mathrm{odd}}(G)$ duality & $\mathcal{M}(G)$ odd girth ($\sigma_{\mathrm{odd}}\in\{0,1\}$ on `C_5..C_{13},E_{p/q},P_{13,17}`); `Thm 124.2` all-$p$ rigidity: `C_5^2` `5(p-1)/2`, tri-uniq $\alpha=3$ (`K_3□K_3`-bar,$\overline{G_{27}}$) `3(p-1)/2`, `G_27` `3p-2`; `Thm 124.3` delayed jumps: `C_5⊠C_7` (`p=5:15`, `p=7..11:(7p-3)/2`, `p≥13:(7p-1)/2`), `C_7^2` (`p=5,7:5p-2`, `p=9..19:5p-1`, `p≥21:5p`), `C_5⊠E_{11/4}` (`p≥9:22+`), `C_5⊠E_{10/3}` (`p≥5:3p`); `Prop 124.4` $\sigma_7/\alpha_d=[1,.333,.400,.455,.204]$.
- **Earlier (`M50–M123`):** Archived in [`WORKING_STATE_HISTORY.md`](WORKING_STATE_HISTORY.md) & [`research/README.md`](../research/README.md).
- **`wick`:** 32 CPUs (`CUDA_VISIBLE_DEVICES=""`); **ZERO matmul** (ternary bitshifts+XOR+popcount+`uint8 Z/256Z`).
- **Obstructions:** [200 records](../docs/OBSTRUCTION_MATRIX.json).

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
