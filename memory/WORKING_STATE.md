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

- **[M131](../research/08_open_exploration/2027-01-01_move131-kleinian-bispectrum-weighted-galois-amgm-and-shifted-complex-phason/README.md):** `Thm 131.1` $\mathcal{B}_{\mathrm{QR}}\in\mathbb{Z}[\frac{1+i\sqrt{7}}{2}]$ (`<=1.7e-17` trans-inv., `0` par. viol., chirality `0%->99.9%` on `I_3..d6_M1120` vs `0%` inv-sym); `Thm 131.2` `CLQ_n+GM_FP`: `10.3551, 36.2335`, **`n=4: 121.144539 < vt_7^4`** (`rho_GM=0.066534`, `gap4/3=0.066047`, `N_crit^{1/3}=6.090`); `Thm 131.3` shifted 2D $\mathbb{Z}[i]$ `102`/`993` (`+190` vs M130, `<1120`), $\mathbb{Z}[\omega]$ `99`/`911`.
- **[M130](../research/08_open_exploration/2027-01-01_move130-complex-bispectrum-phason-resonances-and-galois-3class-quantization/README.md):** `Thm 130.1` Sayre cubic `<1e-10`, `d=4` `e_FA` bump `0.0693`, sign-lock `(1,2,-3)<0` (rational $\mathrm{Re}\,\mathcal{B}$), RAAR `C7_I10=4.4e-16` vs `B_4^{all}=0.688`; `Thm 130.2` `7^5≡-1(382)` isolated `d=4..10`, 2D $\mathbb{Z}[i]$ `101/803` vs 1D `89/433`; `Thm 130.3` Galois 3-class `INFEAS` `C_7^{1..6}` (`C_5` even `FEAS`, odd `INFEAS`), `0` zeros on `I_3..d6_M1120` (`min=1/7`), `B_4^{all}` violates `6/7`.
- **[M129](../research/08_open_exploration/2027-01-01_move129-entangled-2block-collapse-psi-integrality-and-d6-unfreezing/README.md):** `Thm 129.1` $n$-block ceiling $\vartheta_p^n-2^n+1\le 1+\vartheta(C_p^n\setminus N[0])\le\vartheta_p^n$ (`C_7^2:10.748,vt'=10.633`), `TH(C_7^2)+PSD=TH'+PSD=10.500`, `C_7^4` entangled 2-block collapses to $\vartheta_7^4$ (`2` rds, `1` cut, `14`-seed `1.000000006`, `I_108:0.724`); `Thm 129.2` 3-way $\{0,1\}$ $\Psi_I$-split (`<=6.9e-17`, `10` codes: $E_I$ `1.147->1.804`, `d6_M1120` `wIc=96.39%` vs `B_4^{ent}` `E_I=1`); C99 `d=6` LNS (`33,920` iters, `87.1%` acc.): `best=1,120` (`ax0_span=129`, polarized basin).
- **[M128](../research/08_open_exploration/2027-01-01_move128-asymmetric-convexity-reduction-and-2n-clique-ray-hierarchy/README.md):** `Thm 128.1` asymm-to-sym convexity reduction (`100/100`, `1.29e-10`; M127 cut = omitted star $R_0$); `Thm 128.2` $\mathrm{CLQ}_n(C_p)$+PSD: `C_5^{1..4}` exact, Baumert `h(p/2)^{n-1}` (`C_9^3=81` exact `Fraction`+`H_3`), **strict `CLQ_3(C_7)=36.33154<min(vt_7^3,36.75)`** (`2` cuts, gap `7.8e-14`), flat decay `6.1e-16`; `Thm 128.3` alt-SDP collapses $\mathrm{LL}_4^{\mathrm{all}}(C_7)=\vartheta_7^4$ (`38` cuts, `1.00000000019`) & $\mathrm{LL}_4^{\mathrm{all}}(C_9)=\vartheta_9^4$ (`1` rd); `H_2^LP` `n=2` `INFEAS`, `n=3,4` `gap=0`; `0` $C_5$ in $C_7^2$.
- **[M127](../research/08_open_exploration/2027-01-01_move127-gap-anatomy-block-ll-psi-kleinian-7adic-c9/README.md):** `Thm 127.1` $e_{\{0,1\}}^{\otimes 2}\otimes w^{(1/2)}\le 3$ kills `B_3` (`3.0787`, `+2.62%` — exposed M126 sym-only blind spot!), greedy $\Psi_I$ locks $h^d$, `1/d` `d=6~1210`; `Thm 127.2` Kleinian $\mathbb{Z}[\frac{1+i\sqrt{7}}{2}]$ period-3 law, `norm>=3` (`10,30,61`), $7$-adic Frostman (`0` viol., `sum_dim=1.1717`); `Thm 127.3` Fermat `C_5:5, C_9:81 (0.76%, neg=0, locked), C_{17}:4913 (0.65%)` vs Mersenne `C_7,C_{15},C_{31}`; `C_{11}^3=148` (`neg=0.0008`).
- **Earlier (`M50–M126`):** Archived in [`WORKING_STATE_HISTORY.md`](WORKING_STATE_HISTORY.md) & [`research/README.md`](../research/README.md).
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
