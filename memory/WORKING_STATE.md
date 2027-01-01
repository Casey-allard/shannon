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

- **[M123](../research/08_open_exploration/2027-01-01_move123-quadratic-bridge-and-odd-cycle-d3-synergy/README.md):** `Thm 123.1` $E_{(q^2+1)/q}\le_{\mathrm{cohom}} C_{2q+1}$ ($\alpha_2=q^2+1$, $\alpha_4(E_{10/3})=100$); `Thm 123.2` exact Parseval Deficit ($4(q-1)$ annih., `err<=5.4e-16`); `d=3` collapses `E_{11/3}` (`4.39×`) & `E_{10/3}` (`1311×`); `C_9^3` off-$I$ tiling `3u^2+u^3=1`; exact **`C_5^2×C_{11}=25`**, **`C_5×C_7×C_9=30` (`+2`)**, **`C_5×C_7×C_{11}=37` (`+2`)**; Marton climb `0.472->0.640`.
- **[M122](../research/08_open_exploration/2027-01-01_move122-odd-cycles-c5-c7-c11-obstruction-sandwich/README.md):** Cross-cycle `C_5..C_{13}` & `E_{11/4}/E_{11/3}` sandwich: `Thm 122.1` rank-3 $\sigma_j(U_p)$, PSD=`1,2,1,3,3` (`C_9` drops to `1`), rank-1 intertwining, `C_{11}` PD `H_135` (`1.419`); `Thm 122.2` all-$n$ Galois Non-Tiling $\forall$ prime $p\ge 7$ (fails `[5,9,21]`); `D_KL/d` peak `C_7` (`0.0121`), `C_{11}` (`0.0074`) vs `C_9` (`0.0042`), `C_{13}` (`0.0038`), `E_{11/3}` (`0.00087`); `C_11bar↛(C_5∪C_7)bar`; `C_5^2×E_{11/3}=16`.
- **[M121](../research/08_open_exploration/2027-01-01_move121-c5-nonlinear-var-zero-conservation/README.md):** `Thm 121.1` ALL $5^k$-ISs in $C_5^{2k}$: $\operatorname{Var}(\phi)+5\operatorname{Var}(Z_0)=8m/5$, $\operatorname{Var}(Z_0)>0$; `Thm 121.2` dup-col barrier ($\eta\le\frac{\ln 5}{2}$); `Thm 121.3` C99 ALL `25,144×625` $C_5^4$ (`2,330` switched): max `Var=4.0`, `count>100=0`; `TH(C_5^2)` `max 2.304`, `min Var(Z_0)=0.24`; `eta_c=0.1186`.
- **[M120](../research/08_open_exploration/2027-01-01_move120-c5-qt-smooth-peak-vs-kink/README.md):** Theorem-first $C_5$ pivot: `Thm 120.1` $C(C_5,P_a)=\lambda(C_5,P_a)=H(P_a)/2$ ($\forall a\in[0,1]$); `Thm 120.2` parallel-col exclusion & `8/5` curvature gap $c_{\mathrm{code}}\ge 8/25>1/5=c_\lambda$ (all shifted linear $[2k,k]_5$ ISs, $I_1\times I_4$ beats time-sharing); `Conj 120.3` nonlinear cap $\operatorname{Var}(\phi)\le(8/5-\varepsilon)2k$.
- **[M119](../research/08_open_exploration/2027-01-01_move119-copsd-umbrella-coupled-ideal-weighted-c5/README.md):** `T1`: `U_1 U_3=(vt_1 vt_3/7)J`, Co-PSD/Schur-Hadamard/Boolean-Schur/Dual-`M_3`/`O_K`-trace/minor-product all closed at $\vartheta_7^n$; `T2`: proper 1–2-site erasure falsified on `I_10` (`10/3`), `I_367` resists all fixed 2-site punctures (`sqrt(367/33)=3.3348`); `T3`: `C_7bar->C_7^4` (`emb4`) refutes simultaneous 7-fiber contact converse for all `b<1` (`F_{0.6529}=+0.05351`), `imp(C_5^2)>=3/2`, `imp(G_27)>=8/5`, `opt_b*<=0.5357`.
- **[M118](../research/08_open_exploration/2027-01-01_move118-atg-mod2haemers-galois-ocean/README.md):** `T1`: closed finite `b=0` `H_{2,app}` (`C_7^2`: `200|B|=980k`), general `<a,b,c>` mod-2 3-tensors (`C_7^2`), & single-wire `n<=5` (`13.24`); `T2`: closed `(C1)-(C7)+d_perp>=2+O(1)` Cut-MI (`B_2+C_2` `0.313/n->0`) & plain `Band` AC-3 (`I_3^n`), resolved `σ_3(U_7^umbrella)⪰0` (`2.8629`) vs dual `σ_3(M_7)` (`5.4940`); `T3`: `Ocean` zero-default (`96/98`), `rot_helps=0/601`, `+2.242e-5` BPTT+`R^81` (dropped: `~10^-14`), `H_5` typo `(0,4):2->3`.
- **Earlier (`M50–M117`):** Archived in [`WORKING_STATE_HISTORY.md`](WORKING_STATE_HISTORY.md) & [`research/README.md`](../research/README.md).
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
