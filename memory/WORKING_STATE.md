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

- **[M139](../research/08_open_exploration/2027-01-01_move139-sym-c5-scaling-pstar-weighted-pentagon-and-rare-spacer-type-capacity/README.md):** `m=4 N_++TH'+Gal=0.403046` dual audit (`gap=2.05e-8`, `u1=460/1750, u2=0/1765`, `r=2,4` joint jump); `Sym^m(V_+)+Gal` peaks `m=6: 0.3392→m=10: 0.2214` (`PairCap` slack); **$(P^*)^4$ rare-spacer `18,171,374,529` (`367.1529, c7=3.25814`)**; `P^{*2} N_+=134,753.00`, `P^{*3} TH'_3=49,666,517`; exact shell laws `min(k,2n_4+1)`.
- **[M138](../research/08_open_exploration/2027-01-01_move138-schur-weyl-c5-4-dual-nplus-c7-th3-envelope-and-h7-quotients/README.md):** Schur–Weyl `C_5^4` (`16` blks `<=20`, `max_sum=25.000000 opt`): `TH'+Galois=0.3646` (`dual gap=1.1e-8`), **`N_++TH'+Galois=0.4030` (`84%` of `0.48`, `2.52×` deg-2)**; `C_7^{2,3}` `N_++TH'_3=10.074`/`35.532` (`min -lnR/d: 0.0193→0.0054`, `3.6×` drop); `C_7^5/H_7` (`14` orb) `<=336` (`350` prev), `C_7^6/H_7` (`9` full-supp) `<=1050` (`Eadd=68.6` vs `44.9`).
- **[M137](../research/08_open_exploration/2027-01-01_move137-th-c5-4-rigid-var-c7-size-biased-potential-and-lu1sq-kleinian/README.md):** `C_5^4` `TH+Galois` **`0.3317`**, `TH'+Galois` **`0.3641`** (`2.28×` deg-2 SDP, `inacc`, `m=2` locked `0.24`), Hessian `2.218>1.6`, `+33 WTheta` decays `O(1/m)`; `R_d=E_nu[m_{u_1}]=e^{-dH_2}` (`I_367: 87.5%, eq1_out=0, nu_b1=0.841, Eadd=49.55` vs `d6: 44.90`, `C9_75: eq1_out=44`); Krawtchouk Int-Pair `d=2: M=10` exact; `max_lu1_sq` `105`/`1120` (cold `944`); Kleinian base-$\omega$ `29,85,243,721`.
- **[M136](../research/08_open_exploration/2027-01-01_move136-nonlinear-01-mgf-contraction-law-c5-to-c7/README.md):** `Thm 136.1` exact (`<=1.1e-15`) on `11` linear/nonlin `C_5^{2,4,6}` codes + `39` switches (`min Var(Z_0)/m>=0.1200`), **`CLARABEL` deg-2 SDP collapses `0.12→0.04→0.00` (`m=2,4,6`)**; `C_7` `2n:n` + zero-free MGF (`<=5.6e-17`, `I_367 G12=0.0273, B_op=0.0995`); `L^1` coherence `0.57–0.71` vs `p_mix` non-int `0.02–0.32`.
- **[M135](../research/08_open_exploration/2027-01-01_move135-s1-gram-telescoping-s3-f1c-k4-killshot-and-s4-qh3-subgroup-quotients/README.md):** `S1` `s_KKT=1` on all `C_7`, exact $S_n$-avg Gram telescoping puts **`90–98%` of $\ln R_n$ in `7^j>M`** (`72–85%` at `j=d`, `13–18%` `{±1,±2}` leak); `F1c` `k=4` locked (`CB7=71`, `r_0^3 h=0.9716`; `C5=69/73`, `0.9688`); **`Q_H^2/H_7=21/21`**, `Q_H^3/H_7=84`.
- **Earlier (`M50–M134`):** Archived in [`WORKING_STATE_HISTORY.md`](WORKING_STATE_HISTORY.md) & [`research/README.md`](../research/README.md).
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
