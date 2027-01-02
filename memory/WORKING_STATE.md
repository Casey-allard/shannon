# $\Theta(C_7)$ — Live Working State

_Updated 2027-01-01 UTC. [Research board](../docs/RESEARCH_BOARD.md) · [Atlas](../docs/MATHEMATICAL_ATLAS.md) · [Socratic Notebook](../docs/SOCRATIC_NOTEBOOK.md) · [Registry](../research/README.md)._

## Audited bounds

$$\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$

- **Lean 4 lower bound:** `3.258840066218353` ([`ShannonC7/Main.lean`](../ShannonC7/Main.lean), 74 files, 20,010 thms, `0 sorry`).
- **`d = 700` `C23` lower checkpoint:** `3.2588407547461085`.
- **Interpolated Ocean:** [3.258858884021](../research/08_open_exploration/2026-12-30_move101-gemini-moonshots/phase1_moves/OCEAN_HULL.md) (two integer checks).
- **Lovász theta upper:** `3.3176672073940954`.
- Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.

- [Corners](../research/08_open_exploration/2026-12-30_move101-gemini-moonshots/phase1_moves/OVERLAP_EXCHANGE.md) · Joint overlap and Hall injections.

## Key Verified Benchmarks

- **[M142](../research/08_open_exploration/2027-01-01_move142-gap-anatomy-fourier-realspace-g27-and-binary-leakage/README.md):** Gap-anatomy `V_d=vt^d/M-1`: `C_7` **`R^2_mult: 1.00→0.086 (I_367)→0.065 (M1120)`** (`91.4%` long-range `±2/±3` interference!), **`n_2>=1=90.9%`**, `wt/d=0.821`, **`N_eff_f=0.135`** (vs `M1120: 0.740`); **`C_9` drains `0.090→0.056→0.023` (`R^2=1.0, Neff=0.006`)**, **`C_11` mirrors `C_7` (`0.093, R^2=0.19, Neff=0.32`)**, **`G_27` explodes `0.50→1.25→2.38`**; `V_free(S_401)=0.0902<0.0952` (`C_9 M=82: 0.0346>0.0233`).
- **[M141](../research/08_open_exploration/2027-01-01_move141-asymmetric-pr-pstar-k56-and-m6-mixed-parity-c5/README.md):** **`P_R k=4` `sp<=3: 12,619,994,177` (`opt`), full `12,620,017,857` (`eff=367.1699`, `|IS|=21`)**; `k=5,6`: `367.136/367.157` (`P_R`); `L1` decays `k=4..32`, `max_p C_GV==alpha_1`; **first-ever `m=6` mixed-parity `Z_2^6⋊S_6` SDP (`OPTIMAL` `16` blks): `TH+Gal=0.3998`, `TH'+Gal=0.4516` (`+33%` vs `Sym^6=0.3392`, sub-linear `+0.125→+0.087`)**.
- **[M140](../research/08_open_exploration/2027-01-01_move140-pstar-clique-cpsat-s3-nplus-and-cross-parity-c5/README.md):** Clique-MILP **`P* k=4`: `sp<=3: 18,172,109,761` (`opt`), full `18,172,117,953` (`367.1566`, `|IS|=21`)**; **`P_R k=4 sp<=2: 12,619,324,481` (`opt`, `eff=367.1653`)**; `Z_k`-cyclic `<=367.012`; `k=2` `N_++TH'==alpha_w` (`gap~1e-8`), `k=3` $S_3$ kills `97.4%/97.1%/100%/85%` of `TH'-alpha_w`; `m=4` odd `r in {1,3}` essential (`r in {0,2,4}` drops to `0.293/0.362`, `u2=0`); `P* C_GV=0.0788` vs `Marton=0.1418`.
- **[M139](../research/08_open_exploration/2027-01-01_move139-sym-c5-scaling-pstar-weighted-pentagon-and-rare-spacer-type-capacity/README.md):** `m=4 N_++TH'+Gal=0.403046` dual audit (`gap=2.05e-8`, `u1=460/1750, u2=0/1765`, `r=2,4` joint jump); `Sym^m(V_+)+Gal` peaks `m=6: 0.3392→m=10: 0.2214` (`PairCap` slack); **$(P^*)^4$ rare-spacer `18,171,374,529` (`367.1529, c7=3.25814`)**; `P^{*2} N_+=134,753.00`, `P^{*3} TH'_3=49,666,517`; exact shell laws `min(k,2n_4+1)`.
- **[M138](../research/08_open_exploration/2027-01-01_move138-schur-weyl-c5-4-dual-nplus-c7-th3-envelope-and-h7-quotients/README.md):** Schur–Weyl `C_5^4` (`16` blks `<=20`, `max_sum=25.000000 opt`): `TH'+Galois=0.3646` (`dual gap=1.1e-8`), **`N_++TH'+Galois=0.4030` (`84%` of `0.48`, `2.52×` deg-2)**; `C_7^{2,3}` `N_++TH'_3=10.074`/`35.532` (`min -lnR/d: 0.0193→0.0054`, `3.6×` drop); `C_7^5/H_7` (`14` orb) `<=336` (`350` prev), `C_7^6/H_7` (`9` full-supp) `<=1050` (`Eadd=68.6` vs `44.9`).
- **Earlier (`M50–M137`):** Archived in [`WORKING_STATE_HISTORY.md`](WORKING_STATE_HISTORY.md) & [`research/README.md`](../research/README.md).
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

- **Socratic Notes:** [`SOCRATIC_NOTEBOOK.md`](../docs/SOCRATIC_NOTEBOOK.md) · **Handoff:** [`ASTRA_HANDOFF.md`](../docs/ASTRA_HANDOFF.md) · **Atlas:** [`MATHEMATICAL_ATLAS.md`](../docs/MATHEMATICAL_ATLAS.md) · **Seams:** [`SYNTHESIS_PLAYBOOK.md`](../docs/SYNTHESIS_PLAYBOOK.md) · **Plan:** [`PLAN.md`](../PLAN.md)
- **Zero-bloat recall:** `atlas_query.py --open-seams` · `archive_search.py "<concepts>"` · **Registry:** [`research/README.md`](../research/README.md)

## Maintenance Rule

Update **only** when the certified corridor, a major theorem/refutation, or the seam table changes.
