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

- **[M144](../research/08_open_exploration/2027-01-01_move144-q5a-noncirc-n4-minrk19-and-q2-d6-nonproduct-quotients/README.md):** **`Thm 144.1`: `H_{4,2}=Cbar_7^2[K_4]` (`196`v) necessary for `r=19`; `C_5^4` `minrk_F>=20` all fields; `H_f^F(Cbar_7^2)>=14/3>4.4517`**; block ALS `r=14/19` blow up (`max|M|=27..157`) vs `r=5b` (`1.00`), `F_29`/`F_2` `0` hits, `242` quotients `>=5.0`; `Q2 d=6`: `C12_negacyc_aff=1,053→1,056`, `1D geom N=1328=1,003→1,037`, **`2D_13x103: 845→1,076` (`max_span=21`, `V_6=0.239`)**.
- **[M143](../research/08_open_exploration/2027-01-01_move143-q5a-cbar7-or-minrank-and-q2-d6-s401-lovasz-homotopy/README.md):** **`Thm 143.1`: `minrk_F(Cbar_7^{*n})>=ceil(2^{n-1}*7/3)` all fields** (`n=3: 10>9.393` closed; `n=4: 19<19.818` first live; `0` circ hits); **`S_367..S_500 ⊠ C_7` exact `Optimal=1,101`**, C99 homotopy `982..1,001` (`gamma=0` polarizes `span=299`).
- **[M142](../research/08_open_exploration/2027-01-01_move142-gap-anatomy-fourier-realspace-g27-and-binary-leakage/README.md):** Gap-anatomy `V_d=vt^d/M-1`: `C_7` **`R^2_mult: 1.00→0.086 (I_367)→0.065 (M1120)`** (`91.4%` long-range `±2/±3` interference!), **`n_2>=1=90.9%`**, `wt/d=0.821`, **`N_eff_f=0.135`** (vs `M1120: 0.740`); **`C_9` drains `0.090→0.056→0.023` (`R^2=1.0, Neff=0.006`)**, **`C_11` mirrors `C_7` (`0.093, R^2=0.19, Neff=0.32`)**, **`G_27` explodes `0.50→1.25→2.38`**; `V_free(S_401)=0.0902<0.0952` (`C_9 M=82: 0.0346>0.0233`).
- **[M141](../research/08_open_exploration/2027-01-01_move141-asymmetric-pr-pstar-k56-and-m6-mixed-parity-c5/README.md):** **`P_R k=4` `sp<=3: 12,619,994,177` (`opt`), full `12,620,017,857` (`eff=367.1699`, `|IS|=21`)**; `k=5,6`: `367.136/367.157` (`P_R`); `L1` decays `k=4..32`, `max_p C_GV==alpha_1`; **first-ever `m=6` mixed-parity `Z_2^6⋊S_6` SDP (`OPTIMAL` `16` blks): `TH+Gal=0.3998`, `TH'+Gal=0.4516` (`+33%` vs `Sym^6=0.3392`, sub-linear `+0.125→+0.087`)**.
- **[M140](../research/08_open_exploration/2027-01-01_move140-pstar-clique-cpsat-s3-nplus-and-cross-parity-c5/README.md):** Clique-MILP **`P* k=4`: `sp<=3: 18,172,109,761` (`opt`), full `18,172,117,953` (`367.1566`, `|IS|=21`)**; **`P_R k=4 sp<=2: 12,619,324,481` (`opt`, `eff=367.1653`)**; `Z_k`-cyclic `<=367.012`; `k=2` `N_++TH'==alpha_w` (`gap~1e-8`), `k=3` $S_3$ kills `97.4%/97.1%/100%/85%` of `TH'-alpha_w`; `m=4` odd `r in {1,3}` essential (`r in {0,2,4}` drops to `0.293/0.362`, `u2=0`); `P* C_GV=0.0788` vs `Marton=0.1418`.
- **Earlier (`M50–M139`):** Archived in [`WORKING_STATE_HISTORY.md`](WORKING_STATE_HISTORY.md) & [`research/README.md`](../research/README.md).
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
