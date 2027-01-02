# $\Theta(C_7)$ — Live Working State

_Updated 2027-01-02 UTC. [Research board](../docs/RESEARCH_BOARD.md) · [Atlas](../docs/MATHEMATICAL_ATLAS.md) · [Socratic Notebook](../docs/SOCRATIC_NOTEBOOK.md) · [Registry](../research/README.md)._

## Audited bounds

$$\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$

- **Lean 4 lower bound:** `3.258840066218353` ([`ShannonC7/Main.lean`](../ShannonC7/Main.lean), 74 files, 20,010 thms, `0 sorry`).
- **`d = 700` `C23` lower checkpoint:** `3.2588407547461085`.
- **Interpolated Ocean:** [3.258858884021](../research/08_open_exploration/2026-12-30_move101-gemini-moonshots/phase1_moves/OCEAN_HULL.md) (two integer checks).
- **Lovász theta upper:** `3.3176672073940954`.
- Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.

- [Corners](../research/08_open_exploration/2026-12-30_move101-gemini-moonshots/phase1_moves/OVERLAP_EXCHANGE.md) · Joint overlap and Hall injections.

## Key Verified Benchmarks

- **[M151](../research/08_open_exploration/2027-01-02_move151-deep-reset-prior-art-invention-council/INVENTION_BLUEPRINT.md):** Deep-reset council (`R1–R7` 7/7): **`H1`** `Q(zeta_5)` `gcd=16=2^4` (`S_21/87` char-!=2 dead) & `minrk_circ_{F_7}=6`; **`H2`** `Thm BD-Fin`/`R12-Sym`, `0/42` Class B, Class A `G_43` (`wick`); `H3` halted (`G_27=9`); `H4/H5/H6` closed.
- **[M150](../research/08_open_exploration/2027-01-01_move150-q5a-kway-union-lp-cadical-f2-and-q2-d6-multiseed-psi-ei-bls/README.md):** `k`-way `N_cup`+`Z_P` LP **breaks `I_10=1.0` (`1.540`)**, `lb=14/3`; `CaDiCaL` `F_2` (`5/5` calibs) hits parity-CDCL wall `>=138v`; **`Q2 d=6`: `7x192→1,103` (`>3×367`, `V_6=0.209`)**, `7x191→1,100`, neutral beats `1-1` `E_I`.
- **[M149](../research/08_open_exploration/2027-01-01_move149-q5a-chib-cores-wrap-lp-and-q2-d6-tabu-largekick-h49-dislocate/README.md):** `|D_10|=7`, `H_min^(19/4)==48v` (all `9` `47v` `=4.70`); **`chi_3(S_4)=14` (`46v`), `chi_4(H_min^(14/3))=19` (`47v`)** (refutes M148 `k=1` stall); wrap `DFZ+capR`=`14/3` (`I_10=1.0`); `Q2`: `H49` optimal `10/10` `<=44`-cw, **`7x191→1,097`**, `7x192 km=4→1,099`.
- **[M148](../research/08_open_exploration/2027-01-01_move148-q5a-warmstart-seam-chif-and-q2-d6-h49-burst-7x192-push/README.md):** Exact `chi_f(S_k)=14/3` (`k=0..4`), `4.70/4.80/4.90` (`k=5..7`); warm-start from `S_k0_42` stalls `+4`/v at `k=1` (no `F_2/F_3` split); **`Q2 d=6`: `2D_7x192_M147_s1_km1` (`largekick`)→`1,101` (`V_6=0.211`, `span=46`)**, `H49` self-heals `8/8`.
- **[M147](../research/08_open_exploration/2027-01-01_move147-q5a-core-obstruction-k3-k4-and-q2-d6-h7-h49-beatty-release/README.md):** `DFZ+capR` (`49,432+1,168` rows) = `14/3`; **`S_k0_42` (`85.7%` torus) exact `SAT` (`r=14,19` `F_2/F_3`)**, seam jumps at `x=6` (`28/30, 36/36`); **`Q2 d=6`: `2D_7x192_SA`→`1,095` (`4s`) / `1,094` (`45s`, `V_6=0.219`)**; `H49_1078` has `0` `m=1` verts (`nt=0`).
- **[M146](../research/08_open_exploration/2027-01-01_move146-q5a-dfz-meet-lp-f2-f3-noncirc-and-q2-d6-coprime-2d-fast-bls/README.md):** **`U_49` (`490×49` `I_10`) tightens `H_f^D(Cbar_7^{*2}) ∈ [14/3, 49/10]` (`-30%`)**; `DFZ-MEET` (`42,994` rows, `viols<=3.1e-15`) stays `14/3`; `K`-pivot WalkSAT (`10/10` calibs) `+20`/rk, no `F_2/F_3` split; **`Q2 d=6`: `2D_7x191_SA`→`1,083` (`293k/s`, `span=26`, `V_6=0.231`)**, `15/15` slabs `0` gain.
- **[M145](../research/08_open_exploration/2027-01-01_move145-q5a-polymatroid-ingleton-cbar7sq-and-q2-d6-unpolarized-augmenting-bls/README.md):** `Cbar_7^{*2}` `246`-orb+Ingleton LP = `14/3` (`viols<=3.1e-15`); `G_min` `F_2/F_3` split; aug BLS `d=4: 108` (`2s`), `d=6`: `2D_13x103→1,071`.
- **[M144](../research/08_open_exploration/2027-01-01_move144-q5a-noncirc-n4-minrk19-and-q2-d6-nonproduct-quotients/README.md):** **`Thm 144.1`**: `H_{4,2}=Cbar_7^2[K_4]` (`196`v) nec. for `r=19`; `C_5^4 minrk_F>=20`; `H_f^F(Cbar_7^2)>=14/3`; `Q2`: `C12_negacyc_aff→1,056`, **`2D_13x103→1,076`**.
- **Earlier (`M50–M143`):** Archived in [`WORKING_STATE_HISTORY.md`](WORKING_STATE_HISTORY.md) & [`research/README.md`](../research/README.md) (`M143`: `Thm 143.1` `n=3` closed, `n=4:19`; `M142`: `R^2_mult→0.065`).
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
