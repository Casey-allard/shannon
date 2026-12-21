# Pod 4 — Unclosed upper-bound frontiers beyond Lovasz theta (Round 1)

- **Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
- **Timeline:** tree `tree-a7e8c2de89848c9d`, task `task-38`
- **Lead:** `qd-pod4` (`agents/qd-pod4/`)
- **Roster:** 24 agents = lead + exactly 23 direct workers `qd-p4-w01`..`qd-p4-w23` (`ROSTER.json`, headcount 24; no backups; no new workers spawned after restart)
- **Delivery:** every member has `README.md`, `submission.json`, runnable script(s), and captured output(s) under `agents/<agent>/`.

## 1. Headline (honest)

**No corridor move. No new upper bound below `vartheta(C7) = 3.3176672073940954`. Zero live candidates.**

Certified corridor unchanged:
`3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.

All three assigned frontiers were screened to a **kill/closure** or to a **finite-d-only diagnostic**:

1. **Asymptotic spectrum / Strassen–Zuiddam–Vrana duals — KILLED / CLOSED.**
   - Fractional Haemers over `F_p`, `p in {2,3,5,7,11}`, at blowup `k>=3` is pinned at
     `H_f^{F_p}(C7^{boxtimes k}) = (7/2)^k` by Bucket 16 (exact submodularity, every field)
     plus Bucket 28 / Bukh–Cox strong-product multiplicativity. Values `k=1..4`:
     `3.5, 12.25, 42.875, 150.0625`, all strictly above `theta^k` =
     `3.3176672073940954, 11.006915699018139, 36.51728326918374, 121.15219320529195`.
     Integer minrank floors `ceil((7/2)^k)` = `4, 13, 43, 151` for `k=1..4`.
     No finite-k dip below `theta^k`; no characteristic-dependent break; asymmetric/block/shear
     variants either normalize back to `7/2` or fail multiplicativity/validity.
   - Non-Lovasz quantum functionals: on `C7`, CVZ graph tensor `<C7;2>` gives `4` for every
     `theta` (2-regular graph); clique-fitting 3-tensor gives `F_theta in [4.8712226, 7.0]`;
     rank-4 clique-cover tensor gives `F_theta in [3.3960464, 4.0]`; Vrana theta-body entropy
     simplex maximum is `3.3176672012 = theta(C7)`. On `C7^2`, clique 3-tensor flattening rank is
     exactly `49`, explicit `X=I` orbit lower bound `F_theta >= 23.728809871` for every `theta`,
     quantum Sinkhorn `49.000000000` across all grid points; all far above
     `theta(C7)^2 = 11.006915699`.
   - Spectral-point survey: all known upper spectral points / submultiplicative bounds evaluate
     `>= theta(C7)` on `C7` (most give `3.5`). An abstract finite-axiom LP gives
     `min phi(C7) = 3.258840754746108` = the certified lower ladder, with `theta` feasible:
     no axiom-only linear dual can certify `< theta`. No new sub-theta point constructed.

2. **Higher-order Lasserre / Schrijver `vartheta'` on `C7^3` — NO GAP at level 1; finite-d only above it.**
   - `theta'(C7^3) = theta(C7^3) = theta(C7)^3 = 36.51728326918374` (exact in
     `Q(rho)`, `rho=2cos(pi/7)`; equivalent `theta^3 = -1519 + 392t + 686t^2`, `t=2cos(2pi/7)`).
     Proved analytically (tensor-cube of the entrywise-nonnegative optimal `C7` matrix is optimal
     for `theta'`, and `theta' <= theta`), and verified by exact primal/dual certificate and by
     independent LP/SDP runs to `~1e-13`. **No submultiplicative gap at `d=3`.**
   - Higher levels are **finite-d ceilings only**: prior Stage-41 certified
     `Las_2^+(C7^3) in [33.968681306, 34.029026734]`, sparse `Las_3^+ <= 34.194152` (K=167;
     full K=15,444 unsolved), `S3`-coupled 3-point `35.128204`, Terwilliger `theta_3 ~ 35.1273`
     (see erratum below), `VSC(C7^3) = 36.512219` (SCS only). All are below `theta^3` and above
     `alpha(C7^3)=33`. Bucket-27 fixed-level asymptotic kill applies: any fixed level `k` has
     `theta_k(C7^d)/theta^d -> 1`; no asymptotic `< theta` follows.
   - Fresh work: `d=1` Lasserre-2 validated `3.000000016` (CLARABEL) / `3.000001691` (SCS) /
     `3.000000002` dense = `alpha(C7)=3` (an earlier `1.0` was a Hermitian double-count bug and is
     withdrawn). The exact symmetry-reduced `d=3` Lasserre-2 model was built
     (`22,671` orbit variables + empty, `20` momentum blocks: one `160x160` and nineteen
     `159x159`, `1,406,280` stored upper-triangle nnz, construction `23.3 s`) but **not solved**;
     no certified `d=3` value was produced by w11. `d=2` model: `237` vars, `10` blocks; no
     certified value. `Las_2^+(C7^2)` fresh re-run: `UB_trace 10.010863274`,
     `LB_strict 10.001784583`.
   - Symmetry quotient: `|C7 wr S3| = 2058 = 7^3*6` (BFS from explicit generators: exactly
     2058 bijective adjacency-preserving permutations), `|D7 wr S3| = 16464 = 14^3*6` (index 8;
     BFS exactly 16464); vertex orbits `1`; **ordered-pair** orbits `84` (`C7 wr S3` incl.
     diagonal, 9 edge orbits) / `20` (`D7 wr S3` incl. diagonal, 3 edge orbits);
     Fourier character orbits `84 -> 20`; ordered-tuple orbits (all / distinct):
     `k=3: 20825 / 20575` (`C7 wr S3`), `2925 / 2867` (`D7 wr S3`);
     `k=4: 6784540 / 6660508` and `862924 / 845588`;
     `k=5: 2309764401 / 2242643700` and `289442201 / 280914360` (direct k=3 enumeration
     matches Burnside/Mobius);
     `B3` stabilizer Wedderburn blocks `M+ = [17,4,9,1,18,8,27,17,22,12]`,
     `M- = [20,4,10,1,20,8,30,18,24,12]`; `theta_3` variables `17 + 406 = 423`
     (matches exp130 / Bucket-27). Four-point structure: `|H0| = 48`, `10` H0 blocks
     `[20,20,4,30,18,24,12,10,8,1]`, pair classes `20 = 1 zero + 3 adjacent + 16 free`,
     anchored independent 4-sets `4,060,876`, total independent 4-sets `348,220,117`,
     anchored 4-set H0-orbits `86,342`, and exact full `Gamma = D7 wr S3` orbits of independent
     4-subsets `= 22,248` (Burnside sum `366,291,072 / 16,464`).
   - Corrected strong-product orbit counts (w13; early Cartesian-adjacency draft retracted;
     strong product has degree 26, E=4459): `H=Z7^3 rtimes S3` (2058) orbits through k=4
     `all=[1,43,3508,279432]`, `independent=[1,38,2706,170842]`; `G=D7 wr S3` k2 all=19,
     indep=16; k3 all=544, indep=406 (423 = 1+16+406 vars); k4 not computed. Identity independent
     k-subsets: `343, 54194, 5242755, 348220117`. 4-point Lasserre-2 `M2`: `54538` rows
     `=1+343+54194`; translation blocks `chi=0` dim 160, 342 nonzero momenta dim 159
     (158 pair classes/momentum); 20 B3 character orbits; 173,588 H-orbits for `|S|<=4`.
     Full 4-point SDP not assembled/solved; no new numeric bound; benchmark
     `theta_3(C7^3)=35.127307801` (w05, no scalar cuts), Bucket-27's `35.127881` is `5.73e-4`
     looser. Pair-orbit convention: w09/w15 report ordered-pair orbits including the diagonal
     (20 = 1 zero + 3 adjacent + 16 free under G; 84 incl diagonal, 9 edge orbits under H);
     w13 reports unordered distinct-vertex subset orbits (43 under H, 19 under G) — consistent
     after removing the diagonal.

3. **Polynomial / tensor-rank methods on `C7^3` — KILLED / weak-only.**
   - Diagonal-slice Haemers floor: every fitting tensor has flattening/diagonal-slice rank
     `>= H_f(C7^3) = (7/2)^3 = 42.875` (prior Thm W2-12 / Bucket 30), already `> theta^3`.
   - Closed-clique 3-tensor mode-1 flattening rank `7^d` (`=343` at `d=3`) over
     `F2,F3,F7`; diagonal-slice ranks at `d=3`: `F2=343, F3=216, F7=343`.
     `D7 wr S3`-invariant fitting-matrix ansatz `M = I + c1 A1 + c2 A2 + c3 A3` exhaustive minima
     `F2=271`, `F3=216`, `F7=125` (at `(3,2,6)`); all `>> 42.875`.
   - CLP translate-matrix exact-rank method: `d=1` exhaustive `F7` min rank `5`;
     `d=2` symmetric exhaustive min `25`; `d=3` factorized `f=h^tensor3` rank `125`;
     theorem `p != 7`: every valid `f` has rank `>= (7-2)^3 = 125`; `F7`-valued matrix over
     `F2,3,5,11` rank `295`, over `F13` `282`; `k=2` locked `>= 42.875`.
     Ordering: `alpha=33 < 34.609029 (baseline^3) < 36.517283 (theta^3) < 42.875 < 125`.
   - Group tensors `f(x+y+z)`: in splitting characteristics (`p=29,43`) tensor rank = slice rank =
     partition rank = Fourier support = exact flattening rank; box-indicator `d=3` ranks
     `{2:343, 3:216, 5:343, 7:343, 11:343, 29:343, 43:343}`. **New no-go (w20):** no nonzero
     group tensor `f(x+y+z)` is weakly fitting for `C7^d` over any field, any `d>=1`
     (the triple `(u-2e_i, u, u+2e_i)` is pairwise non-adjacent and sums to `3u`, forcing a
     forbidden nonzero entry); machine-checked `7/98/1029` triples, 0 violations.
   - Strassen support functional `zeta^theta`, Derksen G-stable rank, CVZ etc.: clique tensor
     `F_id=4.871223`, `zeta=7.0`; `E12+` tensor `F_id=3.439265`; clique-cover `F_id=3.396046`,
     `F_dft=3.552266`; group tensor `Z7^3` has `Q=Qtilde=343` exactly; `T_slice` not fitting.
     All fitting tensors are floored at `42.875`.

## 2. Calibration quartet & audit (w21, w23)

- `C5`: `theta = sqrt(5)`; `H_f(C5; F_p) = 5/2` witnessed by `d=2` rank-5 block-circulant
  matrices over `p=2,3,5,7,11`.
- `W32.3` complement-sacrifice window: `theta(C7)*theta(C7bar) = 7` exactly;
  `theta(C7bar)=2.109916264174742`; window `(2.109916264..., sqrt5]`; at certified lower
  `7/lower = 2.1480030866`.
- `G27` positive control: `SRG(27,10,1,5)` verified; `rank_Q(I-A)=7` (also 7 over
  `F2,3,5,7,11`); `theta=9`, `alpha=6` => `Theta <= 7 < 9 = theta`.
- `K2/null/random`: `theta(K2)=1`, `theta(Kbar_m)=m`; exact `alpha <= SDP theta` on 5 seeded
  random graphs; negative control `alpha` caught.
- Harness self-tests PASS; every tested mechanism fails to produce `< theta(C7)`.
- Independent audit (w23): anchors pass to 60 digits; `alpha(C7^2)=10` independently via HiGHS
  MILP (gap 0, 0.6 s) + exact 10-point witness; `alpha(C7^3)=33` from prior benchmark_kit exact
  witness (not re-proved here); `theta'(C7^3)` recomputed `36.517283269184155` vs `theta` LP
  `36.51728326918404`; w01's `F2` 14x14 rank-7 witness and w03's `F5` certificate independently
  re-verified; zero `__pycache__`/binaries; honest labels throughout.

## 3. Corrections / errata (recorded, not hidden)

1. **Group order:** `Aut(C7^3) = D7 wr S3` has order `14^3*6 = 16464`; the brief's
   "D7 wr S3 (order 2058)" is actually `C7 wr S3 = 7^3*6 = 2058` (index 8; reflections omitted).
   Lead fixed `COMMON_BRIEF.md` and the shared task-38 description; orbit quotients use the
   correct groups.
2. **`theta(C7)^3` value:** exact is `36.51728326918374` (w21 30-digit:
   `36.5172832691837252472295105697`), **not** `36.517666` (diff `+3.827e-4`); prompt shorthand
   `36.517` is fine. Several assignment/worker texts quote the wrong `36.517666`; this report uses
   the exact value. Minimal polynomial `x^3+7x^2-49x+49`.
3. **Bucket-27 `theta_3(C7^3)` erratum (w23/w21/w12):** the printed `35.127881` appears only in
   `MASTER_OBSTRUCTION_MAP_2026-12-20.md`; primary Stage-32 receipts give `35.12751009 (L0+G)`,
   `35.12750861 (L0+G+BF)`, `35.12730932 (L0+L0bar+BF)`; w21 CLARABEL rerun
   `35.127306891554696`; w12 rerun interval `[35.12750681, 35.12730684]`; w05/w13 reproduced
   `35.127307801` (no scalar cuts) and `35.127321012` (with scalar); w09 independent fresh
   H0-reduced 423-var/20-block CLARABEL SDP gives **35.127307801636675** (optimal, gap 1.96e-9,
   min dual eig +8.80e-10, min primal eig -1.40e-9; matches prior `r2_p3_w05` 35.1273078015 to
   6.4e-10). True value `~35.1273`,
   Delta `5.74e-4`; qualitative `33 < ~35.1273 < 36.517283` unchanged.
4. **`exp168-173` provenance:** **absent from this checkout**; only cited in `COMMON_BRIEF.md`
   L117/L127 and `TARGETS.md` L55. Archive snapshot (7,318 files / 140,719 chunks) has 0 hits
   for `exp168..exp173`; prior experiment ledger stops at `exp133` (`exp143/144` also absent,
   as prior campaign found). No mechanism is closed on exp168-173 in this pod.
5. **w11 Lasserre `d=1` erratum:** earlier `1.0` was a Hermitian off-diagonal double-count bug;
   fixed `d=1` value `3.000000016` matches `alpha(C7)=3`; documented in
   `agents/qd-p4-w11/outputs/erratum_d1.md`.
6. **w15 self-correction:** earlier `n4_Gamma=21` (coordinate-decoding bug) and `n3=86342`
   (mislabelled anchored 4-set H0-orbit count) are invalid; exact final values:
   `Gamma`-orbits of independent 4-subsets `= 22,248`; anchored 4-set H0-orbits `= 86,342`.
   `w11/w12`'s `k4=22248` orbit-variable count matches this exact value.
7. **w13 self-correction:** an early draft used Cartesian-product adjacency (6 neighbours);
   retracted/overwritten after mismatch with the calibrated `406` independent 3-subset orbits.
   All reported w13 numbers use the strong product (`v-u in {-1,0,1}^3\{0}`, degree 26, E=4459);
   see `agents/qd-p4-w13/submission.json` `correction_notice`. Also w05/w13 report the
   reproduced 3-point value `35.127307801` (`+5.73e-4` below Bucket-27's printed 35.127881).
8. **`theta'` multiplicativity note (w14):** `theta` is multiplicative for strong product;
   `theta'` is supermultiplicative but not submultiplicative in general (Sason 2025
   arXiv:2505.07778, 32-vertex Gilbert graph). Any generic finite-d `theta'` gap would not
   iterate; moot on `C7^d` since `theta'(C7^d)=theta(C7)^d` through all checked `d`.

## 4. What remains genuinely open (not solved here)

- `w22` screening ledger identifies only three open residual shapes (no concrete candidate):
  (1) a new non-complement-symmetric asymptotic-spectrum point inside the W32.3 window;
  (2) a growing-degree (`deg = c n`) non-univariate SOS/Boolean inequality with all-`n` rate;
  (3) genuinely sub-partition-rank `Q~ < pr~` on non-tight/non-fitting tensors
  (`W1-TENSOR-03` is a conjecture; "asymmetric subrank" has 0 archive hits).
- Full Lasserre-2 (theta and theta') `C7^3` SDP is built but not certified; prior Stage-41
  `Las_2^+` sandwich is quoted only. Any `d=3` value is finite-d; an asymptotic gain would
  require level `k(d)` growing with `d`.
- `alpha(C7^3)=33` used from prior Lean-certified witness; not re-proved by a fresh upper bound.
- `theta_3(C7^3)` not independently re-solved by w23; relies on Stage-32 receipts + w12/w21 reruns.

## 5. Member ledger (24/24 complete)

| Agent | Assignment (short) | Verdict | Key evidence |
|---|---|---|---|
| qd-pod4 | lead: theta/theta' C7^d LP + synthesis | theta'=theta=theta^3, no gap; pod report | `agents/qd-pod4/` |
| qd-p4-w01 | Fractional Haemers F2, k>=3 | KILL/closed | 256-var submodular LP duel `-2t<=-7`; F2 ranks `[4,7,11,14]`; `(7/2)^k` |
| qd-p4-w02 | Fractional Haemers F3, k>=3 | KILL/closed | rank-r reps; floors 43,151; exact Q(rho) |
| qd-p4-w03 | Fractional Haemers F5, k>=3 | KILL/closed | explicit `M=B B^T`, `B^T B=2I` mod 5; variants screened |
| qd-p4-w04 | Fractional Haemers F7, k>=3 | KILL/closed | exhaustive symmetric d1 (823543, min 4); char-7 nilpotent |
| qd-p4-w05 | Fractional Haemers F11 + cross-prime | KILL/closed | F11 cert; per-p fitting families differ; H_f pinned |
| qd-p4-w06 | Quantum functionals on C7 | KILL | CVZ graph tensor 4; fitting tensors `>=3.396`; Vrana max=theta |
| qd-p4-w07 | Quantum functionals on C7^2 | KILL | clique tensor rank 49; F_theta `>=23.7288`; Sinkhorn 49 |
| qd-p4-w08 | Asymptotic-spectrum survey/gates | negative diagnostic | 43-entry ledger; axiom LP min 3.25884075; no new point |
| qd-p4-w09 | C7^3 symmetry quotient | exact symmetry tables | orders 2058/16464; orbits 84/20; blocks; theta_3 423 vars |
| qd-p4-w10 | Schrijver theta'(C7^3) SDP | KILLED level 1 | exact Q(rho) primal+dual; `36.517283269184`; no gap |
| qd-p4-w11 | Lasserre level-2 theta C7^3 | partial/negative | model built 22671 vars/20 blocks, unsolved; d1=3.000000016 |
| qd-p4-w12 | Lasserre/Schrijver theta' higher | partial/negative | level1 exact; Las_2^+ C7^2 re-run; prior C7^3 sandwich quoted |
| qd-p4-w13 | level>=3 / 4-point feasibility | structural/obstruction | Burnside counts; orbital reduction; no numeric Delta_4 |
| qd-p4-w14 | independent verification | computer-assisted exact | K=Q(2cos 2pi/7) primal+dual; interval [36.5172158,36.5173276] |
| qd-p4-w15 | 4-point Terwilliger extension | structural/obstruction | H0 blocks 10; pair classes 20; Gamma orbits 22248; no Delta_4 |
| qd-p4-w16 | Asymmetric subrank/slice lifts | KILL | tensor ranks 7^d; exhaustive invariant ansatz minima 271/216/125 |
| qd-p4-w17 | Polynomial method C7^3 | KILLED/no-go | exact ranks 5/25/125; p!=7 theorem rank>=125 |
| qd-p4-w18 | Tensor flattenings/Koszul | KILL | ranks 7; Koszul LBs 7..12; 343-vertex ranks 343; floors |
| qd-p4-w19 | Strassen support functional | KILL/screened | zeta values; group tensor Q=343; floor 42.875 |
| qd-p4-w20 | Tensor/partition rank group tensors | KILL + new no-go | ranks; no weakly fitting `f(x+y+z)` for C7^d any field |
| qd-p4-w21 | Calibration & validity gates | gate not cleared | quartet PASS; anchors exact; theta_3 erratum |
| qd-p4-w22 | Prior-art screening ledger | complete | 15 mechanisms, 37 bucket labels; exp168-173 absent |
| qd-p4-w23 | Independent pod audit | audit complete | anchors 60 digits; alpha(C7^2)=10 MILP; witnesses re-verified |

## 6. Files

- `ROSTER.json` — headcount 24.
- `POD_REPORT.json` / `POD_REPORT.md` — this report.
- `build_pod_report.py` — report generator.
- `agents/<agent>/` — per-member `submission.json`, `README.md`, scripts, outputs.
