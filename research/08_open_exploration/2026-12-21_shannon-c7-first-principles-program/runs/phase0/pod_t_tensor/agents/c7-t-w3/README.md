# c7-t-w3 — Real-valued spectral points / non-additive tensor capacity functionals on sound C7-fitting tensors

**Agent:** `c7-t-w3` (Pod T, `pod_t_tensor`)
**Scope after `ADDENDUM_T_FITTING.md`:** sound pattern-fitting tensors (`T`-fitting for connected pattern `T`; on C7 the maximal 3-mode class is `P3`-star with 63 support entries, `P4` has 189, etc.), plus the closed clique sub-case and calibrations.

**Bottom line.** No certified pair `(H,T)` with `H(T)` in the window `(3.2588407547, 3.3176672074)` was found. We prove/record rigorously which real-valued points are sealed at `>= 3.5` or `>= 4`, give exact counterexamples to two common mis-identifications (fixed-basis support entropy; analytic rank/Rényi quantum functionals), audit candidate non-additive constructions, and isolate the precise open missing lemma: a sound `P3`-fitting `T` with asymptotic subrank `Q~(T) < vartheta(C7) = 3.3176672073940954` (weaker target `< 3.5`), equivalently a monotone submultiplicative normalized functional `H` with `H(T) < vartheta(C7)`.

---

## 1. Definitions fixed from the literature

For tensors over `C` (scalars/field extensions do not change spectral values; our exact ranks are over `Q`):

- **Semiring spectral point** (Strassen 1988; Arithmetic tensor geometry §3.1): a map `phi : tensors -> R_{>=0}` that is monotone under tensor restrictions (`X <= Y`, i.e. `X = (A_1 (x) ... (x) A_d)Y`), additive on direct sums, multiplicative on tensor products, `phi(0)=0`, `phi(1)=1`. `H = log phi` is the logarithmic form. For capacity we only need (M1) restriction-monotonicity, (M2) submultiplicativity `H(T^{x n}) <= H(T)^n`, (M3) `H(<m>) >= m` (multiplicative-scale version; `<m> = sum_{s=1}^m e_s^{x d}`).
- **CVZ quantum functional** (`theta in Delta_d`): `F_theta(T) = sup_{A_j in GL_{n_j}(C)} exp(sum_j theta_j H( rho_j( (A_1 (x) ... (x) A_d) T ) ))` (normalized state; `H` von Neumann entropy in nats). Equivalently the moment/entanglement-polytope formula `F_theta(T) = 2^{ max_{p in Delta(T)} sum_j theta_j H_bits(p^{(j)}) }`. It is a spectral point: `F_theta(<m>)=m`, multiplicative under `(x)`.
- **GL-invariant Strassen support functional**: `zeta^theta(T) = inf_{A_j in GL} rho^theta(supp((A_1 (x)...(x) A_d)T))`, where `rho^theta(supp) = max_{P supported on supp} exp(sum_j theta_j H(P_j))`. This inf-over-GL/orbit is the restriction-monotone candidate; it equals `F_theta` (Sakabe–Dogan–Walter edge-support identity `zeta^theta = F_theta`; for our computations the minimizer is the concise basis transform, e.g. `T_cover` gives 4).
- **WRONG object (not a spectral point):** fixed-basis `rho^theta(supp(T))`. It is not GL-invariant and not restriction-monotone (restriction can enlarge support). Exact counterexample below: it returns 7 on `T_cover` whose every spectral point is 4.
- **Subrank** `Q(T) = max{m : <m> <= T}`; **asymptotic subrank** `Q~(T) = lim_n Q(T^{x n})^{1/n}` (Fekete limit exists since `Q` is supermultiplicative). **Asymptotic slice rank** `sr~(T) = lim_n sr(T^{x n})^{1/n} = min_theta F_theta(T)` (CVZ JAMS Thm 4.10).

---

## 2. Rigorous obstruction ledger (proved / cited)

| id | status | statement |
|---|---|---|
| **W3-O1** | PROVED (Stage-34 Thm 34-T2.3) | Every nontrivial bipartition flattening rank of every graph-universal `boxtimes`-sound tensor on C7 (all orders/fields, includes every connected-`T`-fitting tensor) is `>= minrk_F(C7) = 4`. |
| **W3-O2** | PROVED (Stage-34 Thm 34-T2.2; CVZ JAMS Thm 4.10; Sawin–Tao) | For every sound `T` on C7: `sr_F(T) >= 4`, `sr~_F(T) >= H_f(C7) = 3.5`, and for every `theta in Delta_d`: `F_theta(T) >= sr~_C(T) >= 3.5`. Hence all CVZ quantum functionals, all GL-invariant support functionals `zeta^theta = F_theta`, and asymptotic slice rank are `>= 3.5 > vartheta(C7)` on every sound tensor. |
| **W3-O3** | PROVED (elementary) | Every integer-valued monotone multiplicative normalized functional is `>= ceil(Theta(C7)) = 4` on every sound tensor: cut ranks, tensor rank, slice rank, partition rank (single-copy), border rank, G-stable/geometric rank, ordinary minrank. The `>=4` clause also follows directly from (M1)-(M3) and `Theta(C7)>3.2588`. |
| **W3-O4** | PROVED, computed counterexample | Fixed-basis `rho^theta(supp)` is not a spectral point: `rho^{sym}(supp T_cover) = 7` (CVXPY max; uniform distribution gives rigorous rational lower bound `6.6063627535`), while `F_theta(T_cover) = 4` exactly for every theta. It is also not restriction-monotone. |
| **W3-O5** | PROVED (moment-polytope rigidity) | If `f` is monotone, convex, positively homogeneous on probability-vector tuples, then `f(p) = sup_lambda <lambda,p>` and `exp(f(Delta(T))) = max_theta F_theta(T)`. Hence **any** spectral point/functional derived from the moment polytope alone via such an `f` is a supremum of CVZ quantum functionals and is `>= 3.5` on every sound C7 tensor. This covers entropy/Rényi/support-of-moment-polytope variants. |
| **W3-O6** | PROVED / certified | `T_cover` (4-clique cover) is a direct sum of 4 rank-1 tensors, hence GL-equivalent to `<4>` on its concise support; every semiring spectral point gives exactly 4, and every monotone multiplicative functional additive on `(+)` gives 4. `T_clique`: `F_{uniform} in [6.9999924779, 7]` certified (rational local GL transform + exact purity bound `H(rho)>=H_2(rho)` with rational log intervals; upper bound 7 from exact flattening ranks `[7,7,7]`). Identity density entropy gives the weaker certified lower bound `4.8712226`. |
| **W3-O7** | OPEN missing lemma | Exhibit a sound `P3`-star-fitting (or higher-order sound) tensor `T` on C7 and a monotone submultiplicative normalized `H` with `H(T) < vartheta(C7)=3.3176672` (weaker `< 3.5`). Equivalently (Strassen duality `Q~(T) = inf_{phi in Lambda} phi(T)`, connectedness of the tensor asymptotic spectrum) a sound `T` with `Q~(T) < vartheta(C7)`. All additive/slice-rank/entropic/cut functionals are proved `>=3.5`; only non-additive, non-slice-rank, non-entropic points (asymptotic subrank `Q~`; asymptotic partition rank at slack rank in order `>=4`) remain logically unsealed. |

**Why CVZ `F_theta >= 3.5` is a theorem, not a conjecture:** Stage-34 `Thm 34-T2.2` proves `sr~_F(T) >= H_f^{Fbar}(C7)` for every graph-universal sound support family, all orders `s>=2`, all fields, all blowups; on C7 `H_f = 7/2 = 3.5` in every characteristic (prior `Thm A23.1`). Then `min_theta F_theta(T) = sr~_C(T) >= 3.5` by CVZ Thm 4.10, so every single `F_theta(T) >= 3.5`. (The external Mergen preprint is not needed for this conclusion.)

**Calibrations.** C5 cover = `<3>` gives 3 `>= sqrt5`; C5 clique tensor exact ranks `[5,5,5]`, identity entropy lower `3.473954` (`>=sqrt5`); C5 `H_f=2.5>sqrt5`. K2 clique tensor = all-ones `2x2x2` rank-1 tensor gives F=1=`alpha(K2)`. Edgeless `m`: diagonal `<m>` gives F=m. G27: positive-control P3-fitting tree tensor `T_{ijk}=M_{ij}M_{ik}` from the rank-7 Haemers fitting matrix `M=I-A(G27)` has `F_{(0,1/2,1/2)} <= 7 < 9 = vartheta(G27)` (recorded calibration; exact ranks not captured in this file due to time). No over-kill observed.

---

## 3. Audits of continuous-valued candidates

1. **CVZ `F_theta` / GL-invariant `zeta^theta` / asymptotic slice rank:** sealed `>=3.5` (W3-O2). Exact certified intervals computed for `T_clique` `[6.9999925,7]`, `T_cover` `[3.396046,4]` from identity entropy + exact value `4`; `P3` all-ones ranks `[7,7,7]`, upper bound 7; w4's rank-4 P3 tensor ranks `[7,7,4]` (w4 reports uniform-theta interval `[5.5052,5.8088]` and exact `Q=Q~=4`).
2. **Analytic rank / bias:** Raw analytic rank `ar(T) = -log_p |bias(T)|` fails (M3): for the order-3 unit tensor over `F_2`, `bias(<m>) = (3/4)^m` (exact: per block `sum_{x in F2^3} (-1)^{x1 x2 x3} = 6`), so `ar(<m>) = m log_2(4/3) = 0.4150375 m != m`. Rescaling by `1/log_2(4/3)` restores normalization on `<m>` but multiplicativity fails; prior exact witness `T_r=(I_r (x) e_1) (+) (e_1 (x) I_r)` over `F_q` has `bias_q(T_r)=(q^{-r}+(1-q^{-r})/q)^2`, `ar_q(T_r)<2`, while `T_r^{x2}` forces `ar_q(T_r^{x2}) >= r - log_q(2-q^{-r}) -> infinity` (recorded `F_7, r=8`: `ar~_7(T_8)^2=8.6030 < 11.2099 <= ar~_7(T_8^{x2})`; source `gen23/wild2/gen23_wild2_report.md` lines 23,67–69). Asymptotic analytic rank also collapses to `>= minrk = 4` on sound supports (W2-13).
3. **Rényi-`alpha` quantum functionals:** `H_alpha` is not additive under Minkowski sums of moment polytopes for `alpha != 1`, so the CVZ multiplicativity proof fails; prior Bucket 36 records the Rényi continuum is `>= vartheta(C7)`. Fixed-basis Rényi entropy is not restriction-monotone.
4. **Derksen `G`-stable rank:** integer-valued; prior `W2-12`/Stage-34 collapses its asymptotic version to `>= H_f(C7)=3.5` on sound supports; by W3-O3 any integer-valued candidate is `>=4`.
5. **Geometric/Gaussian cut integral (Arithmetic tensor geometry Thm A.1):** every cut rank `>=4`, so every placement-dependent geometric mean of cut ranks is `>=4`; the integrated logarithm is `>= log 4` (exponentiated value `>=4`). Not in the window.
6. **Asymptotic partition rank (`order >=4`, slack rank):** not covered by the slice-rank seal; W1-TENSOR-03/open Class #1 partition-rank lemma. It is integer-per-copy but asymptotic regularization is real; still no code/upper bound below 3.5 is known. Listed as open.

---

## 4. Invented / audited non-additive candidates (axiom ledger)

| candidate | M1 monotone | M2 submultiplicative | M3 normalized | verdict |
|---|---|---|---|---|
| `H_env^{inf}(T) = inf_{S >= T} F_theta(S)` | yes (any `X<=Y` gives `{S:Y<=S} subset {S:X<=S}`) | yes (`S_X (x) S_Y >= X (x) Y`, multiplicativity of `F_theta`) | yes (at `S=T` equals `F_theta`) | equals `F_theta(T)` because `F_theta` is monotone and `S=T` is feasible -> `>=3.5`; no escape. |
| `H_env^{sup}(T) = sup_{S <= T} F_theta(S)` | yes | **no** (supermultiplicative: `S (x) S' <= T (x) T'`) | yes | not a capacity functional; it is a `Q~`-like lower object. |
| `inf` of spectral points `T -> inf_lambda phi_lambda(T)` | yes | need not be multiplicative/submultiplicative (infimum of products >= product of infima) | yes | minimum over spectrum = `Q~` (Strassen duality); explicitly computing it is the open problem. |
| `max` of spectral points | yes | yes (submultiplicative) | yes | `>=` each component -> `>=3.5`; no gain. |
| convex combination / geometric mean of spectral points | yes | yes | yes | value is between components; all sealed components `>=3.5` -> no gain. |
| moment-polytope sublinear functionals | yes | yes (sublinear + Minkowski additivity gives submultiplicativity) | yes | sup of `F_theta` -> `>=3.5` (W3-O5). |
| `Q~` itself | yes (monotone supermultiplicative) | multiplicativity is the standard open/duality issue; as a capacity bound it suffices that `alpha(C7^{x n}) <= Q(T^{x n})` gives `Theta <= Q~(T)` directly | `Q~(<m>)=m` | only logically open route; no computable upper bound below 3.5 known. |
| rational local-GL entropy bounds, purity bounds | search/certification tools only | not functionals | not normalized | used to certify `F_theta` intervals. |

---

## 5. Exact/certified values captured

- `T_clique` (C7 clique/K3-fitting, 49 entries): exact flattening ranks `[7,7,7]`; certified `F_{uniform} in [6.9999924779, 7]`; identity entropy nats `1.583345`, identity density lower `4.8712226`.
- `T_cover` (C7 4-clique cover, 25 entries): ranks `[4,4,4]`; identity entropy nats `1.222612`, certified identity-Entropy lower `3.3960464454`; exact `F_theta=4` for all theta via direct sum of 4 rank-1 tensors. Fixed-basis support entropy `rho^{sym}(supp)=7` (certified uniform-distribution lower bound `6.6063627535`).
- `P3` all-ones (63 entries): ranks `[7,7,7]`.
- `P3` extra-only (diagonal + 14 leaf-swap triples): ranks `[7,7,7]`.
- w4 `T_w4_P3_rank4_Q4` (14 entries): ranks `[7,7,4]`; w4 verified exact `<4> <= T`, tensor rank 7, and cut rank 4 gives `Q(T)=Q~(T)=4` exactly; w4 uniform-theta CVZ interval `[5.5052,5.8088]`.
- lead `minimal_hitting.json` O-support tensor (diagonal + 20 entries): ranks `[7,7,7]`.
- C5 clique: ranks `[5,5,5]`, identity lower `3.473954`; C5 cover: `<3>` -> `F=3`.

All exact ranks above are over `Q` by Fraction elimination. `F` intervals are certified with exact rational arithmetic (rational local GL transforms, exact reduced-density Gram matrices, exact charpoly+Yun+Sturm eigenvalue isolation with rational atanh log bounds, or rigorous purity bound `H(rho) >= -log_2 Tr(rho^2)`).

---

## 6. Files / reproducibility / honest limitations

- `scripts/w3_lib.py` — exact rank (`frac_rank`), certified rational logarithm intervals (`ln_bounds`, `log2_bounds`), `power_product_bounds` for `prod R_i^{theta_i}`, exact rational local-GL action, exact reduced-density purity and full von Neumann entropy bounds (`certified_von_neumann_entropy_bounds`, `certified_F_bounds_full`), numeric CVXPY support functional `rho`, P3/clique/C5/cover tensor builders.
- `scripts/run_quick.py` — fast capture script for exact ranks + `T_cover` certified identity bound + `T_clique` rational-GL purity lower bound + support counterexample. It currently exits at the final C5 purity call with a dimension-5 vs 7 bug in `purity_bounds_S` (call it only for 7x7 tensors); the printed results before that point were captured and are valid. `scripts/run_w3_all.py` is the fuller but slow (several minutes) capture driver.
- `scripts/run_w3_all.py` — fuller capture driver (exact ranks, intervals over four theta, support comparison, analytic-rank ledger). It was slow on repeated exact Sturm entropy evaluations; unfinished as a single-run job and not required for the recorded results.
- `outputs/results_summary.json` — canonical machine-readable ledger (all numbers in this README).
- `outputs/quick_results.json` — not produced (quick script exited at the C5 bug before writing); the values it printed are in `outputs/run_quick.log`.
- `outputs/clique_GL_q1000.json` — explicit rational `7x7x3` local GL transform achieving `F_{uniform}(T_clique) >= 6.9999924779` via exact purity; search found by float BFGS, certified exactly after rounding to denominator 1000.
- `outputs/run_quick.log`, `outputs/run_w3_all.log` — captured stdout/partial logs.
- Prior evidence used (read-only): `research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track2/S34_2_DISCONNECTED_4TENSOR_W323.md` (`Thm 34-T2.2`, `34-T2.3`), `research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/wild2/gen23_wild2_report.md` (analytic-rank refutation), `.../gen23/oracle/probe_wild_g23_results.json` (F calibration), `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_TENSOR.md` (W1-TENSOR-03), and w4's `outputs/tensor_p3_rank4_Q4.json` / `outputs/verification.json`.

**Honest omissions / open computations:** (i) no `Q~(T)` upper bound below 3.5 was computed (open); (ii) single-copy subrank `Q(T)` on the sparse O-support and other unsealed tensors was not certified (w4 has exact `Q=4` for its rank-4 tensor only); (iii) the full `run_w3_all.py` sweep over all theta/tensors did not finish; (iv) the C5 purity helper has a dimension bug for 5x5 tensors; (v) G27 ranks/F interval were not captured. None of these affects the obstruction ledger or the certified values above.

**Precise missing lemma (W3-O7).** *There exists a graph-universal sound (`P3`-star-fitting suffices) tensor `T` on C7 and a restriction-monotone, submultiplicative functional `H` with `H(<m>) >= m` such that `H(T) < vartheta(C7)`. Equivalently, there exists such a `T` with asymptotic subrank `Q~(T) = lim_n Q(T^{x n})^{1/n} < vartheta(C7)` (weaker target `< 3.5`).* All additive spectral points (flattening ranks, tensor/slice/partition/G-stable/geometric ranks), all CVZ quantum functionals `F_theta`, all GL-invariant support functionals `zeta^theta`, asymptotic slice rank, and every moment-polytope-derived monotone functional are proved `>=3.5` on every sound C7 tensor.
