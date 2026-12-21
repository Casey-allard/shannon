# Prior art for p1b-w3 (algebraic geometry / auxiliary polynomials, Buckets 6 & 11)

Agent: `p1b-w3` · subteam `algebraic_geometry` · pod `pod1_transplant`
Repository root: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon`

Search protocol: both (i) targeted `grep` over prior-art directories under `research/`
(never reading another pod's outputs; the tournament directory was excluded), and
(ii) the remote FTS5 archive via
`ssh -o BatchMode=yes wick 'cd /home/callard/shannon && python3 -B scripts/archive_search.py "<query>" --limit 6 --compact'`.
Raw remote output is saved in `prior_art_remote_raw.txt` (19 queries).

## 1. Exact remote queries run (19) and hit summaries

| # | Query (exact) | Representative hits (path:line) | One-line relevance |
|---|---|---|---|
| 1 | `auxiliary polynomial` | `research/06_socratic_steps/socratic_step22_grand_blackboard/EXTERNAL_FRONTIER_AUDIT.md:79-84`; `research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/01_YINAN_LI_OP_AND_SPECTRUM_INTERPOLATION.md:288-295`; `docs/notes/research_breakthroughs` (RESEARCH_BREAKTHROUGHS.md:100-114) | Stepanov–Bombieri multiplicity was already catalogued as external frontier (I2) and collapsed to tensor rank floors; no C7 win. |
| 2 | `polynomial method` | `research/07_mechanism_campaigns/c7_discovery_lab/SLICE_RANK_PROBE_2026-12-17.md:1-24`; `research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/00_HISTORY_CHECK_STAGE36.md:98-99`; `research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/00_ADVERSARIAL_DIRECTION_AUDIT.md:162-170` | Direct C7 polynomial probe: degree bound loose; growing-degree char-0 / Q(cos π/7) polynomial method audited as Θ(n), no win. |
| 3 | `Combinatorial Nullstellensatz` | `research/02_discovery_stages/stage19/STAGE19_RESET_BRIEF.md:50-55`; `research/05_exact_theta_stages/stage38_full_frontier_attack/phase0_blackboard/00_HISTORY_CHECK_STAGE38.md:87-95`; `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_LOGIC.md:66-123` | Boolean Nullstellensatz degree barrier (restriction lemma) and Alon–Tarsi CN lane already recorded. |
| 4 | `Alon Furedi` | `research/01_spectral_and_upper_atlas/c7_new_math/cycle25/algebra/cycle25_algebra.md:92-113`; `research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/fourier/gen11_phase_d.md:19-29`; `research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/fourier/gen14_phase_d.md:35-36` | **Core closure:** Thm A25.1b Alon–Füredi D≥4n on {0,2,3,4,5}^n; Thm G33(a)' fixed-s multiplicity-CLP barrier ≥6.1562; G41 active-count floor. |
| 5 | `Croot Lev Pach` | `research/07_mechanism_campaigns/c7_discovery_lab/SLICE_RANK_PROBE_2026-12-17.md:5-13`; `research/01_spectral_and_upper_atlas/c7_new_math/cycle1/algebra/cycle1_algebra.md` (croot/LEV hits); `research/01_spectral_and_upper_atlas/c7_new_math/cycle28/sift/cycle28_sift.md:39-44` | Ternary linear-relation CLP tensor dies at n=2; CLP over F_7 sits at 6.156205 > ϑ. |
| 6 | `slice rank` | `research/07_mechanism_campaigns/c7_discovery_lab/SLICE_RANK_PROBE_2026-12-17.md:14-24`; `research/01_spectral_and_upper_atlas/c7_new_math/cycle7/algebra/cycle7_algebra.md:59-60`; `ShannonC7/HigherOrderPartitionRank.lean:726-735` | Naive polynomial dimension bound gives 36 (n=2) /120 (n=3) — **our exact check falsifies its d=7 claim** (true first feasible total degree is 8/4d, Alon–Füredi); Lean partition-rank floor 4. |
| 7 | `partition rank` | `research/01_spectral_and_upper_atlas/upper_attack_v6/gen2/spectrum/gen2_proposal.md:29-30`; `research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md:51-54`; `research/06_socratic_steps/socratic_step23_convocation/algebraic_geometer/README.md:77-84` | Partition rank / border partition rank closed at H_f(C7)=3.5; K-09 no-go. |
| 8 | `polynomial partitioning` | `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_OPALG.md:20-30`; `research/05_exact_theta_stages/stage29_grand_discovery/00_GRAND_HISTORY_POSTMORTEM.md:139-146` | No polynomial-partitioning mechanism for C7; finite-field / non-linearizable AG listed as white space with no construction. |
| 9 | `Chevalley Warning` | `research/05_exact_theta_stages/stage29_grand_discovery/STAGE29_GRAND_DISCOVERY_REPORT.md:70,114`; `research/05_exact_theta_stages/stage34_k2_hoc_spectral/00_HISTORY_CHECK_STAGE34.md:18,68-78`; `research/04_specialized_attacks/linear_code_gateway/linear_ub/REPORT_LINEAR_UB.md:60-76` | Galois CW degree D_min^sym(n)=3⌊2n/3⌋ caps at 7^{2/3}=3.6593>ϑ; Lean `LinearPrimeCayley.lean:37-44` proves exact linear rate 1/3; polynomial degree D_min(d)=6⌊2d/3⌋. |
| 10 | `zero sum` | `research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/fourier/gen3_phase_d.md:81-85`; `research/05_exact_theta_stages/stage26_theta_c7/primal/cycle3_wrappers/WINDING.md:1-6`; `research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_b_mg_sheaf/S29_B_MG_ANTIPODAL_SHEAF.md:1-8` | Zero-sum simplex duals / Mersenne–Galois sumsets; no exponential zero-sum bound below 3.3177. |
| 11 | `Stepanov method` | `research/06_socratic_steps/socratic_step22_grand_blackboard/EXTERNAL_FRONTIER_AUDIT.md:79-84`; `research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/extremal_additive/README.md:1-6`; `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_NUM.md:41-58` | I2 Stepanov–Bombieri multiplicity + tensor rank increase: prior audit says it only recovers rank floors. |
| 12 | `multidegree polynomial vanishing grid` | `research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/fourier/gen11_phase_d.md:19-29`; `research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track1_softtile/S32_1_BLADE_ZONOTOPE_LPTILE.md:65-103` | Multidegree language appears in the Alon–Füredi multiplicity-CLP barrier and F_7 quotient Nullstellensatz; fixed-s already sealed. |
| 13 | `elta set` | `ShannonC7/SlicePotentialBarrier.lean:47-54`; `research/06_socratic_steps/socratic_step19_blackboard/track_p/TRACK_P_REPORT.md:88-91`; `ShannonC7/LinearPrimeCayley.lean:303-306` | No relevant `elta-set` mechanism; only independent-set definitions. |
| 14 | `delta-set` | `research/04_specialized_attacks/stage25_theta_c7/dual/CYCLE8_REPORT.md:64-85` | No relevant Δ-set mechanism (1 hit, matroid double-basis unrelated). |
| 15 | `vanishing ideal independent set` | `research/01_spectral_and_upper_atlas/c7_new_math/cycle1/algebra/cycle1_algebra.md:33-52`; `research/01_spectral_and_upper_atlas/c7_new_math/cycle25/algebra/cycle25_algebra.md:114-136`; `research/05_exact_theta_stages/stage29_grand_discovery/00_GRAND_HISTORY_POSTMORTEM.md:39-45` | Edge-vanishing ideal & F_7 polynomial indicator dichotomy (Thm A25.2): deg=6d unless 7 divides |I|; CLP lane listed closed. |
| 16 | `Hilbert function` | `research/06_socratic_steps/socratic_step23_convocation/algebraic_geometer/README.md:17-22,77-84`; `research/01_spectral_and_upper_atlas/c7_new_math/cycle20/sift/cycle20_sift.md:61-72`; `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:173-203` | Torus Hilbert functions and bidegree boxes computed; CLP/Alon–Tarsi/Hilbert lanes explicitly listed as closed; AG seat "examined and empty" ledger. |
| 17 | `Sawin Tao` | `research/01_spectral_and_upper_atlas/c7_new_math/cycle7/banach/cycle7_banach.md:9-10`; `cycle19/packing/cycle19_packing.md:11-12`; `cycle19/banach/cycle19_banach.md:10-11` | Sawin–Tao k-tensor functionals with closed-clique supports; Bucket 8 closure. |
| 18 | `Gamma_7` | `research/01_spectral_and_upper_atlas/c7_new_math/cycle25/algebra/cycle25_algebra.md:105-107`; `cycle28/sift/cycle28_sift.md:42`; `cycle19/packing/cycle19_packing.md:28` | Γ_7(2)=6.156205, Γ_7(10/3)=7.000000; 3-var D_min=10, 4-var D_min=14; all above ϑ. |
| 19 | `Delsarte polynomial` | `research/07_mechanism_campaigns/c7_discovery_lab/seats/field-algebraic-geometry.md:88-95`; `research/07_mechanism_campaigns/operation_c7_crash/phase0/math-historian/README.md:71-77`; `research/04_specialized_attacks/linear_code_gateway/linear_ub/REPORT_LINEAR_UB.md:120-123` | Delsarte LP = θ^n on C7 (Bucket 10): optimal X_th entrywise nonnegative; no small-degree Delsarte polynomial beats ϑ. |

## 2. Local grep queries and key hits (targeted, prior-art dirs only)

Tools used: `grep` on `research/01_spectral_and_upper_atlas`, `research/05_exact_theta_stages`,
`research/07_mechanism_campaigns`, `research/01_spectral_and_upper_atlas/c7_new_math`.

| Pattern | Notable local matches | Relevance |
|---|---|---|
| `Combinatorial Nullstellensatz\|Alon.Füredi\|Alon.Furedi\|Alon.Tarsi` | `cycle25/algebra/cycle25_algebra.md:18,92-113`; `upper_attack_v6/gen11/fourier/gen11_phase_d.md:19-29`; `gen12/fourier/gen12_proposal.md:17,42`; `gen14/fourier/gen14_phase_d.md:35-37`; `gen15/fourier/gen15_fourier_report.md:50`; `c7_frontier_v2/seminar2/algebra_complexity_pos1.md:18` | Alon–Füredi grid floor 4n; multiplicity-CLP barriers G33/G35; shortened AF active count G41; Stanley–Reisner/CN max reduced degree α(G) fails multiplicativity on C5. |
| `Croot\|Lev.Pach\|slice.rank\|partition rank\|Sawin.Tao` | `c7_discovery_lab/SLICE_RANK_PROBE_2026-12-17.md:5-24,31`; `operation_c7_crash/phase0/fresh-eyes-generalist/PHASE_A_DIVERGENCE.md:92-97`; `c7_grand_blackboard_2026_12_17/WAVE1/W1_TENSOR.md:47,271,327`; `c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:173-203` | CLP ternary tensor fails at n=2; partition rank sealed ≥H_f(C7)=3.5; CLP/Hilbert lanes closed. |
| `Chevalley\|Ax.Katz\|Stepanov\|Bombieri\|Olson` | `stage29_grand_discovery/STAGE29_GRAND_DISCOVERY_REPORT.md:70`; `stage29.../S29_B_MG_ANTIPODAL_SHEAF.md:100`; `stage34_k2_hoc_spectral/00_HISTORY_CHECK_STAGE34.md:18`; `stage38.../D8_THETA_LIN_SUBSET_SUM.md:140`; `stage30_exact_breakthrough/00_HISTORY_CHECK_STAGE30.md:95` | CW Galois degree 3⌊2n/3⌋ ⇒ 7^{2/3}=3.6593>ϑ; Lean linear CW rate 1/3; Weil/Bombieri cannot produce O(1) phase coherence. |
| `Hilbert function\|Hilbert series\|bidegree\|Reed.Muller\|multidegree\|auxiliary polynomial` | `cycle20/sift/cycle20_sift.md:61-72`; `cycle20/critic/critic_sift.md:25`; `cycle8/algebra/cycle8_algebra.md:86`; `cycle9/algebra/cycle9_algebra.md:43`; `cycle17/algebra/cycle17_algebra.md:54`; `c7_frontier_v2/stage6/exp6a1_minrk/algebra_stage6_report.md:36` | **Direct overlap with our exact theorem:** every d-dim circulant fitting C7^⊠d has rank ≥5^d, via multidegree (2,…,2) Schwartz–Zippel / principal-ideal dimension in F_7[u_1..u_d]/(u_j^7). Our translate-space Hilbert bound 5^d is the dual form of this known circulant-minrank floor. |

## 3. Read-in-full prior-art artefacts (key methods and their closures)

- `research/07_mechanism_campaigns/c7_discovery_lab/SLICE_RANK_PROBE_2026-12-17.md` — Section 2 claims
  a degree-≤6 nullspace is empty at n=2 and the first nullspace is at degree 7 (nullity 2), giving
  bound C(9,2)=36. **Our exact computation refutes the d=7 part:** the reduced monomial count at
  total degree ≤7 is 34, the 41×34 evaluation matrix has full column rank 34, and first feasibility
  is at D=8 (39 monomials; Alon–Füredi lower bound 4d=8). The probe's qualitative conclusion
  ("bound is loose") stands.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle25/algebra/cycle25_algebra.md:92-136` —
  Thm A25.1b: Alon–Füredi D≥4n for all k, Φ_7(3,4)=4.800575, Φ_7(4,4)=3.965093 > ϑ;
  Thm A25.2: (1−ζ_7)-adic Fourier valuation, top-monomial coefficient (−1)^n|I| mod 7,
  Ax–Katz/Chevalley–Warning floor.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle19/packing/cycle19_packing.md:26-31` —
  exact D_min over F_7: C7 k=2→4, k=3→10, k=4→14; C7_compl k=2→2, k=3→6, k=4→10;
  Theorem P19.1 slice rank ≥4 over all fields and all k≥2.
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle20/sift/cycle20_sift.md:61-72` —
  torus Hilbert functions, non-shift-invariant F_m separation (C7 k=2 D_min=4, k=3 D_min=10),
  bidegree boxes (4,4)/(5,4)/(6,4) on C7².
- `research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/algebra_stage6_report.md:36`,
  `cycle8/algebra/cycle8_algebra.md:86`, `cycle9/algebra/cycle9_algebra.md:43`,
  `cycle17/algebra/cycle17_algebra.md:54` — circulant minrank floor ≥5^d (d=1,2,3 explicit:
  5, 25, 125), bidegree (2,2) Schwartz–Zippel, char-7 leading-monomial principal-ideal proof.
  This is the strongest prior overlap with our own exact theorem and is cited as such.
- `research/04_specialized_attacks/linear_code_gateway/linear_ub/REPORT_LINEAR_UB.md:60-76` —
  Chevalley–Warning minimum degree D_min(d)=6⌊2d/3⌋ over F_7 (rate 2/3 ⇒ 7^{2/3}=3.6593>ϑ).
- `research/05_exact_theta_stages/stage29_grand_discovery/phase3_audit/STAGE29_INDEPENDENT_AUDIT.md:44,91-94` —
  Galois Chevalley–Warning D_min^sym(n)=3⌊2n/3⌋ exact (n=1..9), capping at 7^{2/3}=3.6593.
- `research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/fourier/gen11_phase_d.md:19-29`,
  `gen15/fourier/gen15_fourier_report.md:32`, `gen14/fourier/gen14_phase_d.md:35-37`,
  `gen12/fourier/gen12_proposal.md:17,42` — multiplicity-Alon–Füredi and active-count floors;
  fixed-s=O(1), sublinear and convolution multiplicity-CLP are sealed strictly above 6.156205;
  scaling-s=αn was left open in that campaign (G33(a)' retraction of UFD floor) but not through
  multidegree upsets; our exact 5^d bound is a different, sharper check on the plain (s=1)
  polynomial dimension method.
- `research/06_socratic_steps/socratic_step23_convocation/algebraic_geometer/README.md` —
  AG ledger: θ-rank τ(C7^n), flat extension Curto–Fialkow, projection variety O(C7); lists
  examined-and-empty AG lanes (Gromov–Witten, matroids). No new AG spectral point.
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:173-203` —
  category C closed list: all ⊠-sound partition ranks/R1 crossing sums; CLP/Alon–Tarsi/Hilbert lanes.

## 4. Data prior art (record codes)

`seed_d4_108.txt`, `seed_d5_367.txt`, `seed_d6_1109.txt`, `seed_d7_3686.txt` under
`research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/` (also referenced in
`research/08_open_exploration/2026-12-19_p0-fejer-holder-and-dual-c7c-energy/README.md:81-82`).
Our script re-verifies all four: sizes 108, 367, 1109, 3686; all rows distinct;
0 adjacent pairs (pairwise check over all coordinates). Known exact fact α(C7^⊠2)=10 from
`MASTER_OBSTRUCTION_MAP` Bucket 19; our d=2 bound 25 respects it.
