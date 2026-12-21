# Round-2 prior art — p1b-w3 (higher-order Hasse jets / multiplicity / asymmetric budgets)

Repository root: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon`.
Remote queries run through
`ssh -o BatchMode=yes wick 'cd /home/callard/shannon && python3 -B scripts/archive_search.py "<q>" --limit 5 --compact'`;
raw output: `prior_art_round2_raw.txt` (8 queries). Local grep tool queries were run on
`research/01_spectral_and_upper_atlas/upper_attack_v6` and
`research/01_spectral_and_upper_atlas/c7_new_math` (no other Round-2 workstreams read).

## Exact remote queries and representative hits

| # | Query | Representative hits (path:line) | Relevance |
|---|---|---|---|
| 1 | `Hasse derivative` | `research/01_spectral_and_upper_atlas/upper_attack_v6/gen11/fourier/gen11_phase_d.md:10-11`; `gen11/fourier/gen11_proposal.md:18-28`; `socratic_step22_grand_blackboard/EXTERNAL_FRONTIER_AUDIT.md:79-84` | Thm G33(a)' (repaired multiplicity/Hasse-derivative CLP barrier); Stepanov–Bombieri multiplicity I2. |
| 2 | `multiplicity polynomial method` | `gen14/spectrum/gen14_phase_d.md:81-86`; `socratic_step22.../EXTERNAL_FRONTIER_AUDIT.md:79-84`; `stage41.../00_ADVERSARIAL_DIRECTION_AUDIT_S41.md:249-259` | All-multiplicity adaptive ceiling / prior closure ledger. |
| 3 | `Hasse jet vanishing ideal` | `gen14/spectrum/gen14_phase_d.md:18-21`; `gen14/spectrum/gen14_proposal.md:97-114`; `socratic_step21_breakthrough/char7_d1/README.md:62-83` | Thm S43(a)' all-multiplicity adaptive difference-set dimension-counting barrier; F7 filtration. |
| 4 | `module Hilbert function` | `stage40_mixed_las2_and_diagonal_cube/.../00_HISTORY_CHECK_STAGE40.md:56-61`; `papers/paper/main.tex:355-371`; `socratic_step23_convocation/algebraic_geometer/README.md:77-84`; `cycle20/sift/cycle20_sift.md:61-72` | Hilbert-function prior work; AG seat "examined and empty" ledger; module Hilbert function not previously used as independent-set bound. |
| 5 | `polynomial matrix certificate` | `stage36_exact_asymptotic_paradigms/00_ADVERSARIAL_DIRECTION_AUDIT.md:164-170`; `c7_discovery_lab/IDEAS.md:91-114`; `upper_attack_v6/gen13/fourier/gen13_phase_d.md:10-17` | "For a pairwise constraint, degree is irrelevant: it is matrix rank [PROVED]"; non-adaptive bivariate multiplicity-CLP sealed (G37). |
| 6 | `jet scheme` | `gen14/spectrum/gen14_proposal.md:97-114`; `gen14/spectrum/gen14_phase_d.md:18-21`; `cycle12/algebra/cycle12_algebra.md:10-11` | No jet-scheme independent-set bound except the S43(a)' Hasse-jet ceiling. |
| 7 | `directional multiplicity` | `c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md:27-35`; `stage33_c7_exact_solution/beat1/BEAT1_T33_C_ZUIDDAM_SPECTRAL_POINTS.md:64-70` | No relevant directional-multiplicity mechanism; unrelated. |
| 8 | `weighted degree independent set` | `stage26_theta_c7/integration/CYCLE1_BLACKBOARD.md:202-205`; `stage26.../CYCLE10_REPORT.md:66-72`; `stage26.../SEPARATOR_COUNTS.md:7-22` | Weighted/asymmetric cores noted as frontier; no weighted-degree polynomial bound. |

## Local grep counts / key matches

- Pattern `Hasse|multiplicity|jet scheme|module Hilbert|S43` on `upper_attack_v6/*.md`: 107 matches.
  Key: `gen11/fourier/gen11_phase_d.md:10-26` (G33(a)' fixed-s Hasse multiplicity CLP;
  fixed s≥2 strictly degrades >6.156205; scaling s=αn flagged open there);
  `gen12/fourier/gen12_proposal.md:11,91` and `gen12/fourier/gen12_phase_d.md:13-19`
  (G35(a)'–(b): all-s convolutional multiplicity-CLP ≥3.619856 on C7; explicit
  `F_n` deg 4n+6, `G_n` deg 4n+18 counterexamples to naive UFD floor);
  `gen13/fourier/gen13_proposal.md:10-15`, `gen13_phase_d.md:12` (G37(a): ALL non-adaptive
  non-convolutional bivariate multiplicity-CLP over every field and every schedule s(n)≥1
  locked ≥(p/2)^n = 3.5^n > ϑ(C7));
  `gen14/spectrum/gen14_proposal.md:97-113`, `gen14/spectrum/gen14_phase_d.md:18-30`
  (S43(a)': true untruncated all-multiplicity adaptive ceiling H_mult(2 H_mult^{-1}(ϑ)) =
  5.406266 on C7, 3.299692 on C5; shattered by S_2..S_5 witnesses; ceiling decreasing in
  m/n).
- Pattern `multiplicity|Hasse|jet|module Hilbert|weighted degree` on `c7_new_math/*.md`: 21 matches;
  key `cycle8/algebra/cycle8_algebra.md:86`, `cycle9/algebra/cycle9_algebra.md:43`,
  `cycle17/algebra/cycle17_algebra.md:54` (circulant minrank ≥5^d via multidegree (2,..,2)
  Schwartz–Zippel / principal-ideal dimension), `cycle18/algebra/cycle18_algebra.md:33`
  (quaternion circulant rank 100/4=25), `cycle20/sift/cycle20_sift.md:61-72`
  (torus/bidegree Hilbert functions). These confirm Round-1's 5^d theorem is dual to a
  known circulant-minrank floor and that multiplicity/Hasse lanes were already sealed.
- Round-1 frozen own context (`runs/round1/.../p1b-w3/`): exact `T_d=B_d=5^d` theorem,
  d=2 downset enumeration (25 unique box (4,4)), prior probe degree-7 refutation, record-code
  verification. Round-2 statements build on it without editing it.

## Consequence for Round 2

Every higher-order/multiplicity variant is either (i) already sealed by G33/G35/G37/S43 at
≥3.5^n or ≥5.406^n, or (ii) our R2-1/R2-2 sharper statements: reduced Hasse order≥2 has no
feasible P; formal jet rank `J_s(P) ≥ 5^d` for all d (exact d=1 min 7 for s=2,3).
Asymmetric downsets are subsumed by Round-1's `5^d` theorem; k=2 bivariate fitting matrices
are sealed at `H_f=3.5^d`; k=3 d=1 exact support bound is 5. No new sub-ϑ rate.
