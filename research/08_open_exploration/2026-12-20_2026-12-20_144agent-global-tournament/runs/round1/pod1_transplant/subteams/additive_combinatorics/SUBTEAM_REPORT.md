# SUBTEAM_REPORT — Pod 1a additive combinatorics / Behrend-type sets

- **tree:** c5f2cc0dd3e255de; **tasks:** pod1-addcomb, pod1-transplant; **shared task:** task-7
- **headcount:** 4 (lead + exactly 3 workers, no further agents)
- **generated_at_utc:** 2026-12-20T23:51:57.267738+00:00
- **gate versions seen in final candidate dirs:** 2026-12-20-v5

## Members and statuses

| member | role | status | is_candidate | gate_passed | dir |
|---|---|---|---|---|---|
| p1a-addcomb | subteam lead: flat-vs-contracting primary-text boundary, Vrana theta/Euclidean obstruction, gate kill | computer-assisted (exact arithmetic) | False | False | `agents/p1a-addcomb` |
| p1a-w1 | primary-text audit of the claimed Nov 2026 VP!=VNP flat-vs-contracting spectral-point dichotomy | computer-assisted (exact arithmetic) | False | False | `agents/p1a-w1` |
| p1a-w2 | Vrana asymptotic spectrum Delta(G,<=): flat/contracting analogue, additive-comb spectral-point attempts | killed | True | True | `agents/p1a-w2` |
| p1a-w3 | Behrend-type / additive-comb global-in-d constructions and Species-1 diagnostic candidate | computer-assisted (exact arithmetic) | True | True | `agents/p1a-w3` |

## Survivors (gate-passing, provisional only)

- `agents/p1a-w3/candidates/three_ap_surplus` — candidate_id `P1A-W3-SPECIES1-THREE-AP-SURPLUS`; gate 2026-12-20-v5 passed=True; values {"d4": 1.300423858879158, "d5": 1.4121984117902737, "d6": 1.4601108414578583, "d7": 1.667310643252269}
  - PROVISIONAL Species-1 DIAGNOSTIC candidate only. It measures the exact full-group 3-AP structure surplus rho_3AP of staged record independent sets d=4..7. Passing the numeric 60s gate is necessary, not sufficient; it is NOT an upper bound on alpha(C7^boxtimes d) and NOT a proof of Theta(C7)<vartheta(C7). Pod 6 must audit the definition/derivation.

**Clarification:** p1a-w2 submission.json has is_candidate=true and gate_passed=true because its gate-sensitivity record P1A-W2-AP-RADIAL-01 numerically passes 35/35 shared-gate v5 checks; that object is exactly REFUTED as a Vrana spectral point (S2 multiplicativity fails at C7^2, C5^2 and C7 x Cbar7; C2 upper-inclusion witness >1). It is NOT a survivor and must not enter the pool as a spectral point. The only gate-passing survivor is the w3 Species-1 diagnostic rho_3AP margin, which is explicitly NOT an upper bound on alpha and NOT a proof.

## Candidate gate verdicts

| path | candidate_id | species | gate_version | passed | failed_checks |
|---|---|---|---|---|---|
| `agents/p1a-addcomb/candidates/flat_theta_kill` | pod1a_addcomb_flat_theta_kill | species2 | 2026-12-20-v5 | False | gate3.C7_below_vartheta, gate3.Cbar7_above_vartheta |
| `agents/p1a-w2/candidates/ap_bohr_stab` | P1A-W2-AP-BOHR-02 | species2 | 2026-12-20-v5 | False | gate0.known_lower_bound.C7, gate1.submultiplicative.C5_sq, gate1.submultiplicative.C7_sq, gate1.submultiplicative.C7_x_Cbar7, gate2.C5, gate3.Cbar7_above_vartheta, complement_duality.C7_Cbar7 |
| `agents/p1a-w2/candidates/ap_density_radial` | P1A-W2-AP-RADIAL-01 | species2 | 2026-12-20-v5 | True | - |
| `agents/p1a-w3/candidates/three_ap_surplus` | P1A-W3-SPECIES1-THREE-AP-SURPLUS | species1 | 2026-12-20-v5 | True | - |
| `agents/p1a-w2/calibration/chi_f_componentwise` (calibration) | P1A-W2-GATE-CALIB-CHI-F-ADD | species2 | 2026-12-20-v5 | False | gate0.known_lower_bound.C7, gate0.known_lower_bound.C7_sq, gate0.known_lower_bound.P6, gate0.known_lower_bound.C9, gate0.known_lower_bound.Pet |

## Killed ideas / exact obstructions

- **The flat/Euclidean Vrana spectral point (Lovasz theta) as a Species-2 candidate** (p1a-addcomb; `agents/p1a-addcomb/candidates/flat_theta_kill`)
  - verdict: killed at Gate 3 by exact equality: theta(C7)=vartheta(C7), theta(Cbar7)=7/vartheta(C7); shared gate v5 passed=false, failed_checks=[gate3.C7_below_vartheta, gate3.Cbar7_above_vartheta], margins 0.0
  - status: exact algebraic boundary in Q(rho); gate v5 kill record
- **Transplant the tensor-spectrum flat-vs-contracting dichotomy literally to Vrana's Delta(G,<=) to obtain a point below vartheta(C7)** (p1a-addcomb; `agents/p1a-addcomb/README.md`)
  - verdict: killed as category error: no parties/wires/pseudometric/Mat_mu(F_2) rank-stratified family in Vrana's graph axioms; only Euclidean graph point is theta, >=vartheta pointwise, on the Gate-3 boundary
  - status: written proof / exact boundary; closest closed buckets 3,10
- **P1A-W2-AP-RADIAL-01: radial theta-corner deformation driven by the density of independent 3-APs (lambda=2(R-1/4))** (p1a-w2; `agents/p1a-w2/candidates/ap_density_radial`)
  - verdict: passes the numeric Species-2 gate but REFUTED as a Vrana spectral point: exact S2 multiplicativity fails at C7^2 (10.15482774 != 10.62845948), C5^2 (5 != 5.64685251), C7 x Cbar7 (7 != 7.07296358); explicit C2 upper-inclusion witness inner product >1 on C7^2; not submitted as a survivor
  - status: gate-sensitivity + kill record (kills in w2 output.json)
- **P1A-W2-AP-BOHR-02: relax the antiblocking corner to independent sets that are arithmetic progressions (AP-Bohr relaxation)** (p1a-w2; `agents/p1a-w2/candidates/ap_bohr_stab`)
  - verdict: reduces to STAB(G)^o = alpha on C5,C7,Cbar7; fails Gate 1 submultiplicativity (5>4, 10>9, 7>6), Gate 2 (2<sqrt5), Gate 3 Cbar7 (2<2.109916), product (6<7); C2 lower witness mass 5/4>1 on an independent 5-set of C5^2
  - status: killed
- **Gate calibration: phi(G)=sum over connected components of chi_f(component) (fractional chromatic number)** (p1a-w2; `agents/p1a-w2/calibration/chi_f_componentwise`)
  - verdict: not a spectral point: phi(C7)=7/3 < alpha(C7)=3 and strict submultiplicativity; passed old v1 numeric checks but v3+ gate0 alpha anchor rejects it; retained as gate-sensitivity calibration record
  - status: killed / calibration
- **Behrend sphere sets / Rankin higher-moment layers as independent sets in C7^boxtimes d, or as a Θ(C7) upper-bound engine** (p1a-w3; `agents/p1a-w3/`)
  - verdict: killed by exact witnesses: first forbidden differences already at d=2 (e.g. S_1={(0,1),(1,0)} diff (1,-1) in {-1,0,1}^2; radius^2=5 has (1,2),(2,1)); every sphere shell has forbidden conflicts for d>=2; MILP max independent subset inside any single shell d=2..5 = 3,9,31,90 (vs record alpha 10,33,108,367); density obstruction: largest shell >= 7^d/(36d+1) exceeds vartheta(C7)^d for d>=8 so it cannot be independent. Box/Product-D/Rankin repairs are tiny (d7 <=252/105/210 vs record 3686)
  - status: exact computer-assisted kill; closest buckets 11,12,18,19,21

## Claimed Nov 2026 VP != VNP flat-vs-contracting: verifiability

Primary text IS verifiable at the document level from retrieved artifacts; the claimed flat-vs-contracting dichotomy is genuine primary text, but it is a theorem about Strassen tensor spectral points, not about Vrana's graph asymptotic spectrum; no new Theta(C7) bound or Vrana point follows. The contracting hypothesis remains open; the Lean build was not independently re-run by this subteam (supplied logs only); see agents/p1a-w1/output.json and README.md for the full evidence ledger.

Primary artifacts: Anthropic, VP!=VNP over every field, Hexagon 2611.00954v1, 70pp PDF (Def A.1 p.19 spectral point; Def A.4 p.20 price; Def 2.1 pp.4-5 / Def D.1 p.30 hypotheses; Thm 2.2 p.6 / Thm D.2 p.30 dichotomy; pp.6,31,60 unknown which holds; p.11 AI-written, no human check); OpenAI, Euclidean geometry in the asymptotic spectrum of tensors, Nov 24 2026, 86pp PDF at openai/math commit 3344da59991ed94f9ba711217b29c1d760badfa6 (spectral flat p.3; Thm 1.2 p.3 'Over every field there is a spectral flat of every positive finite dimension'; proof ends p.84); Szeider, Zenodo 24630109, 4pp note 2026-11-28 (OpenAI Thm 1.2 implies Anthropic's flat hypothesis over every field; contracting remains open; Lean port + supplied logs; no second kernel); GitHub API: anthropics/formal-math vp-vnp commit 11b6c7e... and openai/math lean commit 3344da5... exist; raw FlatPrices.lean, PrimeFlats.lean, PaperBounds.lean fetched

Lean status: supplied supplement logs report build_exit=0, 0 sorry, 0 errors, 324 built, 10 final theorems on [propext, Classical.choice, Quot.sound]; MANIFEST 459/459; not independently recompiled or second-kernel checked by this subteam

Vrana implication: None verified: neither paper mentions C7/odd cycles/independence number/strong product/zero-error/graph spectrum. OpenAI has 0 Shannon hits and 4 Vrana hits (bibliography Christandl-Vrana-Zuiddam only); Anthropic has 1 Shannon (bibliography title [Zui19]) and 4 Vrana (bibliography only). Related context: Vrana & Zuiddam arXiv:2611.34664 (25 Nov 2026) path-connectedness of the tensor asymptotic spectrum, extending interpolation to graphs/Shannon capacity; a connectedness statement, not flat-vs-contracting.

## Exact artifact paths

- `agents/p1a-addcomb/` — README.md, submission.json, runnable script(s), captured output(s)
- `agents/p1a-w1/` — README.md, submission.json, runnable script(s), captured output(s)
- `agents/p1a-w2/` — README.md, submission.json, runnable script(s), captured output(s)
- `agents/p1a-w3/` — README.md, submission.json, runnable script(s), captured output(s)
- `agents/p1a-addcomb/candidates/flat_theta_kill/` — manifest.json, evaluate.py, output.json, gate_result.json
- `agents/p1a-w2/candidates/ap_bohr_stab/` — manifest.json, evaluate.py, output.json, gate_result.json
- `agents/p1a-w2/candidates/ap_density_radial/` — manifest.json, evaluate.py, output.json, gate_result.json
- `agents/p1a-w3/candidates/three_ap_surplus/` — manifest.json, evaluate.py, output.json, gate_result.json
- `agents/p1a-w2/calibration/chi_f_componentwise/` — manifest.json, evaluate.py, output.json, gate_result.json
- `SUBTEAM_REPORT.json`, `SUBTEAM_REPORT.md`, `build_subteam_report.py` (this report builder)
