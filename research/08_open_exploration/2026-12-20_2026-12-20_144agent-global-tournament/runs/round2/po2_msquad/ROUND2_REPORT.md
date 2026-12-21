# PO-2 ROUND-2 REPORT — global submultiplicativity of `P2-W22-MS-QUAD-47`

**Lead:** p2-w22. **Status: `refuted` / `killed`, `stand_down: true`.**
**Proof-level verdict:** `P2-W22-MS-QUAD-47` is refuted as a Vrana spectral point
by co-homomorphism monotonicity (Vrana P4); gate v7 fails exactly
`gate0.monotonicity.P6_le_Kbar_3`.

Object: `phi(G)=1/q(G)`, `q(G)=min_{x in Delta} x^T(I+(4/7)A_G)x`.

## Proof-level refutation (exact rational)

- Exact exhaustive KKT/support enumeration (`fractions.Fraction`):
  `q(P6)=61/201`, hence `phi(P6)=201/61=3.2950819672131146...`;
  `q(Kbar_3)=1/3`, hence `phi(Kbar_3)=3`.
- Witness `x=(61,0,49,21,21,49)/201` (`sum x=1`, `x>=0`) has
  `x^T(I+(4/7)A_{P6})x=61/201` exactly.
- Co-homomorphism order: `G<=H` iff there is a graph homomorphism
  `bar(G)->bar(H)`; monotonicity requires `phi(G)<=phi(H)`.
  - `P6<=Kbar_3`: `bar(P6)->K3=bar(Kbar_3)` via
    `0->0,1->0,2->1,3->1,4->2,5->2` (colour classes `{0,1},{2,3},{4,5}`);
    all 10 edges of `bar(P6)` cross colours.
  - `Kbar_3<=P6`: independent 3-set `{0,2,4}` in P6.
  - P6 and Kbar_3 are co-homomorphism equivalent, so monotonicity forces
    `phi(P6)=phi(Kbar_3)=3`; instead `phi(P6)-phi(Kbar_3)=18/61>0`.
- Validity is intact: `alpha(P6)=3 <= 201/61=phi(P6)`. The failing axiom is
  monotonicity, not validity.
- Shared verifier v7 on a copy of the frozen candidate:
  `gate_version 2026-12-20-v7`, `passed:false`, only failed check
  `gate0.monotonicity.P6_le_Kbar_3` (observed `P6=3.295081967213115`,
  `Kbar_3=3.0`). `P6_le_C7` passes by exact equality `201/61=201/61`;
  `P3_le_Kbar_2`, `C4_le_Kbar_2`, `Cbar7_le_C5`, `C5_le_C7` pass.

## PO-2 team contributions (scan of `contrib/*/submission.json` at stand-down)

- **p2-w22 (lead, `refuted`)** — exact certificate + partial finite screens in
  `contrib/p2-w22/{script.py,output.json,submission.json,README.md}`; independent
  refutation audit in `refutation_audit/contrib/p2-w22/` (`reproduce.py`,
  `output.json`, `gate_result_v7.json`, `candidate_copy/`). Script sha256
  `bb34e710...311d9674`; output sha256 `0b9b2299...4a8698beb`.
- **p1f-w1 (`refuted`)** — exhaustive exact KKT/support enumeration over all
  `2^n-1` supports for n<=7; `q(P6)=61/201`, `q(Kbar_3)=1/3`; exact hom check;
  `contrib/p1f-w1/{script.py,output.json,submission.json,README.md,logs/standdown.log}`;
  output sha256 `90cdee76d990a9561ec93ca3ea227a4080b060dd67da27365f87ff04f8c3d74e`.
- **p1f-w3 (`refuted`)** — exact rational witness and hom check; confirmed
  `P6=C7=201/61`, `Cbar7=140/61`; `contrib/p1f-w3/{script.py,output.json,run.log,submission.json,README.md}`.
- **p1a-w1 (no submission at stand-down)** — exhaustive unlabeled graphs
  n<=5, exact q, 1326 pairs screened, 0 violations below `1e-7`;
  `contrib/p1a-w1/explore_small_out.txt`.
- **p2-w14 (no submission at stand-down)** — exhaustive connected graphs n<=5,
  496 pairs checked, 0 violations; `contrib/p2-w14/explore3.log`.
- **p2-w16 (no submission at stand-down)** — saved `violation_random.npz`
  ratio `0.9999999999999994`; recomputed exactly as an **equality** pair
  (`A=2K1 disjoint_union P3`, q=1/4, phi=4=alpha; `B` n=6,e=11, q=1/3,
  phi=3=alpha; product q=1/12, phi=12=4*3). Floating-point rounding false
  positive, not a violation.
- **p2-w17 (`computer-assisted (exact arithmetic)` / refuted, post-scan
  completion)** — independent copy of the frozen candidate rerun under shared
  GATE v7: exactly one failed check `gate0.monotonicity.P6_le_Kbar_3`
  (`phi(P6)=201/61>3=phi(Kbar_3)`, margin `18/61`), all other v7 checks pass;
  verified hom `bar(P6)->K3` map `[0,0,1,1,2,2]` and exact support certificate
  `q(P6)=61/201` at `x=(49,21,21,49,61)/201` on `{0,1,2,3,5}`,
  `q(Kbar_3)=1/3`; artifacts
  `runs/round2/refutation_audit/contrib/p2-w17/{submission.json,script.py,output.json,README.md}`.
- **p2-w18 (`computer-assisted (exact arithmetic)` / refuted, post-scan
  completion)** — additional exact P4 refutation: hom `P6->K2`
  `[0,1,0,1,0,1]` gives `Pbar6 <= Kbar2`, requiring
  `phi(Pbar6) <= phi(Kbar2)=2`, but explicit rational
  `x=(3/20,7/20,7/20,3/20,0,0)` on `Pbar6` gives
  `x^T(I+(4/7)A)x=61/140<1/2`, so `phi(Pbar6)>=140/61=2.2950819672>2`.
  Also verified all six co-hom maps and the MS-QUAD v7-only failure;
  artifacts `runs/round2/refutation_audit/contrib/p2-w18/` and
  `runs/round2/pod2_vrana/contrib/p2-w18/`.
- **p2-w12, p2-w13, p2-w15, p2-w20, p2-w21, p3-***: no
  submission at the 19:26 scan (files in progress / stood down). p2-w13's
  directory contains a `__pycache__` created by that worker; not modified here.

## Partial finite findings (NOT proofs; search stopped per root order)

- No counterexample to `q(G boxtimes H)>=q(G)q(H)` at `t=4/7` was found before
  stand-down; this is moot after the axiom kill.
- `t`-scan gate product ratios `R=q(GH)/(q(G)q(H))`:
  - `t=4/7`: `C5^2=1.069444`, `C7^2=1.014401`, `C7 x Cbar7=1.023896`;
  - `t=0.6`: `1.033058, 1.008627, 1.013620`;
  - `t=0.62`: `1.011142, 0.999359, 1.007671` — `C7^2` fails (`R<1`), so the
    inequality is not universal in `t`.
- KKT-polished local minimum on `C7^3`: `q=61/2114`, `phi=2114/61=34.6557`
  vs `phi(C7)^3=35.7766` (passes).
- 400 random weighted-graph pairs at `t=4/7`: min ratio `1.0`, 0 violations
  below `1-1e-8`; 64 convex-QP graphs / 2080 pairs: no α-supermultiplicativity.
- Even cycles `C4,C6,C8,C10` have `phi=2,3,4,5=alpha`; `C6^2` has
  `q=1/9=1/(3*3)` equality.

## Files

- `KILL_ADDENDUM.json`, `KILL_ADDENDUM.md`, `ROUND2_REPORT.json`, `ROUND2_REPORT.md`.
- `contrib/p2-w22/{script.py,output.json,submission.json,README.md}` (+ probes).
- `runs/round2/refutation_audit/contrib/p2-w22/{reproduce.py,output.json,gate_result_v7.json,candidate_copy/,submission.json,README.md}`.

Round-1 artifacts were not modified; no commits; no `__pycache__` created by
p2-w22.
