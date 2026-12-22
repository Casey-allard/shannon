# c7-v-w5 (Phase 76) — **SNAPSHOT EVIDENCE ONLY: NO genuine lower n21 candidate below CURRENT FINAL structural D7633 `.9606797317418048–.9606797317420659` at 02:02:01; no Rφ≤0/no counterexample/proof/Θ; PodS w1 partial, PodS w2 order baseline, PodE baseline verification only → no negative proof.**

Independently verified baseline (`outputs/independent_phase76_baseline_reference.json` = Phase75 full audit of identical K): rank7, pivots `[0,1,2,3,4,5,13]`, hit823542bad0, full-kernel MITM D7633, hist sum7633; **my Rφ`.9606797317418172`, R₂`.6198393001165234`, R_J`.43623425453923215`**; brief/PodS/PodE rounding≤1.9e−12. No lower: PodS w1 partial3 chains props287/287/357, valid158/146/163, bestchains `.960956638/.960956638/.961270582` >baseline, globalbest `.960679732`, states baseline `.9606797317420623`; PodS w2 all210 swaps identity local optimum, random50+anneal120 unique375 baseline, best-R₂ alternative `.3948703110761622` at Rφ1.01799547 higher; PodE w2/w1/w3/w5 baseline verification/current-best only, no candidate. Active target current final D7633; old plain D7633 `.9644766`/ordered D7317 `.9694505` etc historical only; no stale old `.969450` as current, no n18D1689/D2101/n15D563; full-kernel D7633/no subset bug/no overflow. n24 NEW `1.1131703946951097` D22899 unchanged; no new n21 lower → no new propagation. Searches partial/incomplete → evidence only, no negative proof. **Entry count 7.**

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `outputs/independent_phase76_baseline_reference.json`,
`outputs/prior_art_phase76.txt`, `outputs/final_sha256.txt`. Pinned env; only
in-scope writes; no git/installs/pycache/npy from me.

## 0. CURRENT FINAL n21 structural D7633 baseline — independent audit

K canonical RREF rows identical PHASE75/76 brief:
`[[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0],[0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],
[0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1],
[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],[0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4],
[0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0]]`.

My Phase75 full independent audit of identical K (copied receipt
`outputs/independent_phase76_baseline_reference.json`):
**rank7, pivots `[0,1,2,3,4,5,13]`, brute all823542 nonzero hittingbad0,
full-kernel MITM D7633**, hist `{0:1,3:2,4:6,5:14,6:14,7:38,8:76,9:144,
10:254,11:362,12:570,13:798,14:1038,15:1324,16:1336,17:962,18:478,19:174,
20:40,21:2}` sum7633; Z7.832192218161073, E[a]7.539485984017253,
target4.43972136265206, Cfull.019340037063971794, Rfull−.4941434901343822,
H−L2.0582424475931655; **Rφ`.9606797317418172`, R₂`.6198393001165234`,
R_J`.43623425453923215`**.
- Brief Decimal70 `.9606797317418040396411`; float `.9606797317418057`;
  role assignment upper `.9606797317420659`; PodS w1 current seed
  `.9606797317420623`; PodE w2 baseline candidate `.9606797317418048`,
  D7633,piv[0,1,2,3,4,5,13],hitbad0/823542. Our diff~1e−14 vs brief.
- R₂ brief/role `.6198393001169054` vs our `.6198393001165234` diff3.8e−13;
  R_J role `.43623425454108844` vs our `.436234254539232` diff1.9e−12;
  all rounding.
- Positive above n9 `.429682791149`; R₂ positive but worse original baseline
  `.6110491316828436`; current record not Pareto all.
- **n24 NEW record unchanged:** `1.1131703946951097` range `.6951–.6955591`,
  D22899,rank8,piv `[0,1,2,3,4,5,13,21]`,hit5764800bad0, from same n21
  final⊕line(1,2,3); our Phase75 independent direct `1.1131703946954703`,
  D22899 full-kernel/brute; rounding. **No new n21 lower → no new
  propagation; n24 unchanged unless valid new product.**

## 1. No genuine lower at snapshot 02:02:01 — evidence only

- **PodS w1 partial deep anneal:** three chains seeded CURRENT
  `n21_current_D7633` `.9606797317420623` first plus old historical plain
  D7633 `.9644766`, D7317 `.9694505`, D6207 `.972639`, D6193 `.984332`,
  D6273 `.988771`. At snapshot archives145/142/158; proposals287/287/357,
  valid158/146/163; chain0 bestchains `.960956638/.960956638/.961270582`
  all >baseline; globalbest `.960679732` D7633; all states best baseline
  `.9606797317420623`; no IMPROVED lines. Partial chains running/checkpointed.
- **PodS w2 orders:** baseline `.9606797317417337` D7633; all210 swaps round0
  bestswap baseline delta0.0, evals211, sec11.8, identity LOCAL OPTIMUM;
  random50 perms+120 anneal unique375 evals sec22.0 bestRφ baseline identity;
  bestR₂ alternative `.3948703110761622` at perm `[0,1,2,3,4,5,20,7,8,9,10,
  11,12,13,14,15,16,17,18,19,6]` with Rφ `1.01799547380958` higher (not
  record); bestR_J alt `.2642614773017602`; no lower. Edits results not yet
  available at snapshot.
- **PodE:** w2 baseline verification/current best candidate exact
  `.9606797317418048` D7633 only; w1 baseline verification/seed_D7633; w3
  baseline verify; w5 baseline audit/order-neighborhood/decimal precision;
  **no new candidate outputs at snapshot.** PodE w1/w2 built own
  `liborder_eval.dylib` in their scope (worker-side).
- **Roots S/E absent our poll02:02:01.** **Searches partial/incomplete →
  evidence only, NOT negative proof; final state required.**

## 2. Stale/rounding/full-kernel audit

- All active searches target CURRENT final structural D7633
  `.9606797317418048–.7420659`. PodS w1 seeds current first then old
  historical plain D7633 `.9644766` (different K/piv col12), D7317 `.9694505`,
  D6207 `.972639`, D6193 `.984332`, D6273 `.988771`. PodE w2 current best
  candidate exact `.9606797317418048`. **No target treating old `.969450` as
  current; no active n18D1689/D2101/n15D563 seeds.** Superseded ordered D7317
  `.967705`, PodS plain D7633 `.9644766`, PodE order `.960993`, old product
  `.972639` all higher/historical.
- Rounding: our baseline `.9606797317418172` vs brief Decimal `.741804039`
  (~1e−14); PodS w1 `.7420623` (2.6e−13); PodE/PodS w2 evaluator `.7417337`
  (−7e−14); w5 `.7418199`; R₂/R_J diffs≤1.9e−12; all rounding.
- Raw order/pivots: final K piv `[0,1,2,3,4,5,13]`; ordered D7317 piv
  `[0,1,2,3,5,8,12]`; Phase74 D7633 piv `[0,1,2,3,4,5,12]` different K; PodE
  `.960993` intermediate. No raw-key/order hidden lower.
- Full-kernel column-split MITM D7633 + direct brute all823542 bad0 + hist
  sum7633; no D-slice/subset bug (Phase72 lowerleft forbidden), no int64
  overflow. n24 D22899 full-kernel/brute unchanged. No Rφ≤0/no negative R₂ at
  records/no proof/Θ.

## 3. Records/theory/carried/hygiene

- Current records: n21 FINAL structural D7633 `.9606797317418048–.7420659`
  (our `.9606797317418172`) rank7,piv `[0,1,2,3,4,5,13]`; n24 NEW
  `1.1131703946951097` (our Phase75 direct `.6954703`) D22899 rank8,piv
  `[0,1,2,3,4,5,13,21]`; n18 `.8201487036600299` D2069; n15
  `.6874849560509868` D563; n12 `.5590882802896169`; n9 `.429682791149`
  lower absolute; all positive. No new n21 lower→no new propagation.
- n24 new tradeoffs remain: improves Rφ/Rfull more negative/Cfull lower;
  regresses R₂ upward positive +.008127 old, R_J upward slight, E[a]/target
  upward, D22899 vs old22759 +140 cost; not Pareto all.
- R₂ positivity refuted Phase46/47 most-negative −.098152577055 D149; Rφ sole
  live positive relaxation all-n unproved; finite partial searches not
  global/all-n proof. α(C7⁴) authority only `108≤α≤112` (Lean114), never
  upper; α(C7²)=10, α(C7³)=33, α(Q_H²)=21; θ(Q),θ-tightness,Θ(C7) open;
  corridor unchanged. c_H=.027083737 stands; corrected mixture
  Rfull=.403201620267,Rrep=.502365052926; c_cap retracted; Q baseline w4
  vertex `.159996678354`; p2 min sampled P2 R_J/B₂; no Pod T; no pycache/npy
  from me. **No complete proof; no corridor movement.**
