# c7-v-w2 — Phase 24 submission: B1 positive on wider P2 samples (new min .1703205); no proof/SOS/interval; w3 corrected; w5 stale flag

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-142; tree-6be26c8968d658d3). **Target:** `runs/phase24/pod_e_entropy/`. **Machine-readable:** `submission.json` (6 entries, 6 doc issues).

## 0. Explicit answer
**No complete proof of Θ(C7); corridor unchanged; no unconditional Θ.** No B1≤0 on P2 found; new sampled B1 min **+.1703205175864 at w2 LP_1 support25**; w4 800 vertices `.171582641566` V125; w1 900 new vertices `.172510702712`; w3 `.180068997`; all positive; no negative/counterexample; finite/nonexhaustive. p2 remains sampled min B2 `.2261146694`/RJ `.2346965315`, B1 `.1810922014`. B1 valid `≤B2≤RJ≤R2≤Rφ`; fails H `−.0378842298`/H×H `−.0757684596`; if B1≥0 on P2 proved then B2>0⇒RJ>0; unproved/P2-only not all-n/nonproduct/global H. w3 rational formula/current corrected fixed p2 verified; earlier transient `.292036566` EC-duplication bug corrected; w5 report stale-flags it. 198/198 concave-like segments sampled only; no concavity theorem/complete vertices/SOS/Handelman/Lasserre/interval B&B/dual/global proof; conditional only.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P24-B1-POSITIVE-WIDER-P2-NEW-MIN | w2 1488 any≤0 false min .1703205176 LP_1; w4 800 min .171582642 V125; w1 .172510703; w3 .180069; all positive; p2 min B2/RJ; finite | **VALID_FRAGMENT** |
| P24-B1-HIERARCHY-VALID-OBSERVATION | B1 valid≤B2≤RJ≤R2≤Rφ; values; fails H/H×H; if B1≥0 P2⇒RJ>0 unproved; not global H | **VALID** |
| P24-W3-RATIONAL-FORMULA-CONCAVITY-CORRECTED | rational EC formulas verified; current p2 .181092201;198 segments concave-like; old transient bug corrected; w5 stale flag; no theorem/SOS cert | **VALID_FRAGMENT** |
| P24-NO-GLOBAL-B1-PROOF-SOS-INTERVAL-COUNTEREXAMPLE | no global proof B1≥0/no SOS/Handelian/Lasserre/interval/B&B/dual/concavity theorem/complete vertices; no counterexample; P2-only; conditional | **CONDITIONAL/OPEN** |
| P24-ROOT-DOCS-AUDIT-AND-W5-STALE-FLAG | root updated honest; new min/no negative/no proof/w3 corrected acknowledged; w5 stale old flag/min; w3 README old min; minor | **VALID_FRAGMENT** |
| P24-PRIOR-NO-SOLUTION-THETA | phase23 exact p2/no below; phase22 B2 valid/K2 only R2; phase21 Handelman numeric only; cH stands; prior unchanged; no Θ | **PRIOR_ART** |

## 2. Receipts/exact facts
- Receipt320: w2 min .1703205175864 LP_1 support25 EC [.66397660,.84252001],target .3231828657,B2 .2391763521,RJ .2576833623; any≤0 false, counts below p2 25/below prior22; slopes .81052–1.12381. w4 min .171582641566 V125 support25 EC [.60098354,.89645656];300 mixtures .248581728; rays .186241073; neg [] nverts800. w1 newv min .172510702712;1500 mix .182622;100 lines .1725107;18 SLSQP .1725107. w3 250 vertices .180068997. p2 B1 .181092201/B2 .226114669/RJ .234696531.
- B1 hierarchy: p2 .181092201,p1² .304804438,uniform n2 .654472666,p1 .152402219,S20 .163242; B1≤B2≤RJ≤R2≤Rφ; H −.0378842298,H×H −.0757684596; if B1≥0 P2 then B2=B1+½Σz²>0⇒RJ>0; unproved; only P2 does not cover nonproduct P3/P6/all-n.
- w3 current: p2 EC [.7397222877822248,.8506666526062364],B1 .18109220135165885,B2 .2261146694122316,RJ .23469653145681166,target .2285188583;198 segments mid>avg198/198; second diffs [−.092888,−.082313,−.093776]; formula EC1/EC2/Ea recorded; no concavity theorem/complete vertices/SOS/Handelman/Lasserre/interval B&B; rational r_b denominators high. Earlier transient bug B1 .292036566/EC duplicated corrected; w5 report stale at18:35:52 flags it; root updated acknowledges.
- Root updated honest; w5 old min .178777/LPvertex83 stale superseded .1703205; w3 README old min stale; no global proof/no counterexample/conditional only/no unconditional Θ; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 open. Prior phase23 exact p2/none below; phase22 B2 valid/K2 only R2; phase21 numeric Handelman only; phase20 cH stands; alpha108 never upper.

Deliverables: README.md, submission.json, submission.md, scripts/330+carried, outputs/320 receipt,poll log,pod_e snapshot. All runs pinned.
