# c7-v-w2 — Phase 23 submission: exact p2 Q(u1); no below-p2/negative on P2 samples; B1 positive sampled P2; no global proof/certificate

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-139; tree-6be26c8968d658d3). **Target:** `runs/phase23/pod_e_entropy/`. **Machine-readable:** `submission.json` (7 entries, 6 doc issues).

## 0. Explicit answer
**No complete proof of Θ(C7); corridor unchanged; no unconditional Θ.** Exact p2 in Q(u1): R_J `.23469653145681188`, B2 `.22611466941223177`, R2 `.311468746`; membership/KKT/vertex. No P2 point below p2 or negative found (w1 1200 vertices, w4 150 vertices+100 mixtures+rays, w3 100 vertices/199 concave-like segments, w2 340 points/70 dirs/SLSQP/Powell), finite/local/nonexhaustive. B1=Σz−target valid≤B2≤RJ positive all w4 sampled P2 (253 rows incl bases; min .17877708), fails H −.037884/H×H −.075768; if B1≥0 on P2 proved then B2>0⇒RJ>0; unproved; cannot global H. No concavity theorem/complete vertices/SOS/Handelman/Lasserre/interval B&B/exact global proof; no counterexample; n2 min alone not uniform; conditional only.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P23-P2-EXACT-P2-VALUES-AND-KNOWN | exact p2 Q(u1), W2p=θ^-2 1 all49, EC formulas, 70-digit RJ/B2/R2; membership/KKT/vertex; known P2 values | **VALID** exact/local |
| P23-NO-BELOW-P2-NEGATIVE-SEARCH | w1 1200 vertices min p2 orbit (+3.3e−15 above exact; below_p2 label artifact), next .27105; w4/w3/w2 finite positive; no below/negative | **VALID_FRAGMENT** |
| P23-B1-OBSERVATION-POSITIVE-SAMPLES-NOT-PROOF | B1 valid≤B2≤RJ; all w4 253 rows positive, min .17877708; fails H/H×H; if B1≥0 P2⇒B2>0; unproved | **VALID_FRAGMENT** |
| P23-CONCAVITY-RAY-OBSERVATIONS-NOT-THEOREM | 199 segments concave-like; slopes/rays positive near p2; no concavity theorem/complete vertices/SOS/Lasserre/interval; no min-at-vertices | **CONDITIONAL** |
| P23-NO-EXACT-GLOBAL-P2-PROOF-OR-CERT | no exact global proof min_P2 RJ/B2/B1≥0, no SOS/interval/B&B/complete vertices/concavity; no counterexample; n2 not uniform | **CONDITIONAL/OPEN** |
| P23-ROOT-DOCS-AUDIT | root honest exact/local/no global/no counterexample; w1 below_p2 label, md H×H sign missing, count250 vs253, rank wording | **VALID_FRAGMENT** |
| P23-PRIOR-NO-SOLUTION-THETA | phase22 B2 valid/K2 only R2; phase21 numeric Handelman; cH; prior statuses unchanged; no Θ | **PRIOR_ART** |

## 2. Receipts/exact facts
- Exact p2 w1: R_J .23469653145681188,B2 .22611466941223177,target .22851885825988036,EC0 .7397222877822244,EC1 .8506666526062364, support21; EC0=(-77739/49)+(174760/49)u+(-62372/49)u²; EC1=(2799/7)+(-6276/7)u+320u²; W2p=θ^-2 1 all49 exact; w5 independent p2 .23469653145681216/.2261146694122321/.311468746068263; p1² .4099998068/.3890568830/R2 .52792605/Rφ .65591386; uniform 1.4071988216/1.0602493856/R2 same; p1 .2049999034/.194528442; S20 .1933887094/.1897704214. rankVfull24, affine dim24, kernel25; p2 rankE21 vertex, p1² rankE25 vertex, uniform rankE25<49 not vertex; KKT residual<1e−9; forbidden Fourier~0.
- Search w1 1200 unique vertices support hist21:2,22:2,23:52,24:167,25:977; min .23469653145681518 = p2 exact+.3.3e−15 (ABOVE; below_p2_RJ mislabeled), B2 .2261146694122348; next .271052725/.252138412. w4 150 vertices p2 min;100 mixtures min .55902738098/.50471092781; rays min .24425549569/.23492789017. w3 100 LP min .278396/.253438;199 concave-like midpoint>avg; targeted p2→uniform t.01 .24867076/.23907283, p2→p1² .24587718/.23647355. w2 340:150 LP min .27683538/.25710358;120 mix>p2;70 dirs slopes RJ1.10379–1.55735/B2 1.02054–1.43369; SLSQP .2346965494/.2261146720, Powell p2.
- Receipt300: w4 total253 (3 bases+150 vertices+100 mixtures) all B1>0; min vertex LPvertex83 .17877708122454705,B2 .2522695921,RJ .2738926159; min mix .35418079413572956/.5091818748/.5686871275; bases p2 B1 .18109220135165854,p1² .3048044382921321,uniform .6544726660605021; S20 .163242. Fails H B1 −.0378842298, H×H −.0757684596. If B1≥0 P2 then B2>0⇒RJ>0; unproved; no global H (fails H/H×H). Root says250=vertices+mix excluding bases; all253 positive.
- No global proof: no SOS/Handelman/Lasserre/tangent polynomial, no interval B&B, no complete vertex enumeration/concavity theorem; RJ log-rational/B2 rational; p2 exact/membership/KKT local; positive slopes tested; SLSQP/Powell local. n2 min not uniform. Conditional only uniform RJ≥cn/B2/B1⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ via phase7; β≈.02258; no unconditional Θ; K1 .092765173 gap .000491897; p*,n2 s<1,n4 open.
- Root honest; residual w1 below_p2 label; root md H×H sign missing; count; rank wording; w5 PASS5/5; no proof overclaim. Prior phase22 B2 valid/K2 only R2/no negative; phase21 numeric Handelman only; phase20 cH stands; phase19 V1 false; phase18 Rful valid/RJ valid; phase16 identity false; phase15 support refuted; phase14; CE/FW; finite alpha; α(C7⁴)=108 never upper.

Deliverables: README.md, submission.json, submission.md, scripts/310+carried, outputs/300 receipt,poll log,pod_e snapshot. All runs pinned.
