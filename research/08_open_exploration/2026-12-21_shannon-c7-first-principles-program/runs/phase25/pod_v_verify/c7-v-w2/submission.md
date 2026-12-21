# c7-v-w2 — Phase 25 submission: slice-face claim FALSE at H/p2; no X-slice identity; naive induction fails; no amortized potential

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-145; tree-6be26c8968d658d3). **Target:** `runs/phase25/pod_e_entropy/`. **Machine-readable:** `submission.json` (7 entries, 6 doc issues).

## 0. Explicit answer
**No complete proof of Θ(C7); corridor unchanged; no unconditional Θ.** Slice-face claim **FALSE** at H/p2/nonproducts: H all7 slices line-uniform nonface crystals R_J=0 energy1/7 vsθ^-2; p2 all7 nonface max slice RJ .399924; S62/S65/p* 0/7 face; H×H slices nonface. Entropy chain rule exact but suffix conditional row-weighted Y-slice not normalized X-slice; no X-slice identity; weighted X-slice below parent. Naive slicing induction gaps negative; candidate R_J≥ΣwRJslice held all10 but insufficient; B1 mixing negative at H; no positive amortized potential/all-n proof; no counterexample; conditional only. w2 slice quantitative values wrong vs w3/w4/w5 authoritative; root notes; doc range/deficit typos.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P25-SLICE-FACE-FALSE | H/p2/S62/S65/p*/H×H slices nonface; H line crystals RJ=R2=Rphi=0 energy1/7 vsθ^-2; products/uniform face | **REFUTED** slice-face claim |
| P25-W2-SLICE-QUANT-WRONG-W3W4-AUTHORITATIVE | w2 p2 slice RJ [.162995,.051377,.349567] weighted .110084 vs w3/w4/w5 [.185725,.041478,.399924] weighted .120482; w2 qualitative candidate only | **REFUTED** w2 p2 quant; w3/w4 authoritative |
| P25-ENTROPY-CHAIN-NO-XSLICE-IDENTITY | chain rule exact but suffix conditional row-weighted Y-slice; no X-slice identity; weighted X-slice below parent | **VALID** |
| P25-NAIVE-SLICING-INDUCTION-FAILS-NO-AMORTIZED | naive gaps negative p2 −.0730,H −.3000,S62 −.1041 etc; candidate inequality insufficient; B1 mixing negative; no positive potential | **VALID_FRAGMENT** obstruction |
| P25-NO-ALLN-AMORTIZED-PROOF-CONDITIONAL | no all-n slicing/amortized proof; nonface zero-gap slices; H×H/H^m block correction needed; no counterexample; conditional only | **CONDITIONAL/OPEN** |
| P25-ROOT-DOCS-AUDIT-DEFICIT-TYPO | root honest; POD_REPORT/BLOCKER p2 slice range .34957 stale (actual .399924); H^m deficit vs cH(3m−1) not 3m−2; w2 quant stale | **VALID_FRAGMENT** |
| P25-PRIOR-NO-SOLUTION-THETA | prior phase24 B1 min .17032/no proof; phase23 exact p2; phase22 B2/K2; phase21 Handelman numeric only; cH stands; no Θ | **PRIOR_ART** |

## 2. Receipts/exact facts
- Receipt340: w4 H n3 all7 weight1/7 faceFalse energy .142857 RJ0 support7; p2 all7 faceFalse energies .44792–.679936 RJ [.185725,0,.041478,.041478,0,.185725,.399924]; w2 old p2 slice list [.162995,0,.051377,.051377,0,.162995,.349567],weighted .1100835389; w3/w4 weighted .120482; H^m m2/3/4 actual .081251/.162502/.243754; cH*(3m−1)=.135419/.216670/.297921; deficit .054167 constant; vs cH*(3m−2) would cH.
- H n3 slices line-uniform nonface crystals q diagonal C_i=1,E[a]=0,target0,RJ=R2=Rphi0; energy1/7=.142857 vsθ^-2=.090852 residual .052005; H parent RJ .08125121,Rphi .15249066 gap entirely mixing/first-level. p2 slices support2–4; S62/S65/p* 0/7 face residual .200/.167/.237; Hdef/S20 nonface; H×H nonface energy excess .001424,slice RJ .08125121. Face p1²→p1 5/5,p1³→p1²,p1⊗p2 first→p2 5/5,last nonface,uniform n3→n2 7/7; w1 34/97 face.
- Chain rule residual≤6.66e−16; suffix conditional ∝p_{y,z}W(x_suf,z), not X-slice. Weighted X-slice RJ p2 .120482/.234697 Δ.114215;S62 .134870/.210745 Δ.075874;S65 .146831/.232442 Δ.085611;p* .167577/.252734 Δ.085157;H0/.081251 Δ.081251;uniform1.407199/2.110798 Δ.703599.
- Naive gaps p2 −.073006,H −.300025,S62 −.104051,S65 −.103813,p* −.032707,Hdef −.308208,S20 −.052540; target residual p2 .035827,H .300025,S62 .076366,S65 .073607,p* .020202,Hdef .308208,S20 .020645; H energy excess .052 vs .300; candidate RJ≥ΣwRJslice held all10, corrected weighted surpluses p2 .114215,H .081251,uniform .703599,S62 .075874,S65 .085611,p* .085157; B1 H −.037884 vs slices0; B2 .047051; no positive amortized potential.
- No all-n slicing/amortized proof; missing global mixing inequality/potential; no invalid support-EL; no counterexample; all parent positives/slice RJ≥0; conditional only β≈.02258; no unconditional Θ; K1 .092765173 gap .000491897; p*,n2 s<1,n4 open.
- Root honest; POD_REPORT/BLOCKER stale p2 range .34957 should .399924; H^m deficit target cH(3m−1) not3m−2; w2 quant wrong/root notes authoritative; no proof overclaim. Prior phase24 B1 min .1703205 etc; phase23 exact p2; phase22 B2/K2; phase21 numeric Handelman; phase20 cH; alpha108 never upper.

Deliverables: README.md, submission.json, submission.md, scripts/350+carried, outputs/340 receipt,poll log,pod_e snapshot. All runs pinned.
