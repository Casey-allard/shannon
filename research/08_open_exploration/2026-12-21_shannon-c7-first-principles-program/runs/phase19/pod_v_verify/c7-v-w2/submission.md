# c7-v-w2 — Phase 19 submission: Bellman V=1 contraction false; arbitrary-V route equivalent to target; no R_full counterexample

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-128; tree-6be26c8968d658d3). **Target:** `runs/phase19/pod_e_entropy/` (Pod A absent; Pod S empty). **Machine-readable:** `submission.json` (7 entries, 6 doc issues).

## 0. Explicit answer
**No complete proof of Θ(C7); corridor unchanged; no unconditional Θ.** Three-step Bellman contraction **V≡1 fails** at positive-probability prefixes (worst M/T=1.6402238 at p1³ root x=(5,5,5); M=1, T=.609673, 7/125 prefixes weight .159147); H/H×H saturate ratio1; Hdef/uniform pass. A-operator bounds E Z/R_rep, B-operator bounds C_full/R_full; bare C-tower not R_full. Canonical W_A/W_B harmonic; scaled V=W/ρ^{remaining} gives T V=ρ³V exactly; normalized super-solution equivalence to E Z≤ρ^n or C_full≤ρ^n. No admissible strict V/ρ found; no actual SOS cert; no uniform proof. No R_full≤0/cycle violation; all tested positive; conditional only.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P19-V1-BELLMAN-CONTRACTION-FAILS | V=1 M_i≤T fails p1³1.640224 etc; H/H×H ratio1 saturation | **REFUTED** V=1 contraction (not R_full) |
| P19-A-B-OPERATOR-DISTINCTION | A→E Z/R_rep; B→C_full/R_full; values differ p2 etc | **VALID** |
| P19-CANONICAL-POTENTIAL-HARMONIC-EQUIVALENCE | W_A/W_B harmonic; scaled V equivalence target; no strict V/SOS cert | **VALID_FRAGMENT** |
| P19-NO-RFULL-COUNTEREXAMPLE-PATH-TESTS | pathwise>1 but expectation positive; nonproduct n6 Rfull .114899; no negative | **VALID_FRAGMENT** negative coverage |
| P19-NO-UNIFORM-PROOF-CONDITIONAL | no uniform proof R_full/R_rep≥cn; V=1 false; arbitrary V equivalent; conditional only | **CONDITIONAL/OPEN** |
| P19-ROOT-DOCS-AUDIT | roots honest; minor LP/SOS wording/n<3 convention/HxH count semantics; Pod A absent | **VALID_FRAGMENT** |
| P19-PRIOR-NO-SOLUTION-THETA | prior phase18 R_full valid/RJ valid; phase16/15/14/CE/Fourier/alpha/K1 unchanged | **PRIOR_ART** |

## 2. Receipts/exact facts
- V=1: H u1 M=C1=.5878471828,T=.5878471775 ratio1 all49 roots; H×H n6 ratio1 all windows/24010 prefixes; Hdef .918173,uniform .131395. Fails p1³ max1.6402238 7/125 weight .159147 root x=(5,5,5) M=1 prob .02738429; p1⊗p2 1.3587006(4/105,.10179); S62 1.4036412(8/62,.21414); S65 1.4186969(10/65,.25982); p*1.3229862(13/87,.36170); p2 two-step1.152098(x18/22,.08443); p1 n1 1.179327(x5,.301417); p1²1.390813; S20 1.174041; p1⁴1.6402238(112/2000; levels35/77); p2²1.327009; S20²1.302272; p1⁶1.640224(875); p1²⊗p2 1.505307. Weighted mean≤1; no negative; w4 c=0 p1 1.512>1; w5 PASS4/4; w1 16/w2 11/w4 13.
- A/B: E Z vs C_full p2 .6174995/.6129735,p1⊗p2 .438262418/.435050164,S62 .612103164/.606900915,S65 .594519690/.589799541,p* .652551313/.645978919; H/uniform/p1^k/H×H equal. A root→E Z/Rrep; B root→C_full/Rfull. Need B/equivalent potential for R_full.
- Canonical: W_A(u)=E[∏rem C|u] A-harmonic; W_B(u)=E[∏rem q_j|u]=Σ_suffixK² B-harmonic; V=W/ρ^{n−i} ⇒T V=ρ³V exact; terminal1; root≤1 iff W(root)≤ρ^n; super-solution equivalence derived. Csuf/Vprod tests: M/Csuf p1⊗p2 1.1257,S62 1.2671,S65 1.4334,p*1.4038,p1⁴2.7422,p2²2.217/1.849,S20²2.082/1.712; Vprod ratio1. No strict V/ρ; no SOS/poly cert; "circular" rhetorical.
- Paths: C-path H1,H×H1,Hdef .91817,uniform .13140,p1³1.64022,p1⊗p2 1.48765,p2 1.26144,p*1.32299,S62 1.40364,S65 1.41870,S201.20894,nonproduct n6 .8H×H+.2H2×H2 1.74768; K-path H1.26776,Hdef1.20261,H×H1.60722,nonproduct2.54648,p1³1.64022,p1⊗p2 1.454,p*1.32299,S62 1.40364,S65 1.41870,S201.20154,p2 1.23291,uniform .29247. Root expectation saturation H/H×H; p1³ root mean .357514<T ratio.5864, repeated expected .5864^m→0,R_full=m*.615>0; nonproduct mixture R_full=.11489899>0,C_full=.26667963,Λ=.34156475; all tested Rfull positive H min .08125121,H×H .16250242; no negative.
- Conditional only: uniform R_full/R_rep≥cn ⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ via phase7; H c=.027083737⇒β=.022583; all unproved; no unconditional Θ; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 open.
- Root honest; minor: LP/SOS "circular" rhetorical/no SOS cert; n<3 normalization root bl=min (p1 1.179327,p2 1.152098 fail) vs w3 padded3 (p1 1.164,p2 .9436 pass); don't mix; HxH prefix count 24010 w1 semantics; Pod A absent/Pod S empty. Prior phase18 R_full valid on H−L/RJ valid≤R2 positive tested min H .08125121; phase16 E Z identity false actual Rrep positive tested; phase15 support refuted global H×H; phase14 Rφ/R2; CE/Fourier refuted; finite alpha closures; α(C7⁴)=108 never upper.

Deliverables: README.md, submission.json, submission.md, scripts/230+carried, outputs/phase19_poll.log,pod_e_snapshot_final.json. All runs pinned.
