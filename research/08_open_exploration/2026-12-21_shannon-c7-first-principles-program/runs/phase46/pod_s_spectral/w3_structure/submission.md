# W3 Phase-46 submission to `c7-pod-s` — URGENT VALID n12 R2<0 WITNESS

**Worker:** `c7-s-w3` (task-207, tree-6be26c8968d658d3). **Scope:** only `runs/phase46/pod_s_spectral/w3_structure/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## URGENT MAIN RESULT: valid rank4 hitting crystal with R2<0 at n12

\[
K12_{\rm neg}=\begin{pmatrix}
4&5&0&5&2&1&1&3&4&4&0&0\\
5&3&4&5&5&6&5&3&1&2&0&0\\
0&0&0&0&0&0&1&2&3&2&0&0\\
0&0&0&0&0&0&5&5&0&1&2&3
\end{pmatrix}
\]
(row3 = 5e6+5e7+L; obtained from D171 by adding a second 5 at 0-index k=7.)

Independent direct checks (own 3^12 D enumeration + `p36.stats` evaluator):
- rank mod7=**4**; all2400 nonzero coefficient vectors checked, **hitting bad=0**.
- D=**149**,Z=**3.241831803464918**,weight_hist `{0:1,3:2,4:6,5:6,6:6,7:20,8:26,9:34,10:32,11:14,12:2}`;
- E[a]=**3.93151689969175**,target=**2.315123286148564**,Cfull=**.1087244940081951**;
- **R2=−.0123149022747651 < 0**; Rphi=**.658238108060678 >0**; RJ=−.053207557048811; Rfull=−.096185111771239; H−L12=1.176138541>0.
- EC=[.619099591,.755359142,.568525443,.896602162,.807790870,.745963071,.725074309,1,1,1,1,1]; Elog=2.302808384; Ephi=2.973361394.

This is a genuine P12 hitting crystal/uniform K12⊥ and **refutes R2 positivity at n12**. Rphi remains positive; not an Rphi counterexample; no all-n Theta claim.

## D171 reproduced

Rows r0=(4,5,0,5,2,1,1,3,4,4,0,0),r1=(5,3,4,5,5,6,5,3,1,2,0,0),r2=(0,0,0,0,0,0,1,2,3,2,0,0),r3=(0,0,0,0,0,0,5,0,0,1,2,3): rank4,hitting2400 bad0,D=171,Z=3.241831803464918,hist `{0:1,3:2,4:4,5:8,6:6,7:14,8:36,9:50,10:38,11:12}`,E[a]4.128111492897,target2.430890490582,Cfull.107508399069,R2=**.0132830642853**,Rphi=**.638258822395**,RJ−.059821711058,Rfull−.200704186987. EC=[.610108659,.736183350,.556482509,.877068779,.858232831,.821753513,.653111651,1,1,1,.924794925,1]. Matches.

**Relation to Phase44 witness:** swap 0-index coords3↔4 gives rows0–2 as swapped K9gap; last3 shear s=[4,2,2] unchanged. Pure shear+swap row3=(0^9|1,2,3): D149,R2=.019390791170,Rphi=.647015195134,RJ−.020930932167. Then edit row3 [3,6]=5 makes row3=**5e6+L** with e6 in first9, not last3: no 9+3 shear extension; first9 projection rank3→4, graph over span(K9',e6), MI(9|3) ln7→**2ln7**.

## Why edit lowers R2

pure shear+swap → D171 → double negative:
- D149→171→149; Z unchanged3.2418318035.
- E[a]3.84309→4.12811→3.93152; target2.26305→2.43089→2.31512.
- Elog total2.28244→2.44417→2.30281.
- R2 .0193908→**.0132831**→**−.0123149**; Rphi .6470152→.6382588→.6582381; RJ−.020931→−.059822→−.053208; Rfull−.065036→−.200704→−.096185.
Single 5e6 edit raises D/target/Elog, target slightly more → R2−.006108 and Rphi slightly lower. Adding5e7 drops D, E[a]−.1966,target−.1158,Elog−.1414; target falls less than Elog →R2 crosses0 negative; Rphi rises.

Block ranks: D171 and double: rankK4,rank first9=4,rank last3=2 ⇒ MI=(4+2−4)ln7=**2ln7**. Pure swapped base rankA3,rankB2 ⇒MI=ln7. Hist D171 vs double above.

## Local sensitivity (hitting-filtered)

- All54 row3=a e_j+L (a=1..6,j=0..8), rows0–2 fixed: **only a=5,j=6 (D171) is hitting-valid**. Raw lower candidates invalid: a5j4 raw R2−.000734,D179 but hitting_bad12; a5j2 raw.011331,bad2; a5j3 .011487,bad8; a2j8 .014626,bad2. D171 unique valid local optimum in single-entry family.
- Add second b e_k to D171 (k≠6,b=1..6,48 candidates): **only b=5,k=7 is hitting-valid**, and it is the negative-R2 D149 witness above. Other raw low R2 invalid: b2k4 .005190,bad10; b2k8 .007648,bad2; b5k4 .008823,bad12. Hitting constraint extremely sharp; valid double unique.
- Rphi minima raw may be invalid; valid D171 Rphi .63826, valid double .65824; both >known n12 Rphi best .573899.

## Candidate next moves for w1/w2/w4

1. Take K12_neg as new base: third entry additions c e_l (l≠6,7), vary a,b,j,k; vary L among8 hitting lines; coordinate swaps/orders; other K9 bases/shear families; block-triangular/general n12.
2. **Tensor powers:** K12_neg⊗K12_neg has R2=2R2_neg≈−.0246298,Rphi=2×.658238 positive; product hitting and P18; immediate verify at n18/n21 (K12_neg powers), no saturation guarantee.
3. Target Rphi now: R2 negative but Rphi positive; seek Rphi≤0; Rphi at product positive.
4. No all-n/uniform proof; negative R2 finite counterexample refutes R2 positivity only.

## Files

- `scripts/01_d171_structure.py` → `outputs/01_d171_structure.json`
- `scripts/02_counterexample_validate.py` → `outputs/02_counterexample.json` (direct validated negative witness)
- `README.md`, `submission.md`, `submission.json`

## Verdict / gaps

**Reproduced D171**; **NEW valid n12 negative-R2 counterexample K12_neg rank4,hitting2400 bad0,D149,R2=−.012314902275<0,Rphi=.658238>0,RJ−.053208,Rfull−.096185**. D171 unique valid single entry; negative double unique valid addition. R2 positivity refuted at n12; Rphi remains positive; no all-n proof; no finite-only Theta claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
