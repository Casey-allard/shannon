# c7-v-w2 — Phase 14 submission: sequential full-row entropy / scalar collision bound audit

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-114; tree-6be26c8968d658d3). **Target:** `runs/phase14/pod_e_entropy/`. **Machine-readable:** `submission.json` (7 entries, 7 doc issues).

## 0. Explicit answer
**No complete proof of Θ(C7).** Sequential chain rule and exact φ(C) collision bound are valid; **all tested candidates have Rφ>0, minimum +.15249066 at H n3 u1 (c=.05083022)**; H×H +.30498132=2H, H^{⊗m}=m*.15249066, uniform positive, no Rφ≤0 found. **Uniform proof of Rφ≥c n or R2≥c₂ n is missing/unproved; no certified-global negative counterexample; conditional TRMI/Θ only; corridor unchanged.** Root Pod E honest; w4 S65 outlier flagged/excluded; w2/w4 transient artifacts corrected before final.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P14-SEQUENTIAL-CHAIN-AND-PHI-VALID | q_i/chain rule H−L=ΣEH−target; exact φ(C) enumeration/bounds | **VALID** (identities/enumeration; independent receipt151) |
| P14-RPHI-PILOT-POSITIVE-SCALING | pilot all positive min H u1 .15249066; H×H 2H; H^m=m*.15249066; Rφ/R2 additive | **VALID_FRAGMENT** (lab positive + valid tensor additivity) |
| P14-WIDER-CANDIDATES-POSITIVE-NEGATIVE-COVERAGE | w2 76/w4 21 all positive; S62 .40748063,S65 .43965000,p* .48309750,S20 .35922273; w4 S65 outlier .42944103 | **VALID_FRAGMENT** (negative coverage only) |
| P14-UNIFORM-POSITIVITY-OPEN-CONDITIONAL | no proof Rφ≥cn/R2≥c₂n; 1−C fails H −.037884; pointwise impossible; conditional TRMI/Θ | **CONDITIONAL/OPEN** |
| P14-SOLVER-ARTIFACT-AND-OUTLIER-AUDIT | w2 transient wrong values fixed; w4 transient huge Eφ fixed; w4 S65 outlier; w5 PASS6/6 | **VALID_FRAGMENT** (artifact audit) |
| P14-ROOT-DOCS-AUDIT | root honest tested-positive/unproved; flags S65 outlier; no overclaim; minor quantifier/w3 docs | **VALID_FRAGMENT** |
| P14-PRIOR-NO-SOLUTION | no Θ proof; prior conditional/CE/Fourier/alpha finite status unchanged | **PRIOR_ART** |

## 2. Receipts/exact facts
- My independent `outputs/151_seq_phi_pilot.txt`: p1 Rφ+.3279569322,Eφ.4658174298,target.1378604976,EH.4662363948; p2+.4316853509,Eφ.6602042092,EH.6765293462, target.2285188583; p1²+.6559138644; p1³+.9838707966; p1⊗p2+.7596422831; H u1+.1524906630,Eφ.6025277100,target.4500370470,EH.7440716824,gap.2940346354; H .6+.1972984574; uniform n1/2/3 +.7399328911/+1.4798657822/+2.2197986732. Matches lead/w1/w2/w4/w5; w5 PASS6/6.
- φ enumeration: φ(1/7)=ln7,φ(.2)=ln5,φ(.3)=1.253510916,φ(.5)=ln2,φ(.8)=.352126806,φ(1)=0; two-valued minimizer formula S=sqrt((mC−1)/(k(m−k))),a=(1−kS)/m,b=a+S,a≥0; bounds φ≥−lnC≥1−C.
- Tensor additivity: H×H Eφ1.20505542,target.90007410,Rφ+.30498132=2×.15249066,EH1.48814336,gap.58806927,loss.28308794; H³+.45747199; p1⁴+1.31182773,p1⁵+1.63978465,p1⁶+1.96774159; p2²+.86337070,p2³+1.295056;p1²⊗p2+1.08759921;p1²⊗p2²+1.51928456;H⊗p1+.48044759; uniform nR=n*.739932891.
- Wider: S62+.40748063(Eφ.66529914,target.25781851,EH.67685482); S65 correct+.43965000(Eφ.70813756,target.26848756,EH.71848292,H3.998574844,m.02876547253; w1/w2/w3/w5); p*+.48309750; n2 S20 .6+.35922273; S20²+.71844545; branchA+.32912720; K⊥n4+.94504581. w4 S65 outlier Rφ.42944103,Eφ.69711558,H3.992366,m.02877044561; do not cite. w2 final total76 any_R_le_0=False min .15249066; w4 21 all positive. s=.6 S62/S65/p*/S20 local KKT non-global; u1 face LP/mixtures global; all positive evidence only.
- R2: H u1 .08125121 min,c₂=.02708374; p1 .263963,p2 .311469,p1³ .791889,p1⊗p2 .575432,H .6 .166621,uniform n1/2/3 .703599/1.407199/2.110798,S62 .287901,S65 .315645,p* .343801,n2S20 .262098; all positive.
- 1−C bound H: Σ(1−E C_i)=.412153<target .450037 margin−.037884. H E_C=[.587847,1,1], Eφ/EH [.602528,0,0]/[.744072,0,0]; support≤3,C_i≥1/3,C_i can1; pointwise impossible; no uniform proof.
- Conditional: Rφ≥cn⇒Δ≥c⇒TRMI(c/lnθ)>0⇒conditional Θ<θ via phase7; H c→β=.04239,c₂→β=.02258; no unconditional Θ; K1 gap .000491897; p*,n2 s<1,n4 open.
- Artifacts: w2 transient17:26:27 wrong n≥2 (p2 EH.643309,Eφ.627725,R.399206; uniform n2 .8112) corrected17:26:45 final matches pilot; w4 transient huge Eφ corrected before final; w4 S65 outlier flagged root; w5 PASS6/6; w3 no README/submission; w2 README min per n n2 S20 .35922 is local non-global, global u1 min p2 .431685. Root honest unproved/no overclaim; no other pod entropy claims.

Deliverables: README.md, submission.json, submission.md, scripts/150,160+carried, outputs/151 receipt,poll log,pod_e snapshot. All runs pinned.
