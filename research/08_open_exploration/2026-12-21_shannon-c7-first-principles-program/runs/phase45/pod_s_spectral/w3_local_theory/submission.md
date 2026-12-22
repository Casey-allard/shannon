# W3 Phase-45 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-204, tree-6be26c8968d658d3). **Scope:** only `runs/phase45/pod_s_spectral/w3_local_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Witness reproduced

K12 rows [[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]]. Independent D-group extension: D3∩L⊥={0,±v},v=(1,1,6), weight u^3; D12(s) groups by f_d=d·K9* functional. For s=[4,2,2]: **D149,Z3.241831803465,E[a]3.843092805525,target2.263053643645,Cfull.111023022267,R2=.040428933615,Rphi=.661998980405,RJ=−.003234735524,Rfull=−.065035952278**. Matches Phase44. R2<2a=.043910864451 by **.003481930836 (7.93%)**; R2/Rphi positive; RJ/Rfull negative allowed.

K9gap alone D33,R2=.125286163881,Rphi=.483797849567,RJ=.108207721679,Rfull=.129422322167. H3 D3,R2=.081251211089,Rphi=.152490662954. Split product K9gap⊗H3: D99,Z3.241831803465,R2=.206537374969,Rphi=.636288512521,RJ=.189458933,Rfull=.210673533.

## 2. Shear effect: D/weight/target/EC/MI

- D 99→**149**; hist witness {0:1,3:4,4:2,5:6,6:10,7:12,8:30,9:38,10:30,11:14,12:2} vs split {0:1,3:6,4:2,5:4,6:14,7:8,8:16,9:16,10:8,11:16,12:8}; Z total unchanged3.2418318035 at u1 but E[a]3.84309 vs split≈3.299; target1.942591→2.263054 (+.320462).
- EC witness [.623792649,.760238051,.570762776,.828811842,.917331230,.821129504,.617637758,1,1,1,1,1]; split [.665230240,.835271315,.617637758,1,1,1,.587847183,1,1,.587847183,1,1]. Witness nondegenerate only first7 levels, last5 EC1. Elog witness=2.303482577 vs split2.149128855 (+.154353722); target gain larger, net R2 drops .166108441; Rphi rises .636288513→.661998980 (+.025710467). R2 vs Rphi tradeoff.
- MI first9|last3: rankK_A=3,rankK_B=2,k4 ⇒ **I=(3+2−4)ln7=ln7=1.945910149**; split product rankB1 would MI0. Shear adds second last3 direction, entangles blocks; not tensor factorable under9|3; D not product(33×3=99 vs149).

## 3. All343 effective shears

For fixed K9gap,L, D12 depends only on effective s∈K9*=F7³; all343 scanned exactly:
- **min R2=.040428933615 at s=[4,2,2] and −s=[3,5,5]** (tie/sign symmetry). Next best **.081180668174** (s=[2,0,4]/−s, D147), nearly double.
- All26 single-coordinate neighbors of s422 have R2≥**.162232814684**; s422 is a sharp isolated discrete local/global min in full343 family (fixed K,L,order).
- Rphi min over343 at different **s=[2,3,3]**: Rphi=.609059909037,R2=.200699885389,D151. s422 Rphi=.661999 high; Rphi optimization sacrifices R2.
- s422 D149 not maximal (minphi D151); low R2 is coupled target/prefix-EC alignment, not simply D size.

## 4. Coordinate order effects

D/target/Rfull invariant; R2/Rphi prefix-order dependent. 500 random permutations of D149: original order R2=.040428934 vs best random **.193010663** (perm [0,6,1,3,9,11,7,2,10,5,4,8],Rphi.616451); no lower R2 in sample. Min random Rphi **.609757435** at perm[1,6,3,2,9,11,7,5,0,10,4,8] with R2=.270222536. Original order highly R2-favorable, not Rphi-optimized.

## 5. Local directions for w1/w2/w4

1. s422 is global min over all343 shears for K9gap+L/order; single s moves worse; improve via changing K9 base (w1 tested5 bases; only n9gap beats2a), changing L among8 hitting lines, other shear φ/L structures, block-triangular/general r>1 rank4 constructions, or coordinate order.
2. K9 base local mutations/GL2/order perms; n12 block-triangular twists K6→K6 or r2/r3/r4 graphs; general non-block spaces.
3. Tradeoff Rphi-min s233/.60906 or order .60976 at R2 .200–.270; R2 record .04043 not Rphi-optimized.
4. Entangled witness refutes semigroup lower bound2a; local aim push toward b=.00629; no proof.

## 6. Limits

Float64; no interval/exact cert; no all-n proof; only K9gap×L shear family exhausted; non-block/general n12 open; R2/Rphi positive no≤0, no drop below b. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.

## Files

- `scripts/01_witness_structure.py` → `outputs/01_witness_structure.json`
- `README.md`, `submission.md`, `submission.json`

## Verdict / gaps

**Verified:** witness D149,Z3.2418318035,R2=.040428933615<R2 2a by.003481930836,Rphi.661998980,RJ−.003234736,Rfull−.065035952; D hist,target,EC. **New:** MI9|3=ln7,rankB2; D99→149,target+.32046,Elog+.15435,Rphi+.02571; s422/−s global R2 min over343,next.08118,neighbor min.16223; Rphi min s233.60906; original order best sampled R2 vs.1930; min sampled Rphi.60976. **Open:** improve below.04043 other K/L/general; Rphi tradeoff; all-n proof. No finite-only Θ claim.
