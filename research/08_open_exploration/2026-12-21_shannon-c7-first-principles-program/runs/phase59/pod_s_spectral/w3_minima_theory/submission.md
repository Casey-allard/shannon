# W3 Phase-59 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-237, tree-6be26c8968d658d3). **Scope:** only `runs/phase59/pod_s_spectral/w3_minima_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Complete D/preimage structure

n21 from n18best=n9bestRphi²: D21(s)=1681+2c(sA)c(sB), s=(sA,sB)∈F7³×F7³,117649 shears; c(a)=preimage count of D9 syndrome under K1 rows. D independent of weights/Z.

**c distribution over343:** `39:2,41:3,42:4,43:6,44:10,45:4,46:8,47:4,48:8,51:2,52:4,53:10,54:4,55:14,56:22,57:22,58:26,59:28,60:54,61:20,62:24,63:20,64:44` (sum343; min39 max64; no other values).
**D distribution over117649 complete:** minD **4723** (39·39, count **4**); maxD **9873** (64·64,count1936); s0 D=**5043** (41²,count **9**); 268 distinct D values; sum counts117649. Full distribution in JSON. Examples: D4879=39·41 count12.

## 2. Symmetry/orbits

Exact **Z2×Z2**: independent negation of all difference coords blockA and/or blockB preserves D9base, weights, fA→−fA/fB→−fB and conditional C/Pnonzero/order; (sA,sB)∼(−sA,sB)∼(sA,−sB)∼(−sA,−sB), orbit≤4. Verified numerically minD shear sA=[4,1,0],sB=[3,6,0] vs negA: identical D4723,Rphi1.188393036420436,R2.746643468636,RJ.585722452586,Rfull−.165757772660.

Burnside Z2×Z2 orbits=(117649+343+343+1)/4=**29584**; global sign only58825. Block swap A↔B leaves D/target/Rfull invariant but R2/Rphi order-dependent, not generally symmetry. Other K1 coordinate automorphisms not classified; no larger quotient claimed.

## 3. Probes (not full scan)

All Z=7.832192218161:
- s0=(0,0): c41,41,D5043,R2.604154186392,Rphi**1.011856245252**,RJ.486510357364,Rfull−.013037673952.
- minD sA=[4,1,0],sB=[3,6,0]: c39,39,D4723,R2.746643468636,Rphi**1.188393036420**,RJ.585722452586,Rfull−.165757772660.
- sA=[4,1,0],sB=0: c39,41,D4879,R2.706812367712,Rphi**1.159846585729**,RJ.561405817173,Rfull−.081619436290.
- negA minD: exact same metrics as minD (symmetry check).

**Smaller D does NOT lower Rphi in probes:** minD/pair39,41 Rphi > s0; smaller D raises target/R2/Rphi, makes Rfull more negative. No monotone D→Rphi trend; D alone insufficient. s0 best among4 probes; full117649 Rphi scan not done; s0 global min unproven; whether other8 D5043 shears lower Rphi untested. No lower/counterexample found. s0 additive1.011856>D141⊕n9bestRphi .998936099358,D5781; even family-min not global additive record.

## 4. Bounds/certificate route

Rphi≥R2 pointwise; all probes positive. Rphi depends on actual syndrome group differences/row types, not cardinalities c/D; complete D counts do not determine Rphi. To certify s0 min need evaluate/bound29584 symmetry reps (full117649; ~3–6s/rep single-core at D~5–10k serial25–50h, parallel/optimized DP/branch-bound possible); block subfamilies s=(sA,0),s=(0,sB),s0 and other8 D5043 candidates need check. No structural lower bound linking D to Rphi; no all-n proof.

## Files

- `scripts/01_minima_structure.py` → `outputs/01_minima_structure.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict / gaps

**Verified:** D formula; c distribution39–64; complete D distribution268 values,min4723(4),max9873(1936),s0 D5043(9),sum117649; Z2×Z2 orbits29584; minD/pair39,41 Rphi>s0; negA exact equality. **Not verified:** full117649 Rphi scan; s0 global/family min; other8 D5043; no lower/counterexample. **Limits:** numeric; no all-n proof; no finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
