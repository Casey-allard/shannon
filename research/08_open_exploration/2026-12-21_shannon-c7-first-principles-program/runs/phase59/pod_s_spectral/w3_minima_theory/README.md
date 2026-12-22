# Pod S / W3 Phase 59 — n21 n9bestRphi² shear family: preimage counts, D distribution, symmetry orbits and probes

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-237, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase59/pod_s_spectral/w3_minima_theory/` only |
| status | phase-59 complete structurally; c(s) distribution/preimage counts, D distribution all117649, Z2×Z2 symmetry orbits29584; probes: s0 Rphi1.0118562,D5043; minD pair39,39 D4723 Rphi1.188393>s0; pair39,41 D4879 Rphi1.159847>s0; symmetry negA exact match; **no lower/counterexample found; full117649 Rphi scan not done, s0 global min not proven** |

## 0. Family / D formula

K18=n9bestRphi⊗n9bestRphi (K1 rows [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]); n21=18+3 shear with L=(1,2,3), v=(1,1,6), D3∩L⊥={0,±v} weightu³; s=(sA,sB)∈F7³×F7³, **117649 shears**:
\[
D21(s)=D18_{\rm base}\cup\{(d_{18},+v):f(d_{18})=-s\}\cup\{(d_{18},-v):f(d_{18})=s\},
\]
D18base=K18⊥∩D18 = D9base×D9base size41·41=1681; f=(fA,fB), fA=d9a·K1 rows,fB=d9b·K1 rows. Therefore
\[
\boxed{D21(s)=1681+2\,c(s_A)c(s_B)}
\]
where c(a)=#\{d9∈{0,±1}⁹:d9·K1 rows=a\} (preimage count of D9 syndrome). D is independent of weights/Z.

## 1. c distribution and D distribution (complete counts)

c over343 syndrome values (full JSON):
`39:2, 41:3, 42:4, 43:6, 44:10, 45:4, 46:8, 47:4, 48:8, 51:2, 52:4, 53:10, 54:4, 55:14, 56:22, 57:22, 58:26, 59:28, 60:54, 61:20, 62:24, 63:20, 64:44`.
Sum=343; min39,max64; no c values outside this list (no 40,49,50 etc).

Product cAcB over all117649 pairs; D=1681+2product. Summary:
* **min D=4723** (product1521=39·39): count **4** shears (2 c39 values each side:2×2).
* **max D=9873** (product4096=64·64): count **1936** (44×44).
* D0=**5043** (product1681=41²): count **9** (3×3); s0 is one.
* 268 distinct D values; full D count distribution in JSON; sum counts=117649 (completeness check).
* Counts are symmetric in A/B; product distribution multiplicities; e.g. D=4879 (39·41=1599):2·2·3=12 etc.

## 2. Symmetries / equivalence classes

* **Exact Z2×Z2 sign-flip symmetry:** independent negation of all difference coordinates in block A and/or block B maps D9base product to itself, preserves the allowed alphabet/weights, fA→−fA (or fB→−fB), and conditional probabilities/order unchanged (symbols +↔− relabelled, C and Pnonzero same). Thus
\((s_A,s_B)\sim(-s_A,s_B)\sim(s_A,-s_B)\sim(-s_A,-s_B)\), **orbit size up to4**. Verified numerically: minD shear (sA=[4,1,0],sB=[3,6,0]) and negA shear ([3,6,0],[3,6,0]) give identical D=4723,Rphi=1.188393036420436,R2=.746643468636,RJ=.585722452586,Rfull=−.165757772660.
* Burnside: number orbits under Z2×Z2 = (117649 + Fix(negA)+Fix(negB)+Fix(both))/4 = (117649+343+343+1)/4 = **29584**. Global sign alone gives58825 orbits. Full scan can reduce to≤29584 reps by this exact symmetry.
* Block swap A↔B: D and target/Rfull invariant (D symmetric, difference set product), but **R2/Rphi are coordinate-order dependent**; swapping first9/second9 blocks changes prefix order, so not generally an Rphi symmetry. No proof/assumption of block-swap invariance.
* Coordinate signed automorphisms of K1 beyond blockwise negation not fully classified; any that preserve order could reduce further; not used. No other quotient claimed.

## 3. Metric probes (selected; not full scan)

Using trie metrics over built D21(s) (Z all7.832192218161):

| s | cA,cB | D | R2 | Rphi | RJ | Rfull |
|---|---|---:|---:|---:|---:|---:|
| s0=0,0 |41,41|5043|.604154186392|**1.011856245252**|.486510357364|−.013037673952|
| minD sA=[4,1,0],sB=[3,6,0] |39,39|4723|.746643468636|**1.188393036420**|.585722452586|−.165757772660|
| mix sA=[4,1,0],sB=0 |39,41|4879|.706812367712|**1.159846585729**|.561405817173|−.081619436290|
| negA minD |39,39|4723|.746643468636|**1.188393036420**|.585722452586|−.165757772660|

* **Smaller D does NOT lower Rphi in these probes:** minD4723 Rphi1.18839, D4879 Rphi1.15985 both > s0 D5043 Rphi1.01186; smaller D raises target/R2/Rphi and makes Rfull more negative. D↔Rphi trend not monotone/negative; D alone cannot certify/refute.
* s0 best among4 probes; known context (w5 audit): Phase53 w1 sampled3354/117649 a different family?; no full117649 n21 shear enumeration/metrics available; **s0 remains unproven global min in this family** and no lower/counterexample found by us.
* s0 additive Rphi=1.011856245252>D141⊕n9bestRphi additive .998936099358 (D5781), so even if s0 minimized this family it is not global n21 additive record; candidate lower than1.0118 must be<.998936 etc.

## 4. Lower bounds / proof/certificate route

* Rphi≥R2 pointwise (φ≥−lnC); all probes Rphi>R2, positive. No structural bound linking Rphi to D/c values; Rphi depends on actual syndrome-group differences/row types, not only cardinalities.
* Complete D/classes counts don't determine Rphi; to prove s0 min within family one must evaluate/ bound all shear orbits. Certificate route: enumerate117649 s via D formula/groups; symmetry reduce to29584 reps; for each compute Z (same), target/EC/R2/Rphi; high cost (~3–6s/rep single-core for D~5–10k, ~25–50h serial) but parallel/optimized DP or branch-and-bound with lower bounds. Could use Phase54 lower bound b* margin but it is universal positive not useful to distinguish; exploit row-type/trie precomputation and group factors.
* Block-diagonal subfamilies: s=(sA,0) (343), s=(0,sB), s=(0,0); our pair39,41 (sB=0) Rphi1.1598; s0 among9 D5043 candidates need check whether any of other8 have lower Rphi; untested. Other n21 families product D141⊕n9bestRphi .9989361,D5781 remain better additive; full scans of those open.
* No all-n proof; no finite-only Θ claim.

## 5. Files

* `scripts/01_minima_structure.py` → `outputs/01_minima_structure.json` — K1 c distribution, product/D distribution all117649, examples by D, orbit counts, selected D21(s) probes and exact symmetry check.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Verified:** D21(s)=1681+2c(sA)c(sB); c distribution39–64; D distribution268 values,min4723(4 shears),max9873(1936),s0 D5043(9 candidates),sum117649; Z2×Z2 symmetry orbits29584; minD and pair39,41 Rphi >s0; negA exact equal metrics. **Not verified:** full117649 Rphi scan; whether s0 global min/min among9 D5043; no lower/counterexample found; no structural lower bound on Rphi from D/counts. **Limits:** numeric floats; no all-n proof; no finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
