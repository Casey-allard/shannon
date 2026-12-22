# W3 Phase-65 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-255, tree-6be26c8968d658d3). **Scope:** only `runs/phase65/pod_s_spectral/w3_n15_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. n15 new product reproduced

K15 first4 D153v2 rows appended zeros + fifth [0^12|1,2,3]. rank5, first12=4,last3=1,MI0; zero columns0; column nonzero counts [1,1,1,1,1,2,3,2,3,1,1,1,1,1,1]; hitting 16806 nonzero bad0.
Product D15 D=153×3=459,Z4.349988393135; hist `{0:1,3:4,4:4,5:8,6:12,7:28,8:46,9:48,10:72,11:74,12:66,13:64,14:28,15:4}`.
Identity: **Rphi=.711578943243267**, **R2=.415317578067619**,RJ.333045778541273,Rfull−.063153469201550,Ea4.793284846562,target2.822586204905,Cfull.063327681705,gap=.296261365176.
EC=[.541818704,.556821183,.592125826,.550606318,.780160965,.974934587,1,.968896465,1,1,1,1,.587847183,1,1].
Elog sum3.237903782972; Ephi sum3.534165148148; gap per level sum.296261365176.
h=[.477686246,.469826130,.446872748,.482059988,.046571195,−.188853132,−.150012349,−.183226634,−.150012349,−.224778999,−.267277956,−.199766608,.452515361,−.150012349,−.150012349]; sum=Rphi; negative6–12,14,15 offset by positive1–5,13.

## 2. New vs old n15

| qty | old D141⊗H3 | **new n12new⊗H3** | new−old |
|---|---:|---:|---:|
| D |423|459|+36|
| Ea |4.576529395|4.793284847|+.216755452|
| target |2.694947025|2.822586205|+.127639180|
| Cfull |.065291306|.063327682|−.001963624|
| Elog sum |3.117787471|3.237903783|+.120116311|
| Ephi sum |3.416690996|3.534165148|+.117474152|
| R2 |.422840447|**.415317578**|−.007522869|
| **Rphi** |.721743971|**.711578943**|**−.010165028**|
| gap |.298903524|.296261365|−.002642159|
| RJ |.349594442|.333045779|−.016548663|
| Rfull |+.033949362|−.063153469|−.097102831|

**Mechanism:** additive product; old=D141perm+H3→new=D153v2+H3; n12 factor Rphi improves.010165,R2.007523. At n15 target+.127639>Ephi+.117474⇒Rphi−.010165; target+.127639>Elog+.120116⇒R2−.007523; gap−.002642. D larger459; H3 level13 positive h .452515 offsets negative14,15.

## 3. ORDER CORRECTION (supersedes Phase63 over-broad claim)

Tensor additivity Rphi/R2/RJ/Rfull/target/gap exact. **Only interleavings preserving relative coordinate order inside each factor are invariant** (conditional laws factor; moving/interleaving H3 while retaining D153v2's12 order gives same sums). **Arbitrary full15 permutations that reorder coordinates within the n12 factor are NOT symmetries**—D153v2 itself is nonproduct/order-sensitive, identity DP optimal. Our20 random full permutations: Rphi **.756958–1.047917** (all > identity.711579), R2 **.409057–.669603**; some lower R2 below identity (.409057<.415318) while raising Rphi. Identity best Rphi sampled; order remains Rphi/R2 tradeoff. Phase63 “any coordinate order invariant” was too broad; corrected in script/output/README.

## 4. Bounds/Iq

Rphi≥R2; gap.296261365 strict (equality iff all conditional laws uniform on support C=1/m). Phase54 b* margin additive **.610739894345>0** (=n12new.458254768+H3.152485126). Iq=**15.166342108796** (n12new12.018593493057+H3.3.147748615739), ratio **21.313647** within known range (max n12new21.4968); no universal Iq≤C Rphi. Rphi≤0 no candidate; negative tail offset; Rphi≤0⇒R2≤0; no all-n proof.

## 5. Guidance lower/counterexample

Phase63 w2 all2401 lower-left shears of n15 family no improvement (best s0) per task; general nonproduct perturbations/deeper anneal untested.
1. Improve **n12 factor**: product Rphi/R2 gain=factor gain; continue D153v2 mutation/anneal/hitting-repair; near-det6/8 or exact1; RREF/sign; order DP.
2. Nonproduct 15D perturbations: line placement/shear into first12, general rank5 hitting spaces, coupled twist; hitting check16806; local anneal. Old n15 shears raised Rphi; new general untested.
3. Product order: keep identity-like for Rphi; arbitrary order can lower R2 (min random .409057) at Rphi cost; target/D/Rfull invariant.
4. n15 .711579 vs n9 .429683 needs .281896 cut(39.62%); per-symbol n15 .047438596 vs n9 .047742532; n12 factor .046590690. No theorem forbids but no evidence; no Rphi≤0/all-n.

## Files

- `scripts/01_n15_structure.py` → `outputs/01_n15_structure.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict / gaps

**Reproduced:** n15new rank5,hitting16806 bad0,D459,Z4.349988393,Rphi.711578943243,R2.415317578068,RJ.333045778541,Rfull−.063153469202,Ea4.793284847,target2.822586205,gap.296261365; first12=4,last3=1,MI0. **vs old:** Rphi−.010165028,R2−.007522869,target+.127639>Ephi+.117474. **Order:** interleavings preserving factor order invariant; arbitrary perms reorder n12 factor and raise Rphi(.75696–1.04792), min random R2 .409057; Phase63 claim corrected. **Bounds:** Rphi≥R2;b* margin.610739894;Iq15.166342109 ratio21.313647; no Rphi≤0/all-n; n15 below n9 needs39.6% cut. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
