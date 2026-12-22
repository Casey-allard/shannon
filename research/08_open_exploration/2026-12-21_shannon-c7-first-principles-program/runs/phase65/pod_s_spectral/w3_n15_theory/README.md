# Pod S / W3 Phase 65 — structure/theory of new n15 product n12new⊕L3 .711578943243 vs old .721743971163; order correction, bounds, guidance

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-255, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase65/pod_s_spectral/w3_n15_theory/` only |
| status | phase-65 complete; n15 new product reproduced D459,Z4.349988393,rank5,first12=4,last3=1,MI0,hitting16806 bad0,Rphi .711578943243,R2 .415317578068,RJ .333045778541,Rfull−.063153469202,Ea4.793284847,target2.822586205,Cfull.063327681705; improvement old .010165027920; **order correction:** only interleavings preserving internal factor order are invariant; arbitrary permutations reordering n12 factor change Rphi/R2 (random20 all Rphi>.75696; min randomR2 .409057); identity best sampled Rphi; no new lower; no Rphi≤0; no all-n proof |

## 0. New n15 product reproduced

K15 block rows: first4 D153v2 rows with appended zero last3; fifth row [0¹²|1,2,3]. rank5; first12 rank4, last3 rank1, k5 ⇒ MI(12|3)=0; zero columns0; column nonzero counts [1,1,1,1,1,2,3,2,3,1,1,1,1,1,1]. Hitting: 7^5−1=16806 nonzero c, **bad0**.

Direct product D15: D=153×3=**459**, Z=**4.349988393135**, weight hist `{0:1,3:4,4:4,5:8,6:12,7:28,8:46,9:48,10:72,11:74,12:66,13:64,14:28,15:4}`. Identity order:
* **Rphi=.711578943243267** (task .7115789432432673), **R2=.415317578067619**, RJ=.333045778541273, Rfull=−.063153469201550
* E[a]=4.793284846562, target=2.822586204905, Cfull=.063327681705, **gap Rphi−R2=.296261365176**.
* EC=[.541818704,.556821183,.592125826,.550606318,.780160965,.974934587,1,.968896465,1,1,1,1,.587847183,1,1].
* Elog=[.612823828,.585664409,.527967371,.605092252,.300636481,.032800042,0,.041631142,0,0,0,0,.531288258,0,0] sum=3.237903782972.
* Ephi=[.650725118,.635161723,.596885097,.655298229,.312842554,.036573213,0,.044151505,0,0,0,0,.602527710,0,0] sum=3.534165148148.
* Per-level gap Eφ−E(−lnC)=[.037901290,.049497314,.068917727,.050205976,.012206073,.003773172,0,.002520363,0,0,0,0,.071239452,0,0], sum=.296261365176.
* h=Eφ−Epnz L=[.477686246,.469826130,.446872748,.482059988,.046571195,−.188853132,−.150012349,−.183226634,−.150012349,−.224778999,−.267277956,−.199766608,.452515361,−.150012349,−.150012349]; sum=Rphi. Negative levels6–12 and14,15; positive levels1–5,13.

## 1. New vs old n15 / mechanism

| qty | old D141perm⊗H3 | **new n12new⊗H3** | new−old |
|---|---:|---:|---:|
| D |423|**459**|+36|
| E[a] |4.576529395|**4.793284847**|+.216755452|
| target |2.694947025|**2.822586205**|+.127639180|
| Cfull |.065291306|**.063327682**|−.001963624|
| Elog sum |3.117787471|**3.237903783**|+.120116311|
| Ephi sum |3.416690996|**3.534165148**|+.117474152|
| **R2** |.422840447|**.415317578**|−.007522869|
| **Rphi** |.721743971|**.711578943**|**−.010165028**|
| gap |.298903524|**.296261365**|−.002642159|
| RJ |.349594442|.333045779|−.016548663|
| Rfull |+.033949362|−.063153469|−.097102831|

**Why lower .010165:** product additivity; old n15=D141perm+H3, new=D153v2+H3; D153v2 factor improves n12 Rphi by .010165 and R2 by .007523. At n15, target rises .127639 and Ephi sum rises only .117474 ⇒Rphi−.010165; Elog sum rises .120116<target rise ⇒R2−.007523. Gap shrinks .002642. D larger459 but target/collision reshaping wins; H3 contributes same positive level13 (h .452515) offsetting negative levels14,15.

## 2. Order correction (important; supersedes Phase63 over-broad claim)

Tensor additivity Rphi/R2/RJ/Rfull/target/gap remains **exact**. For order: **only interleavings/shuffles that preserve the relative coordinate order inside each factor are invariant** (conditional laws factor; e.g. moving H3 to front/interleaving while keeping D153v2's 12-coordinate order gives identical sums). **Arbitrary coordinate permutations that reorder coordinates within the n12 factor are NOT symmetries**: D153v2 factor itself is non-product and order-sensitive (identity exact DP optimal). Our 20 random full15-coordinate permutations give Rphi **.756958–1.047917** (all worse than identity .711579), R2 **.409057–.669603**; some permutation lowers R2 below identity (.409057<.415318) while raising Rphi. Thus product order is not globally invariant; identity order is best Rphi sampled; order optimization remains a real Rphi/R2 tradeoff. The Phase63 statement “any coordinate order gives same multiset” was too broad; corrected here.

## 3. Bounds / Iq

* Rigorous **Rphi≥R2**; new gap .296261365; equality iff all conditional laws uniform on support C=1/m a.s. (D153v2 nonuniform levels/near-det ⇒strict; H3 nonuniform at level1).
* Phase54 b*(C) linear margin additive: new n15 margin **.610739894345>0** (=n12new .458254768046+H3 .152485126292). All known positive; no universal/all-n proof.
* Iq n15new=**15.166342108796** (n12new 12.018593493057+H3 3.147748615739), ratio **21.313647** (within known range; max n12new21.4968). Exact identity Iq+Rphi+G=H(p)−target; no universal Iq≤C Rphi proof.
* Rphi≤0 requires negative average h; new n15 has negative tail but positive levels dominate; Rphi .711579>0; no candidate; Rphi≤0⇒R2≤0; no all-n positivity proof.

## 4. Guidance: lower/counterexample routes

* **Phase63 w2 all2401 lower-left shears** of this n15 family (fixed D153v2/H3 block rows, shear last3) found **no improvement; best s0** (task context). General nonproduct perturbations/deeper anneal untested.
* Improve **n12 factor**: product improvement equals factor improvement in Rphi/R2; D153v2 currently per-symbol .046590690 best; continue mutation/anneal/hitting-repair, near-det levels6/8 or exact1, order DP (identity optimal), RREF/sign canonicalization.
* Non-product 15D perturbations: move/shear line placement into first12 block, general rank5 hitting rows/spaces, coupled twist rather than block product; hitting check16806; local anneal. Prior old n15 shears raised Rphi; new nonproduct could lower below .711579 but untested.
* Product order: identity Rphi best; arbitrary order can lower R2 (min random .409057) at Rphi cost; target/D/Rfull permutation-invariant; if targeting R2 use order search; Rphi target keep identity-like.
* Bounds vs n9 absolute: n15 .711579 vs n9 .429683 needs .281896 reduction (39.62%); per-symbol n15 .047438596 vs n9 .047742532 (slightly below); n12 factor .046590690. No theorem forbids more but no evidence; no Rphi≤0; no all-n proof.

## 5. Files

* `scripts/01_n15_structure.py` → `outputs/01_n15_structure.json` — product D/trie identity metrics, EC/Elog/Ephi/h/gap, ranks/hitting, b* margin, hist, 20 random full-order check (corrected note), comparison old n15.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Reproduced:** n15new rank5,hitting16806 bad0,D459,Z4.349988393,Rphi .711578943243,R2 .415317578068,RJ .333045778541,Rfull−.063153469202,Ea4.793284847,target2.822586205; gap.296261365; first12=4,last3=1,MI0. **vs old:** Rphi−.010165028,R2−.007522869; target gain>.Ephi gain; D+36. **Order:** interleavings preserving factor order invariant; arbitrary perms reorder n12 factor and raise Rphi (.75696–1.04792), min random R2 .409057; Phase63 oversimplification corrected. **Bounds:** Rphi≥R2; b* margin .610739894; Iq15.166342109 ratio21.313647; no Rphi≤0/all-n; n15 below n9 needs39.6% cut. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
