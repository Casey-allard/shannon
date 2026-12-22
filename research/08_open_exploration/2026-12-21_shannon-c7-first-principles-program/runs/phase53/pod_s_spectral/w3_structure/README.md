# Pod S / W3 Phase 53 — n21 extensions/shears from n18 records: structure, additive baselines, gains and search guidance

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-228, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase53/pod_s_spectral/w3_structure/` only |
| status | phase-53 complete (theory/formulas/bounds/gains); n21 18+3 effective s∈F7^6=117649; best additive candidate D141⊕n9bestRphi Rphi .998936099/D5781/per-symbol .0475684; n18+H3 additive1.011856/1.018591; no n21 shears numerically evaluated; Rphi≥R2/equality; no Rphi≤0; no all-n proof |

## 0. Baselines / tensor additivity

D141 n12: Rphi=.569253308209,R2=.341589235681,D141,Rfull−.047301849339, per-symbol .047437776.
H3: Rphi=.152490662954,R2=.081251211089,D3,Rfull=.081251211089, per-symbol .050830221.
n9bestRphi: Rphi=.429682791149,R2=.261451487648,D41,Rfull−.047144442521, per-symbol .047742532.
n6min: Rphi=.296847404346,R2≈.047651994,D11,Rfull=.048171111079.

n18 records: best overall n9bestRphi⊗n9bestRphi Rphi=**.859365582278**,R2=.522902975303,D41²=**1681**,Rfull=−.094288885041, per-symbol .047742532; D141-based D141⊗K6min Rphi=**.866100712543**,R2=.513544025631,D1551,Rfull=.000869261739, per-symbol .048116706; split D141⊗H3² .874234634116,R2 .504091657858,D1269,per-symbol .048568591; neighbor shear s=[0,0,0,0,2] realizes D141⊗K6min (Phase52).

## 1. n21 additive candidates (Rphi,R2,Rfull additive; D multiplies)

| n21 product | Rphi | R2 | Rfull | D | per-symbol Rphi | gain to n18 best .859366 | % cut |
|---|---:|---:|---:|---:|---:|---:|---:|
| D141⊕n9bestRphi (12+9) | **.998936099358** | .603040723332 | −.094446291860 | **5781** | **.047568386** | .139570517080 | **13.97%** |
| n18best⊕H3 | **1.011856245232** | .604154186392 | −.013037673952 | **5043** | .048183631 | .152490662954 | 15.07% |
| D141+K6min⊕H3 | **1.018591375497** | .594795236720 | .082120473 | **4653** | .048504351 | .159225793219 | 15.63% |
| n18split⊕H3 | 1.026725297070 | .585342868947 | .196451784 | 3807 | .048891681 | .167359714792 | 16.30% |

**Note:** the n21 additive candidate D141⊕n9bestRphi=.998936099 (D5781) is lower than n18best⊕H3 1.011856 and has slightly lower per-symbol Rphi .0475684 than n18 best .0477425; absolute Rphi is higher because n21 longer. Best per-symbol remains D141 n12 .0474378; n21 D141⊕n9bestRphi second. No all-n relevance.

## 2. n21 18+3 shears: formula/ranks/D

K21=rows [K18_i|φ_i] i=1..6 plus [0^18|L3]; hitting automatic; D3∩L⊥={0,±v}, v=(1,1,6),weightu³; effective **s=v·φ∈K18*=F7^6,117649 shears**. Orthogonality:
\[
D21(s)=\{(d_{18},0):d_{18}∈D18∩K18^\perp=D18\}
∪\{(d_{18},+v):f(d_{18})=-s\}∪\{(d_{18},-v):f(d_{18})=s\},
\]
\(f(d_{18})=d_{18}·K18\) rows∈F7^6. Ranks/MI: split s=0 is product K18⊗H3 ⇒ MI(18|3)=0 (for n18best: rank18=6,last3=1,k7); nonzero s first18 rank6,last3 rank2,k7 ⇒ **MI(18|3)=ln7**.

**Preimage/group factorization:**
* K18=n9bestRphi⊗n9bestRphi: f=(d9a·K9a rows,d9b·K9b rows). D9all(3^9=19683) functional groups343; counts39–64, f0=41. count(sA,sB)=countA(sA)countB(sB); D18base=41²=1681. For any s, **D21(s)=1681+2·countA(sA)countB(sB)**; min=1681+2·39²=**4723**, max=1681+2·64²=9873; s0=3·1681=**5043**. (No n21 shear metric evaluated here; D≥4723 implies trie work ~5–10k differences.)
* K18=D141⊗K6min: f=(d12·K12 rows4,d6·K6 rows2); D18base=141·11=1551; groups factor; s0 D=3·1551=**4653**; generic D larger. Same orthogonality.
* General rank7 hitting K21 can also be block-triangular/twisted, not only 18+3.

## 3. Gain needed: can n21 beat n18 .859366 or D141 .569253?

* Beat previous n18 overall **.859365582278**:
  * from D141⊕n9bestRphi additive .998936099: need **.139570517081 (13.97%)** reduction; per-symbol would need <.04092217 vs current .04756839.
  * from n18best⊕H3 1.011856245: need **.152490662954 (15.07%)**; from D141+K6min⊕H3 1.018591375: need **.159225793219 (15.63%)**.
  * Removing the added H3 contribution (.152491 for n9phi²+H3) would exactly beat n18; n15 shears sampled all raised Rphi; n18 s5=2 shear lowered split .874235→.866101 by only .008134 (0.93%). A 14–15% shear drop is much larger than any observed single-step shear Rphi gain; unlikely from random/local shear, but no theorem impossible.
* Beat **D141 .569253308209 absolute**: from best additive .998936099 needs **.429682791149 (43.01%)**; from n18best⊕H3 needs .442602937 (43.74%); from D141+K6min⊕H3 needs .449338067 (44.11%). Per-level would need <.02710729 vs current .04757 (~43% per-level cut) — far beyond observed non-product improvements; very unlikely/local no evidence, not proven impossible.
* n18 baseline itself required n21 Rphi<.859366; additive n21 minimum .998936; n21 must reduce by at least.13957. No lower bound/non-existence proof; full117649 shear scan/other twists open.

## 4. Equality/lower bounds/Rphi≤0

* Rphi≥R2 always (φ(C)≥−lnC); gaps: D141⊕n9bestRphi .998936099−.603040723=**.395895376** (=D141 gap .227664073+n9phi gap .168231303); n18best⊕H3 gap=1.011856245−.604154186=**.407702059** (=2×n9phi gap .336462607+H gap .071239452); D141+K6min⊕H3 gap=.423796139. All strict; equality iff every conditional law uniform on support C=1/m a.s. (not satisfied).
* D141/H/K6/n9phi deterministic tails include negative h levels; positive levels dominate weighted Rphi; adding H3 adds positive per-level. No Rphi≤0 candidate; Rphi≤0 would imply R2≤0; Rphi≥0 not universally proved; no all-n lower bound.

## 5. Search guidance for w1/w2/w4

1. **Exhaust/sample117649 effective n21 s** for K18=n18best and D141⊗K6min; use group counts to predict D21(s) and choose small-count shears first (n9 family D4723–9873; D141-family ≥4653); local around s=0 and around n18 best neighbor construction; coordinate order optimization (Rphi order-dependent; D/target/Rfull invariant).
2. **Direct product candidate D141⊕n9bestRphi** (.998936099,D5781,Rfull−.094446292) has lower per-symbol than n18best⊕H3; try n21 shear/twist on it; also n12 D141⊕n6min⊕H3 (.? D423*11? n18D141+H3 represented), n15 split etc.
3. Vary n18 base: n9phi², D141⊗K6min (s5=2 neighbor), D141⊗H3², D171/D149-based; append L3 with6-param shear; general 21 block triangular/rank7 covers; coordinate interleavings.
4. Separate Rphi/R2 objectives: n18 shear s5=2 lowered Rphi but raised R2; n21 target Rphi record .859366 vs D141 .569253; no Rphi≤0.
5. Rphi≤0 needs average h≤0 with realizable weighted flow; deterministic tails alone offset; no candidate; no all-n proof.

## 6. Files

* `scripts/01_n21_theory.py` → `outputs/01_n21_theory.json` — additive n21 baselines/per-symbol/gains, D/group formulas, ranks/equality notes.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Theory:** n21 additive candidates D141⊕n9bestRphi .998936099/D5781/per-symbol .0475684 (best n21 additive); n9phi²⊕H3 1.011856245/D5043; D141+K6min⊕H3 1.018591375/D4653; n21 18+3 shears effective F7^6, D formula/group counts, MI ln7 nonzero s. **Gains:** to beat n18 .859366 need .1396–.1592 (14–16%) Rphi cut; to beat D141 .569253 need .4297–.4493 (43–44%); observed n18 shear gain only .008134 (0.93%), no evidence for these large drops; no theorem impossible. **Bounds:** Rphi≥R2, equality uniform conditionals; no Rphi≤0; no all-n proof; no n21 shear metric evaluated here. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
