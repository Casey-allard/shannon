# W3 Phase-53 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-228, tree-6be26c8968d658d3). **Scope:** only `runs/phase53/pod_s_spectral/w3_structure/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used. Theory/gains; no n21 shear metric evaluated here.

## 1. Additive n21 candidates (Rphi/R2/Rfull additive; D multiplies)

| n21 product | Rphi | R2 | Rfull | D | per-symbol | gain to n18best .859366 | cut |
|---|---:|---:|---:|---:|---:|---:|---:|
| **D141⊕n9bestRphi** | **.998936099358** | .603040723332 | −.094446291860 | **5781** | **.047568386** | .139570517080 | **13.97%** |
| **n18best⊕H3** (n9phi²+H3) | **1.011856245232** | .604154186392 | −.013037673952 | **5043** | .048183631 | .152490662954 | 15.07% |
| D141+K6min⊕H3 | **1.018591375497** | .594795236720 | .082120473 | **4653** | .048504351 | .159225793219 | 15.63% |
| n18split⊕H3 | 1.026725297070 | .585342868947 | .196451784 | 3807 | .048891681 | .167359714792 | 16.30% |

Note: D141⊕n9bestRphi has lower per-symbol Rphi .0475684 than n18best .0477425 and is best n21 additive; absolute Rphi higher because n21 longer. Best per-symbol remains D141 n12 .0474378.

## 2. n21 18+3 shear structure

K21=[K18_i|φ_i] i1..6 plus [0^18|L3]; hitting automatic; D3∩L⊥={0,±v},v=(1,1,6),u³; **s=v·φ∈K18*=F7^6,117649 shears**. D21(s)={(d18,0):d18∈D18}∪{(d18,+v):f(d18)=−s}∪{(d18,−v):f(d18)=s}, f=d18·K18 rows∈F7^6. Split s0 product K18⊗H3 MI(18|3)=0; nonzero s rank18=6,last3=2,k7 ⇒ MI(18|3)=**ln7**.

**Group factorization:** K18=n9bestRphi²: f=(d9a·K9a,d9b·K9b); D9all group counts343, values39–64,f0=41; count(sA,sB)=product; D18base1681; D21=1681+2count; min=1681+2·39²=**4723**,max9873,s0=**5043**. K18=D141⊗K6min: f=(d12·K12 rows4,d6·K6 rows2); D18base1551=141·11; s0 D=**4653**, generic larger. General rank7 covers beyond18+3 also possible.

## 3. Gains needed

Beat n18 overall **.859365582278**:
- from D141⊕n9bestRphi .998936099: need **.139570517081 (13.97%)**; per-symbol must drop <.04092217 vs .04756839.
- from n18best⊕H3 1.011856245: need **.152490662954 (15.07%)**; from D141+K6min⊕H3 need .159225793219 (15.63%).
Removing H3 contribution .152491 would beat n18; but n15 sampled shears all raised Rphi; n18 s5=2 shear lowered split .874235→.866101 by only .008134 (0.93%). 14–15% shear drop far larger than observed single-step gain; unlikely from random/local shears, no theorem impossible.

Beat **D141 .569253308209 absolute**: from best additive .998936099 need **.429682791149 (43.01%)**; from n18best⊕H3 .442602937 (43.74%); from D141+K6min⊕H3 .449338067 (44.11%). Per-level needs <.027107 vs .04757 (~43% cut); far beyond observed gains; very unlikely/local no evidence, not proven impossible. No n21 lower bound beyond Rphi≥R2; full117649 shear scan/other twists open.

## 4. Equality/lower bounds/Rphi≤0

Rphi≥R2 always. Gaps: D141⊕n9bestRphi .395895376 (=D141 gap .227664073+n9phi gap .168231303); n18best⊕H3 .407702059 (=2×n9phi gap .336462607+H gap .071239452); D141+K6min⊕H3 .423796139. Equality iff every conditional law uniform on support C=1/m a.s. All strict. Deterministic negative-h tails offset by positive levels; no Rphi≤0 candidate; Rphi≤0⇒R2≤0; Rphi≥0 not universally proved; no all-n bound.

## 5. Search guidance w1/w2/w4

1. Exhaust/sample117649 effective n21 s for K18=n18best and D141⊗K6min; use group counts to predict D21(s), choose small-count shears first (n9 family4723–9873; D141 family≥4653); local around s0 and n18 best neighbor; coordinate order optimization (Rphi order-dependent; D/target/Rfull invariant).
2. Direct product D141⊕n9bestRphi (.998936099,D5781,Rfull−.094446292) best n21 additive/per-symbol; try n21 shears/twists on it; n18D141⊕H3, n18split⊕H3.
3. Vary n18 base: n9phi²,D141⊗K6min(s5=2),D141⊗H3²,D171/D149; appendL3 with6-param shear; general block-triangular/rank7 covers; coordinate interleavings.
4. Separate Rphi/R2: n18 shear s5=2 lowered Rphi raised R2; target Rphi record .859366 vs D141 .569253; no Rphi≤0.
5. Rphi≤0 needs average h≤0 with realizable weighted flow; deterministic tails alone offset; no candidate; no all-n proof.

## Files

- `scripts/01_n21_theory.py` → `outputs/01_n21_theory.json`
- `README.md`, `submission.md`, `submission.json`

## Verdict / gaps

**Theory:** additive n21 candidates: D141⊕n9bestRphi .998936099/D5781/per-symbol .0475684 best; n9phi²⊕H3 1.011856245/D5043; D141+K6min⊕H3 1.018591375/D4653; n21 18+3 effective F7^6,D formula/group counts,MI ln7. **Gains:** n18 .859366 needs .1396–.1592 (14–16%) cut; D141 .569253 needs .4297–.4493 (43–44%); observed n18 shear gain .008134(0.93%); no evidence large drop; no impossibility proof. **Bounds:** Rphi≥R2; equality uniform conditionals; no Rphi≤0; no all-n proof; no n21 shear metrics evaluated. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
