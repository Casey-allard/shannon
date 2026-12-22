# W3 Phase-54 submission to `c7-pod-s` — LP-optimized lower bound on φ(C), positive margins all known crystals

**Worker:** `c7-s-w3` (task-231, tree-6be26c8968d658d3). **Scope:** only `runs/phase54/pod_s_spectral/w3_optimized_bounds/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Optimal lower bound

Independent basis b(C)=β0+β1 lnC+β2 C+β3 C² (span of {1,−lnC,1−C,C²,lnC,C}=dim4). Original form a0+a1(−lnC)+a2(1−C)+a3C² with a0=β0+β2,a1=−β1,a2=−β2,a3=β3.

LP: maximize ρ s.t. b(C)≤φ(C) on grid[1/3,1] (1601 pts), margins
M_k=β0 n+β1ΣE[lnC]+β2ΣEC+β3ΣE[C²]−target ≥ρ for all known crystals. **E[C²] recomputed by trie (not (EC)²)**. HiGHS.

**Result:** β=[−.942052341731,−.978519908607,+2.885712484042,−1.943660142411]
\[
\boxed{b^*(C)=-.942052342-.978519909\ln C+2.885712484C-1.943660142C^2}
\]
Original: **a0=+1.943660142,a1=+.978519909,a2=−2.885712484,a3=−1.943660142**:
b*(C)=1.943660142+.978519909(−lnC)−2.885712484(1−C)−1.943660142C².
b*(1)=φ(1)=0. Valid b*≤φ on[1/3,1]; on full[1/7,1] grid max violation9.1e−8. **Optimal common margin ρ=.416840954663.**

Margins all11 known crystals (all positive):
| crystal | n | R2 | Rphi | M_b* |
|---|---:|---:|---:|---:|
| C0 n9 bestR2 |9|.006290759|.516431575|**.485270**|
| C1 n9 bestRphi |9|.261451488|.429682791|**.416841** min|
| D141 identity |12|.348599872|.573899144|**.551269**|
| D141 perm |12|.341589236|.569253308|**.526230**|
| D171 |12|.013283064|.638258822|**.575982**|
| **D149 negative-R2 n12** |12|**−.012314902**|.658238108|**.607541**|
| n15 split |15|.422840447|.721743971|**.678715**|
| n18 split |18|.504091658|.874234634|**.831200**|
| n18 n9phi² best |18|.522902975|.859365582|**.833682**|
| n21 D141+n9phi |21|.603040723|.998936099|**.943071**|
| n21 n9phi²+H3 |21|.604154186|1.011856245|**.986167**|

Every tested crystal now has positive certified margin; D149's negative R2 (−.012315) becomes positive .607541; D171 .013283→.575982. b* stronger than R2 on all tested crystals.

## 2. Cross-validation

- **Full[1/7,1] fit:** β=[−.948662114,−.981935303,+2.896072326,−1.947410204],ρ=**.416840856**; margins .485379,.416841,.551299,.526137,.576113,.607680,.678621,.831105,.833682,.942978,.986166; max violation3.4e−8.
- **Excluding D149 negative-R2:** identical β and ρ=.416840955 — D149 not binding; C1 n9bestRphi is bottleneck.
- **Support≤2 [1/2,1] fit:** β=[−.937438692,−.976136575,+2.878479539,−1.941040847],ρ=**.416840832**; all margins positive .41684–.98617.
- Per-crystal fits: C1 .416841 binding; C0 .500426,D141id .553568,D171 .594891,D149 .626583,n18n9phi² .833682; some other single-crystal finite-grid LPs unbounded (not needed); common bound is certificate.

## 3. Naive bases (correct expectations)

- R2=−lnC: margins=R2; **D149 −.012315**,D171 .013283,C0 .006291 → fails positivity on negative-R2 n12.
- 1−C valid: margins all **negative** −.225 to −.511.
- lnC valid: margins all negative −3.3 to −8.5.
- C²: **INVALID** lower bound (C²=1>φ(1)=0), misleading large positive margins.
- C,1: **INVALID** at C=1; huge margins misleading.
b* uses negative C² coefficient with constant cancellation at C=1 plus positive −lnC and negative (1−C) correction.

## 4. Limits

Numerical grid/float LP; b*≤φ numerically verified not formally proved. Margins are over finite known11 crystal set, not universal over all P_n/all n; new crystals could have negative b* margin. No all-n Rphi positivity proof; no finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged. Richer basis/support-dependent bounds might raise margins; current explicit bound handles known negative-R2 D149 where R2 failed.

## Files

- `scripts/02_lp_correct.py` → `outputs/02_lp_correct.json` (corrected EC2 recomputation/LP; superseded incorrect draft removed)
- `README.md`,`submission.md`,`submission.json`

## Verdict / gaps

**Proposed/computed:** explicit b*(C)=−.942052342−.978519909lnC+2.885712484C−1.943660142C²≤φ(C), common positive margin **.416840955** across all11 known crystals incl D149 negative-R2 margin .607541; full7 fit .416840856; D149 non-binding. **Limits:** numeric; universal all-n not proved; finite crystal-set LP only; no finite-only Θ claim; corridor unchanged.
