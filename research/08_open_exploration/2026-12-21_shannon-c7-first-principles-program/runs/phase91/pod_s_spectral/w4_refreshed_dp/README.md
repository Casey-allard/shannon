# Phase 91 / W4 — refreshed additive DP up to240 and n27-driven periodic improvements

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase91, tree-6be26c8968d658d3)
**Write scope:** `runs/phase91/pod_s_spectral/w4_refreshed_dp/` only.
Full-kernel verified factors used; additive product theorem; no D-slicing.

## 0. Bottom line

- Refreshed unbounded additive DP over primitives
  `L3=.1524906629536505, F6=.2968474043413578, C9new=.41896528721671098,
  A12=.5590882802896151, B15=.6874849560509868, N18=.8201487036600299,
  M21=.9468978101681191` computed for **n=0..240** (full table in JSON).
  All metrics additive: Rphi,R2,RJ,Rfull,E,target additive; Cfull,Z multiply;
  ranks/D multiply/sum.
- **n57** DP = `[M21,M21,B15]` (2M+B), Rphi **`2.581280576387225`**,
  exactly expected `2.581280576387225`; unchanged in noC DP (same decomp);
  **not a new improvement over older additive min**.
- **n60** DP = `[M21,M21,N18]` (2M+N), Rphi **`2.713944323996268`**,
  exactly expected `2.713944323996268`; unchanged in noC DP; **not a new
  improvement over older additive min**.
- Search of phase69–90 outputs for explicit n57/n60/n69/n90 additive-min
  reports: only phase84 `n57` hits are *candidate-audit count 57*, phase89
  `n60` hit explicitly says “n60+ not targeted”; **no prior explicit n57/
  n60/n69/n90 additive-min report found**. Thus n57/n60 are newly recorded
  minima of old decompositions, not new improvements.
- **n27 refresh:** old n27=M21+F6 `1.243745214509477`; new
  n27=N18+C9new `1.2391139908767408`; improvement **`.004631223632736`**.
  New n27 blockdiag 9×27 rank9,D=2069×47=**97,243**, Z=14.101930717569,
  hitting theorem via N18+C9 product blocks (all7^27−1 nonzero hit).
- **n27-driven periodic improvements** at n=27+21k (k=2..10, n69..237):
  decompositions `n27new⊕M21^k` ([N18,C9new]+k*M21), each improves prior
  noC minimum by **`.004631223632736`** (constant), confirmed for
  n69,90,111,132,153,174,195,216,237. New n69 Rphi
  `3.132909611212979`, n90 `4.079807421381099` match lead predictions.
- **Distinct C9-driven sequence** n=9+21k (k=1..10, n30,51,72,…,219),
  decomposition `C9new⊕M21^k`, improves prior noC minimum by
  **`.009106814717144`** (because e.g. n30=M+C9new replaces B² min);
  this is C9-driven, not n27-driven. All metrics/decomps in JSON.
- No Rphi≤0/counterexample; no finite-only Θ(C7) claim.

## 1. n57 / n60 exact metrics

| n | decomp | Rphi | R2 | RJ | Rfull | E | target | Cfull | Z | D | rank |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|57|M21²⊕B15|**2.581280576387225**|1.632193462456801|1.140301576158535|−1.211325613335082|20.219142380038|11.906296868176|2.26585962003726e−05|266.842359996038|33,562,592,483|19|
|60|M21²⊕N18|**2.713944323996268**|1.728166370898359|1.203887960655345|−1.302485185512275|21.350344437897|12.572419459609|1.275057391926803e−05|358.057184687664|123,341,037,029|20|

Both identical in DP_with_newC9 and DP_without_C9 (same decomposition and
metrics), so their status is prior additive minima (newly recorded only).

## 2. n27-driven periodic table (all metrics keys in JSON)

Pattern for n=27+21k: `[N18,C9new,M21×k]`; improvement vs noC min constant
`.004631223632736`. D=97243×7721^k; rank=9+7k; Z=Z27*Z_M^k;
Cfull=C27*C_M^k; R2/RJ/Rfull/E/target additive in JSON.

| k | n | Rphi | D | rank | Z | Cfull | R2 | improvement vs noC |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|2|69|**3.132909611212979**|5,797,028,740,363|23|865.058049146790|2.4063436068547e−06|1.87092293669071|.004631223632736|
|3|90|**4.079807421381099**|44,758,858,904,342,723|30|6775.300920785088|4.6542518617158e−08|2.47450194388740|.004631223632736|
|4|111|**5.026705231549217**|3.4558314960043e20|37|53065.45914747252|9.0020645142191e−10|3.07808095108410|.004631223632737|
|5|132|**5.973603041717336**|2.6682474980649e24|44|415618.8761879787|1.7411426782626e−11|3.68165995828079|.004631223632737|
|6|153|**6.920500851885455**|2.0601538932559e28|51|3255206.927800337|3.3676473005485e−13|4.28523896547748|.004631223632737|
|7|174|**7.867398662053574**|1.5906448209829e32|58|25495406.36842182|6.5135663392091e−15|4.88881797267417|.004631223632737|
|8|195|**8.814296472221693**|1.2281368662809e36|65|199684923.3576076|1.2598274899028e−16|5.49239697987087|.004631223632737|
|9|216|**9.761194282389813**|9.4824447445548e38|72|1563970702.805544|2.4367070536468e−18|6.09597598706756|.004631223632737|
|10|237|**10.708092092557932**|7.3213955872708e43|79|12249319167.94549|4.7129796046522e−20|6.69955499426425|.004631223632737|

RJ/Rfull/E/target/full Cfull and noC/oldC minima for each row are in JSON
(`n27_driven_periodic`).

## 3. C9-driven sequence (distinct from n27-driven)

Pattern n=9+21k: `[C9new,M21×k]`; improvement vs noC **`.009106814717144`**.

| k | n | Rphi | D | rank | improvement vs noC |
|---:|---:|---:|---:|---:|---:|
|1|30|1.365863097384830|362,887|10|.009106814717144|
|2|51|2.312760907552949|2,801,850,527|17|.009106814717144|
|3|72|3.259658717721068|21,633,087,918,967|24|.009106814717144|
|4|93|4.206556527889187|1.670185e17|31|.009106814717144|
|5|114|5.153454338057307|1.2895e21|38|.009106814717144|
|6|135|6.100352148225426|9.956e24|45|.009106814717144|
|7|156|7.047249958393545|7.687e28|52|.009106814717144|
|8|177|7.994147768561664|5.936e32|59|.009106814717144|
|9|198|8.941045578729783|4.583e36|66|.009106814717144|
|10|219|9.887943388897902|3.539e40|73|.009106814717144|

(Full exact D/Z/Cfull/R2/RJ/Rfull/E/target in JSON `C9_driven_periodic`.)

## 4. Explicit blockdiag/hitting theorem

- n27new = blockdiag(K18new 6×18, K9new 3×9), rank=6+3=9,
  D=2069×47=97,243; if coefficient pair nonzero, first block nonzero hits
  via N18 hitting or first block zero/second nonzero hits via C9new hitting.
  Thus all `7^27−1=65,712,362,363,534,280,139,542` nonzero coefficients hit.
- Repeated blockdiag for periodic sums: ranks additive, D/Z/Cfull products
  as listed; hitting property inherited by product block theorem.
- DP/primitives source: Phase79/89/90 full-kernel verified factors; full DP
  table n=0..240 in JSON (`dp_table_3_240`), noC/oldC minima included.
- Wall5.47s.
- [scripts/01_refreshed_dp.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase91/pod_s_spectral/w4_refreshed_dp/scripts/01_refreshed_dp.py>)
- [outputs/01_refreshed_dp.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase91/pod_s_spectral/w4_refreshed_dp/outputs/01_refreshed_dp.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase91/pod_s_spectral/w4_refreshed_dp/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase91/pod_s_spectral/w4_refreshed_dp/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
