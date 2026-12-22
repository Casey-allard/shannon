# Phase 66 / W4 — independent n18=n15new⊕L3 verification and additive audit

**Worker:** `c7-pod-s/c7-s-w4` (tree-6be26c8968d658d3, solve-phase66)
**Write scope:** `runs/phase66/pod_s_spectral/w4_product_audit/` only.

## 0. Bottom line — new n18 additive Rphi record verified

Independently constructed D15 via MITM (split7+8), D3 line, D18 product,
and verified full block K18=n15new⊕L3(1,2,3):

- **K18 full 6×18** in `outputs/01_n18_verify.json` (`K18`):
  first5 rows = K15 new padded3 zeros; row6 `[0_15,1,2,3]`.
- **rank6, hitting all117,648 nonzero bad0**, D=**1617**, Z=4.349988393135243×
  1.3418303776543588=5.836? exact product in JSON/metrics.
- **Rphi `.8544368358573444`** (predicted additive `.8544368358573360`,
  lead `.8544368358573374` within~7e−15), **R2 `.5104226738473847`**,
  RJ `.3994639053409448`, Rfull `−.10642867614778861`,
  E=5.79095590796649, target=3.4100773858161406,
  Cfull=.03674883664773286.
- **New n18 best:** improves Phase63 n12new⊕K6min `.8559356846309742` by
  `.00149884877363`; also below old n9phi² `.8593655822982615` and old
  D141⊕K6min `.8661007125504785`.
- Factor results:
  - n15new D539, Rphi `.7019461729036856`, R2 `.42917146275873286`,
    RJ `.318212694252...`, Rfull `−.187679887236...`,
    Z=4.349988393135243,Cfull=.06251426854509566 (matches lead).
  - L3 D3, Rphi `.1524906629536505`, R2 `.08125121108865302`,
    Z=1.3418303776543588,Cfull=.5878471827791364.
- Additivity verified direct D metrics vs factor sums/products to ~1e−14.

## 1. Other additive landscape from n15new

- n15new⊕2L3: Rphi `.701946172904+.304981325907=1.006927498811`;
- n15new⊕K6min n21: `.998793577245` > current n21 best `.988771071439`;
- n15new⊕n9bestRphi n24: `.1.131628964053` > reference ~1.118176561;
- n15new⊕n12new n27: `.1.261034453193`;
- n15new² n30: `1.403892345807`;
- Factor alternatives: all8 lines Rphi .152490662954 same; n6min .296847
  smallest n6; n9bestRphi .429683 smallest n9; n12new .559088 smallest n12.
  No further additive combination improves over existing records; the only
  new additive best is **n18=n15new⊕L3 .854436835857**.

## 2. Coverage / verification evidence / timings

- Independent MITM D15: left7=2187/right8=6561 syndromes in F7^5, D539;
  full K18 hitting tested over117,648 coefficients; rank matrix_rank=6;
  D18=539×3=1617 with weights product; sequential18-prefix recursion gave
  R2/Rphi/RJ/Rfull/E/target/Cfull/EC.
- Wall0.13s. No Rphi below n12/n9; no Rphi≤0; no finite-only Θ(C7) claim.

## 3. Files

- [scripts/01_n18_verify.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase66/pod_s_spectral/w4_product_audit/scripts/01_n18_verify.py>)
- [outputs/01_n18_verify.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase66/pod_s_spectral/w4_product_audit/outputs/01_n18_verify.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase66/pod_s_spectral/w4_product_audit/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase66/pod_s_spectral/w4_product_audit/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
