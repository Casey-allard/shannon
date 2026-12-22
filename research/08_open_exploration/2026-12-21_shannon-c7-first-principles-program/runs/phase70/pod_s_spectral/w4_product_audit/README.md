# Phase 70 / W4 — independent n21/n24 products from n18new(D2069): new records

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase70, tree-6be26c8968d658d3)
**Write scope:** `runs/phase70/pod_s_spectral/w4_product_audit/` only.

## 0. Bottom line — both predicted products are new records

Independently built D18 from K18new via MITM split9+9 (D2069), verified
metrics, built products with L3 and K6min, computed direct D stats, ranks,
hitting all nonzero, and additivity.

- **n21 = n18new(D2069) ⊕ L3(1,2,3):**
  - K21 7×21 full rows in `outputs/01_n21_n24_D2069.json` (`K21`).
  - D=2069×3=**6207**, **rank7**, **hitting all823,542 nonzero bad0**,
    Z=7.8321922181610715.
  - **Rphi `.9726393666137092`** (additive `.9726393666136817`, lead
    predicted `.9726393666136804`), **R2 `.6022595675936193`**,
    RJ `.4528014371596836`, Rfull `−.284883336146291`,
    Ea=7.124091387305716, target=4.195111018013183,
    Cfull=.020035938722389516.
  - **NEW n21 record**, beats current `.9843323603923446` by
    `.0116929937786`.

- **n24 = n18new(D2069) ⊕ K6min:**
  - K24 8×24 full rows in JSON (`K24`).
  - D=2069×11=**22759**, **rank8**, **hitting all5,764,800 nonzero bad0**,
    Z=10.509473441956603.
  - **Rphi `1.1169961080013744`** (additive `1.116996108001389`, lead
    predicted `1.1169961080013877`), R2 `.6929631464545203`,
    RJ `.5174412455223338`, Rfull `−.317963436156397`,
    Ea=8.130234981800394, target=4.7875913568377415,
    Cfull=.011451575952486567.
  - **NEW n24 record**, beats current `1.1171677472001178` by
    `.0001716391987` (small but genuine).

## 1. Factor validation / additivity

- n18new K18 rows given RREF pivots [0,1,2,3,5,9], MITM D=2069:
  Rphi `.8201487036600312` (lead `.8201487036600299`),
  R2 `.5210083565049715`, RJ `.3715502260713288`,
  Rfull `−.3661345472349442`, Ea6.3598434241945165,
  target3.745073971007466, Cfull.03408358381113028,Z5.83694656835274.
- L3 D3: Rphi `.1524906629536505`, R2 `.08125121108865302`, Z1.3418303776543588.
- K6min D11: Rphi `.2968474043413578`, R2 `.17195478994956304`,
  Z1.8005087623960394.
- Additivity verified direct D vs factor sums/products to ≤~1e−13;
  EC/ranks/hitting counts in JSON. K21/K24 hitting verified over all
  823,542 and 5,764,800 nonzero coefficients respectively.

## 2. Other additive landscape from n18new

- n24 n18new⊕2L3 `1.125130029567331` > new n24 record;
- n27 n18new⊕n9C1 `.8201487036600312+.429682791149131 =
  1.249831494809162` > current n27 record `1.246573...`;
- n30 n18new⊕n12new `.8201487036600312+.5590882802896164 =
  1.379236983949647` > current n30 `1.374969...`;
- n30 n18new⊕2K6min `.8201487036600312+.5936948086827156 =
  1.413843512342747`;
- n36 n18new² `1.640297407320062`.
- Factor alternatives unchanged (all8 L3 lines `.152490662954`; n6min
  `.296847404341`; n9C1 `.429682791149`; n12new `.559088280290`;
  n15final D563 `.687484956051`; n18new D2069 `.820148703660` smallest n18)
  → no further additive improvement beyond n21/n24 above.

## 3. Files / timings

- Wall20.85s (D18 MITM .62s; D21 stats .44s; D24 stats1.26s; hitting K24
  all5.76M verified).
- [scripts/01_n21_n24_D2069.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase70/pod_s_spectral/w4_product_audit/scripts/01_n21_n24_D2069.py>)
- [outputs/01_n21_n24_D2069.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase70/pod_s_spectral/w4_product_audit/outputs/01_n21_n24_D2069.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase70/pod_s_spectral/w4_product_audit/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase70/pod_s_spectral/w4_product_audit/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
