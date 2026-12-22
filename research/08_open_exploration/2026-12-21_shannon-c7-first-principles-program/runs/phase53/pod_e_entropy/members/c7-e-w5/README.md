# c7-e-w5 — Phase 53: n18 bases and n21 s0 records verified; no full 117649-shear scan delivered (partial coverage only), no below-record candidate

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-227`. **Harness PASS 5/5** (`outputs/ptc_phase53_report.json/.txt`).

## Independent base/record verification
- **Base1 n18 n9C1²:** rank6, bad0/117648, **D=1681**, Z5.836946568353, Ea5.802575716507, target3.416919856552; **R2=.522902975302980**, **Rφ=.859365582298271**, RJ=.405259146275290, Rfull=−.094288885041116.
- **Base2 n18 shear-best** K15 rows + `s=[0,0,0,0,2]`, w=(5,5,2), row6 [0|L]: rank6, pivots `[0,1,2,5,12,15]`, bad0/117648, **D=1551** (=423+564+564), Z5.836946568353, Ea5.582672989202, target3.287427363537; **R2=.513544025630759**, **Rφ=.866100712550496**, RJ=.414234249963138, Rfull=.000869261739273.
- **n21 Base1 s=0 record** (K18 Base1⊕line L=(1,2,3)): rank7, pivots `[0,1,6,9,10,15,18]`, **bad0/823542**, **D=5043**, Z7.832192218161, Ea6.566823679619, target3.866956903558; **R2=.604154186391732**, **Rφ=1.011856245252002**, RJ=.486510357363846, Rfull=−.013037673952459 — matches n21 record.
- **n21 Base2 s=0 product:** rank7, pivots `[0,1,2,5,12,15,18]`, bad0/823542, **D=4653**, R2=.594795236719584, **Rφ=1.018591375504273**, RJ=.495485461051650, Rfull=.082120472827937 — additive `.866100712550+.152490662954`, above record `.011856245252`; no below.

## Audit — no full scan completed; all partial/honest
- **w1 `n21_shear_scan.json`:** status `partial_full_scan_not_completed`; K18 D1681/Rφ `.859365582298`, K21 s0 D5043/R2 `.60415418639161`/Rφ `1.01185624525192`/RJ `.48651035736372`/Rfull `−.01303767395246` match independent; **hitting brute all117648 K18 / all823542 K21base True**; **s↔−s symmetry max diff 1.78e−15**; full117649, canonical58825; **only 2500/58825 canonical rows (4.25%) before kill**; best seen s0 Rφ1.01185624525191, bestR2 `.539781145691`; observed D sample5043–9745; no below/n9/negative; projected896s. Partial, no full claim.
- **w2 `01_probe_n21.json`:** Base2 K18 D1551/R2 `.51354402563073`/Rφ `.86610071255048` verified; **only 3 shears evaluated** (s0,e5,e4) of117649; s0 D4653/R2 `.5947952367193801`/Rφ `1.0185913755041374` matches independent; e5 Rφ1.1451,e4 Rφ1.2471 above; `full_scan_complete=False`, below-record/n9/any≤0 all False; honest partial.
- **w3 `01_n21_shear_theory.json`:** correct: Base1 D18zero1681,Z5.836946568353,Rφ.859365582298,R2.522902975303,line D3,Rφ.152490662954; **117649 effective shear classes**, `D21(s)=D18zero+N_s+N_{−s}`, D21 min4723,max9873,hist; s0 D5043 record; Base1 convolution formula; no numerical full scan/overclaim.
- **w4 `n21_shear.json`:** **partial** — full117649 scan NOT completed; only **5 samples** (s0,e0,e1,e2,e3), base1 only; s0 D5043,R2 `.6041541863916136` matches exact additive; **Rφ1.011864730003838 is +8.5e−6 ABOVE exact record `1.011856245252`** (φ-grid artifact flagged); other samples above; best_sampled s0; no base2/order/local, no below/negative.
- **No full117649/58825 canonical scan and no best shear below n21 record `1.011856245252`, below n9 `.429682791149`, or Rφ≤0 was delivered**; only s0 bases/products verified. No all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase53_harness.py`.
