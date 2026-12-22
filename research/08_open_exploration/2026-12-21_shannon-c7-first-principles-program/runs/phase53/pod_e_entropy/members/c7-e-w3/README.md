# c7-e-w3 — Phase 53: n21 F7^6 shear family theory; 117649s↔−s symmetry, exact Base1 D/Z enumeration by convolution

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-227`) |
| Phase-53 target | theory F7^6 (117649) shear family s↔−s, D/trie/kernel/order effects, bounds/lowering, relation n21 record1.011856245252/n9; carefully enumerate D or flag; no overclaim |
| Status | `partial` — theory + **exact D/Z enumeration for Base1 n9C1² over all 117649 shears** via n9 syndrome convolution; no R2/Rphi evaluation of the 117649 shears in this theory member (w1/w2/w4). Construction `K21={(v,φ(v)):v∈K18}⊕{(0,tL)}`, L=(1,2,3), V=(1,1,6); every linear φ gives rank7 hitting K21; effective `s∈F7^6`, **7^6=117649** classes. `D21(s)=D18zero+N_s+N_{−s}`, `Z21(s)=Z18zero+u1^3(Q_s+Q_{−s})`. For Base1 K18=n9C1², n9 counts factor: `N_(s1,s2)=A_s1A_s2`, `Q=Q_s1Q_s2`, `A0=41`,`Q0=2.415977352616`, D18zero1681,Z18zero5.836946568. Enumerated all117649: **D range 4723–9873**, 268 distinct values, **min4723 at s=((3,5,0),(3,5,0))**, max9873 at `((0,0,3),(0,0,3))`; product s=0 D=5043 (record) is **not** the minimum (unlike n18 product min1269); per-coordinate min aligns with n12 C1 shear s=(3,5,0), D119. **Z21=7.832192218161 constant** across all shears. `s↔−s` symmetry pairs shears (last-block sign flip), canonical classes `(117649−1)/2+1=**58825**`; no Rphi eval here. Base2 n18 D1551 rows **not enumerated** (flagged; would need its K18 syndrome counts); its s=0 product Rphi `1.018591375504` above record. n21 record `1.011856245252` = n9C1²+line, far above n9 `.429682791149`; n18 record `.859365582298` lower. No proof any shear/order beats record/n9/≤0; all tested positive; no new best/negative; no Θ claim. |
| Corridor | unchanged; EOH out of scope. |

---

## 1. Construction and F7^6 effective shears (`scripts/01_n21_shear_theory.py` → `outputs/01_n21_shear_theory.json`)

`K21 = {(v, φ(v)) : v∈K18} ⊕ {(0, tL) : t∈F7}`, `L=(1,2,3)` hitting, `V=(1,1,6)`, `D3={0,±V}`. K18 rank6 hitting ⇒ any nonzero `v∈K18` hits in first18 coordinates independent of φ; `tL` hits nonzero t; so every linear φ gives **rank7 hitting K21**. φ has 18 parameters but D/trie depends only on six syndrome evaluations `s∈F7^6` ⇒ **7^6=117649** effective shear classes. `s=0` gives direct product K18⊕line.

**D/Z decomposition:** `d3=0` requires K18 d18=0 ⇒ D18zero; `d3=±V` requires K18 syndrome `∓s`; with `N_s=#{d18∈box3^18:K18d18=s}`, `Q_s=Σu1^wt`:
```
D21(s)=D18zero+N_s+N_{-s},   Z21(s)=Z18zero+u1^3(Q_s+Q_{-s}).
```

---

## 2. Base1 n9C1²: exact enumeration of all 117649 shears (convolution)

For Base1 K18 = n9C1 × n9C1 block diagonal, box syndromes factor:
`N_{(s1,s2)}=A_{s1}A_{s2}`, `Q_{(s1,s2)}=Q_{s1}Q_{s2}`, where over n9 box `A_t=#{d9∈{0,±1}^9:K9d9=t}`, `Q_t=Σ u1^wt`.
Computed from 3^9=19683 offsets: `A0=41`, `Q0=2.415977352616`, `sum A=19683`, A range39–64, Q range2.4159773–2.4159774. Hence `D18zero=41²=1681`, `Z18zero=Q0²=5.836946568353`, `u1^3=.170915188827`.

All `117649=343²` shears enumerated exactly (no 3^21 box loop):
- **D21 range 4723–9873**, **268 distinct D values**; full histogram in JSON.
- **min D=4723** at `s=((3,5,0),(3,5,0))` (same per-coordinate pattern as n12 C1 min-D shear s=(3,5,0), D119; here combined with n9 square and line);
- **max D=9873** at `s=((0,0,3),(0,0,3))` (n12 C1 max-D s=(0,0,3), D169);
- product **s=0 has D=5043** (3·1681), the current n21 record value; it is **not** the D minimum (unlike n18 Base K15 where product D1269 was min). Consequently D-min does not identify product/record; no D-size/Rphi monotonic bound.
- **Z21=7.832192218161 constant** across all117649 shears (float spread ~3e-15) while D varies.

**Base2 flag:** n18 shear-best D1551 rows (s=(0,0,0,0,5)/(…,2), K15 D141⊕line family) were not enumerated here; its `D21` profile requires K18 syndrome counts over 3^18 and may have different D min/max. Its `s=0` product Rphi is `.866100712550+.152490662954=**1.018591375504**`, above current record `1.011856245252`. Only Base1 D profile is exact here.

---

## 3. s↔−s symmetry, kernel, order effects

- **Symmetry:** replacing `s→−s` swaps N_s/N_-s and Q_s/Q_-s; offset sets map by sign flip of last3 coordinates `d3→−d3` (`±V` swap). Box/W invariant; coordinate-sign flip preserves every prefix collision, hence `R2/Rphi/RJ/Rfull(s)=Rphi(−s)` exactly (assuming standard last-block sign bijection). `s=0` fixed; nonzero pairs ⇒ canonical classes `1+(117649−1)/2=**58825**`. This halves scan/optimization work; no Rphi eval in this theory member.
- **Kernel/trie:** shear changes D profile weights and transition groups; nonzero shear makes trie non-product. `Rphi` not additive; only s=0 finite direct sum product has `Rphi=1.011856245252` (and Base2 product1.018591375504). D sizes5000–10000 imply heavier/less sparse D than n12/n15 products; D alone no monotone Rphi bound.
- **Order:** coordinate permutations preserve D relabeled, Z, weight multiset, Ea, target, Cfull, Rfull, H−L but change sequential R2/Rphi/RJ; interleaving breaks block additivity. Order optimization lowered n12/n15 Rphi; n21 order variants relevant even at s=0 product, not evaluated here.

---

## 4. Bounds/lowering, relation to records/n9; no overclaim

- General bounds only: `Rphi≥R2≥RJ`, `Rphi≥−target`, `Rphi≤H−L`; no sharp lower bound or obstruction theorem.
- Current n21 record `**1.011856245252**` = n9C1² Rphi `.859365582298` + line `.152490662954`, D5043,R2 `.604154186392`. Base2 product1.018591375504 above. n18 record `.859365582298` is lower; n9 `.429682791149` much lower (current overall n9 target; n3/n6 even lower).
- Possible lower mechanism: shear with D min4723 (smaller than product5043) could alter tails/target; or order optimization; or Base2 shear family. No monotonic D guarantee; no proof any of117649 shears/orders beats record, n9, or zero; all tested prior positive. No new measured best/negative in this theory member; w1/w2/w4 scan/evaluate exact Rphi. No invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Artifacts

Under `runs/phase53/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_n21_shear_theory.py` → `outputs/01_n21_shear_theory.json`, `outputs/01_run.log` | n9 syndrome counts A/Q, Base1 all117649-shear D21/Z21 exact convolution enumeration (range/hist/min/max/Z), shear construction/symmetry/kernel/order/bounds theory, Base2 flagged |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: Phase51/52 syntheses, phase53 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| n21 shear K21=(v,φ(v))⊕(0,tL); every linear φ rank7 hitting; D/trie depends on6 syndrome evaluations s∈F7^6 ⇒117649 effective classes; D21=D18zero+N_s+N_-s, Z21=Z18zero+u1^3(Q_s+Q_-s) | derivation+verification of Base1 counts | §1; JSON |
| Base1 n9C1²: A0=41,Q0=2.415977352616,D18zero1681,Z18zero5.836946568; all117649 shears D range4723–9873 (268 values), min4723 at((3,5,0),(3,5,0)), max9873 at((0,0,3),(0,0,3)), product s0 D5043; Z21 constant7.832192218161 | exact convolution enumeration | §2; JSON |
| s↔−s symmetry: R2/Rphi/RJ/Rfull identical by last-block sign flip; canonical classes58825 | theory (no eval) | §3 |
| Base2 D1551 D profile not enumerated (flagged); product Rphi1.018591375504; n21 record1.011856245252=n9C1²+line; n9 .429682791149 lowest | arithmetic/flag | §2–4 |
| Shears/orders Rphi minima below record/n9/≤0 | **OPEN**, w1/w2/w4 | §4; blocker |
| Any Θ(C7) corridor movement | none | — |
