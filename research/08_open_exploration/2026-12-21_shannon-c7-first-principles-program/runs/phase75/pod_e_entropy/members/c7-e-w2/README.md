# c7-e-w2 — Phase 75 independent construction & exact verification of n24 = n21 D7633 ⊕ line(1,2,3)

**Verdict: PASS — 41/41 independent checks, `all_pass=true`.**
New n24 record: **Rφ = 1.1131703946954543636752323218…** (Decimal80), float64
`1.1131703946955591` (hex `0x1.1cf8bc2817c44p+0`), rank **8**, pivots
`[0,1,2,3,4,5,13,21]`, hitting **bad 0 / 5,764,800** nonzero words,
**D = 22,899 = 7,633 × 3** (exact, independent direct 12+12 MITM on n24).

Reproduce (pinned python):

```bash
cd runs/phase75/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/n24_verify.py
# → 41/41 PASS, ~31 s (includes dense F7^8 DP and Decimal80 tries)
/opt/homebrew/opt/python@3.15/bin/python3 -B scripts/build_submission.py
```

All code is standalone in [`scripts/n24_verify.py`](scripts/n24_verify.py); it
imports no peer library. Working files are only under this member directory.

## 1. Construction (verified literally)

`K24 = block_diag(K21_D7633, [1,2,3])` — the 7 canonical RREF n21 rows from
`PHASE75_BRIEF.md` padded with `[0,0,0]`, plus row `[0^21,1,2,3]`.

| item | result |
|---|---|
| shape | 8 × 24 over F7 |
| rank | **8** (7 + 1) |
| pivots | **[0,1,2,3,4,5,13,21]** |
| RREF(K24) == K24 | **true** (canonical identity rows) |
| n21 block | rank 7, pivots [0,1,2,3,4,5,13], D = 7633, bad 0 / 823542 |
| line block | rank 1, pivot [0], D = 3, bad 0 / 6 |

### Exhaustive hitting (brute over all 7^8 rowspace words)

Enumerated all 7^8 = 5,764,801 coefficient vectors in chunks, formed all 24
coordinates, and tested for a coordinate in {3,4}:

- total nonzero words: **5,764,800**
- **bad nonzero words: 0**, hit nonzero: 5,764,800
- the zero word is the only non-hitting word (expected).

## 2. Exact D = {d ∈ {−1,0,1}^24 : K24 dᵀ = 0 mod 7}

Computed independently by a **direct 12+12 MITM on K24 itself** (not assuming
the product): 3^12 = 531,441 box vectors per side, full F7^8 syndrome keys via
base-7 integer keys → 2,187 common syndromes and **22,899 matched pairs**.

- D24 size **22,899**; D21 direct 10+11 MITM size **7,633**;
  D3 by {-1,0,1}^3 enumeration = `{(0,0,0),(1,1,−1),(−1,−1,1)}` (size 3).
- **Cartesian equality**: `D24 == D21 × D3` lexicographically, exactly
  (22,899 rows each, symmetric difference 0). Hence D = 7633·3 = 22,899.
- Integrity: every D24 row is in `ker_F7(K24)` (0 nonzero syndromes), entries
  are in {−1,0,1}, rows unique; lex digest is in `outputs/02_D_exact.json`.
- Weight histogram sum = 22,899 and equals the convolution of the factor
  histograms. An **independent dense DP over F7^8** (syndrome-state exact
  integer counts, 22.8 s) reproduced the identical full weight histogram:
  `{0:1, 3:4, 4:6, 5:14, 6:18, 7:50, 8:104, 9:172, 10:330, 11:514, 12:858,
  13:1306, 14:1762, 15:2464, 16:2932, 17:3038, 18:3126, 19:2846, 20:1964,
  21:958, 22:348, 23:80, 24:4}`.

## 3. Full product-D trie metrics (float64, two independent tries)

Direct full 24-level prefix-trie over all 22,899 D rows, in natural factor order
(n21 columns first, then line columns). Two independent implementations — a
numpy prefix-code trie and a pure-Python dict trie — agree to ≤ 1.55e−12 on
all metrics and ≤ 5.7e−13 on every per-level EC/EL/EP.

| metric | n24 full (float64) | n21 D7633 | line(1,2,3) | n21+line |
|---|---:|---:|---:|---:|
| Rφ | **1.1131703946955591** | 0.9606797317418252 | 0.15249066295365005 | 1.1131703946954752 |
| R₂ | **0.7010905112053276** | 0.6198393001165350 | 0.08125121108865258 | 0.7010905112051876 |
| R_J | **0.5174854656298393** | 0.4362342545409712 | 0.08125121108865213 | 0.5174854656296233 |
| R_full | **−0.41289227904561443** | −0.4941434901343782 | 0.08125121108865258 | −0.4128922790457256 |
| H−L = ln Z | **2.3522770829637265** | 2.0582424475931750 | 0.2940346353704521 | 2.3522770829636271 |
| Ea | **8.303733947128269** | 7.539485984017239 | 0.7642479631112007 | 8.3037339471284397 |
| target | **4.889758409657669** | 4.439721362652053 | 0.4500370470057176 | 4.889758409657771 |
| C_full | **0.011368986302899823** | 0.01934003706397185 | 0.5878471827791364 | 0.0113689863028999 |
| Z | **10.509473441956604** | 7.832192218161072 | 1.3418303776543588 | 10.5094734419566 |

Float64 additivity: max |full − (n21+line)| = **2.16e−13** across
Rφ, R₂, R_J, R_full, H−L, Ea, target, ln Z, ln C_full; Z multiplicative
relative diff 4.44e−16; C_full multiplicative relative diff −9.66e−15.

## 4. Decimal80 (authoritative) and additivity

Own Decimal implementation (π via Machin, Taylor cos/sin, Decimal `ln`/`sqrt`;
context precision 80 for the tries; 88 for the additivity sums). Full 24-level
trie over all 22,899 rows = 170,942 nodes (3.8 s). Decimal80 values:

```
R_phi   1.1131703946954543636752323218165418627416761785127515261138910580845466376871271
R2      0.7010905112051838968643374865917004170899948021018680329330903761471192922568143
R_J     0.5174854656296632695537475951141670233924578411729300162634895675222531019418307
R_full -0.4128922790457310533522163993131885936111385392900835697516336156733456156305884
HminusL 2.3522770829636175285305137549711279026677717563532328590595561102326733851211415
Ea      8.3037339471284523716398783075062042570995358784398179300548397484599814463106221
target  4.8897584096577785792506590005937240401024761694496010288484568561635864185867566
Z       10.509473441956600183053041368687689075358434600677376043761264458343889234476168
C_full  0.011368986302899902262966184244586916138987533965407812105822662893045668402270671
```

Decimal80 factor values (n21 Rφ `0.960679731741804039641…` matches the brief's
Decimal80 to 7.86e−72; line Rφ `0.152490662953650324034…`). Additivity at
Decimal80:

- max |full − (n21+line)| over the 7 additive metrics = **7.89e−76**
  (Rφ diff 8.49e−77, R₂ 1.15e−76, R_J 7.89e−76, R_full 2.31e−76,
  H−L 2.22e−76, Ea 2.82e−76, target 1.66e−76).
- ln Z additive diff 2.31e−77; ln C_full diff 6.47e−77.
- Z product diff 2.43e−76; C_full product diff −7.35e−79.

The brief's approximate `C_full ≈ .01136835` is a rounding slip: the exact
factor product is `0.019340037063971806653… × 0.587847182779136148737… =
0.011368986302899902263…`, identical to the direct full-D24 C_full above.

## 5. Comparison with old n24 record (pinned: Rφ 1.1169961080014525, D 22759)

Old n24: rank 8, pivots [0,1,2,3,5,9,18,19], D 22759, Rφ 1.1169961080014525
(range …00138–…00145), R₂ 0.6929631464546269, R_J 0.5174412455217761,
R_full −0.3179634361563171, H−L 2.3522770829636181, Ea 8.1302349818002639,
target 4.7875913568376651, C_full 0.0114515759524865, Z 10.5094734419566045.

| metric | new n24 | old n24 | new − old |
|---|---:|---:|---:|
| Rφ | 1.1131703946954544 | 1.1169961080014525 | **−0.003825713306** (improves) |
| R₂ | 0.7010905112051839 | 0.6929631464546269 | **+0.008127364750557** (worse) |
| R_J | 0.5174854656296633 | 0.5174412455217761 | **+0.000044220107887** (worse) |
| R_full | −0.4128922790457311 | −0.3179634361563171 | **−0.094928842889414** (more negative) |
| H−L | 2.3522770829636175 | 2.3522770829636181 | −5.7e−16 (unchanged; Z identical) |
| Ea | 8.3037339471284524 | 8.1302349818002639 | +0.173498965328188 |
| target | 4.8897584096577786 | 4.7875913568376651 | +0.102167052820113 |
| C_full | 0.0113689863028999 | 0.0114515759524865 | −0.000082589649587 |
| Z | 10.5094734419566002 | 10.5094734419566045 | −4.3e−15 |

D increases 22,759 → 22,899 (+140). Rφ improvement vs old = **0.003825713306**
(Decimal: 0.003825713305998136), matching the brief's ≈.003825713306.

**Trade-offs:** Rφ and R_full improve (new n24 records), but R₂ worsens by
+0.008127364750557 and R_J worsens slightly by +4.422e−5; Z / H−L are unchanged
(same weight enumerator as the old n24), while target/Ea rise by +0.1022 /
+0.1735. Thus new n24 is **not Pareto-dominating over all metrics**; it is a
clear Rφ record and a more negative R_full, at the cost of R₂ and R_J.

## 6. Files / receipt

- `scripts/n24_verify.py` — standalone verification (sections A–E).
- `scripts/build_submission.py` — assembles `submission.json` + `outputs/manifest_sha256.json`.
- `submission.json` — concise machine-readable verdict, construction, metrics, checks.
- `outputs/01_structure_hitting.json`, `02_D_exact.json`,
  `03_stats_float_additivity.json`, `04_stats_decimal.json`,
  `05_old_n24_comparison.json`, `06_checks.json`, `final_summary.json`,
  `run_full.log`, `manifest_sha256.json`.

Scope: finite n24 construction/verification only. No all-n theorem, no
unconditional Θ(C7) claim, corridor unchanged; EOH out of scope. Old n24 values
are the brief/ledger-pinned values used for comparison, not re-derived here.
