# c7-e-w3 — Phase 52: n18 F7^5 shear-family theory; 16807 effective classes, D/Z profiles, order/additivity, lowering

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-224`) |
| Phase-52 target | theory n18 F7^5 shear family/16807, D/trie/kernel effects, order/additivity, bounds/lowering; relation n18 record `.859365582298`/n9; no overclaim |
| Status | `partial` — theory + exponent/syndrome enumeration; no R2/Rphi evaluation of the16807 shears in this theory member (w1/w2/w4). Verified K15 rows: **rank5, all16806/16806 nonzero codewords hit (0 bad)**. K15 base `D15zero=423`, `Z15zero=4.349988393135`. Shear `K18={(v,φ(v)):v∈K15}⊕{(0,tL)}`, `L=(1,2,3)`, `V=(1,1,6)`, effective syndrome `s∈F7^5`: `D18(s)=423+N_s+N_{-s}`, `Z18(s)=Z15zero+u1^3(Q_s+Q_{-s})`. Over all **16807=7^5** effective shears: **D range 1269–2463**; minimum **1269 at s=0** (direct product K15⊕line, Rphi `.874234634117`, above n18 record), maximum **2463 at s=(1,6,4,6,1)**; **Z18=5.836946568353 constant** across shears (all values equal to float precision), D varies. `s=0` has tiny D; nonzero shears all D≥1377. n18 current record `.859365582298` = n9C1² direct square (R2 `.522902975303`,D1681), untouched. D size no monotonic Rphi bound; shear may in principle lower via tails/target even with larger D; no proof/obstruction; all tested prior positive. No new best/negative here. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. Construction and why 16807 (`scripts/01_n18_shear_theory.py` → `outputs/01_n18_shear_theory.json`)

K15 from Phase51 w5: rank5, hitting 0 bad /16806 nonzero words. `L=(1,2,3)` hitting line, `V=(1,1,6)` with `L·V=0`, `D3={0,±V}`.

```
K18 = { (v, φ(v)) : v∈K15 } ⊕ { (0, tL) : t∈F7 },   φ∈Hom(K15,F7^3).
```
Any nonzero `v∈K15` hits in its first15 coordinates (K15 hitting) independent of φ; `tL` hits all nonzero t. Hence every linear φ gives rank6 hitting K18. A general φ has 15 parameters, but D/trie values depend only on the five syndrome evaluations `s=(φ_i(V))∈F7^5`; `7^5=**16807**` effective shear classes (representative φ_i=s_i w with `w=3^{-1}V=(5,5,2)`). This is the rank5 analogue of n12 7^3 and n15 7^4.

**D/Z decomposition:** offsets `(d15,d3)`:
- `d3=0`: condition `K15 d15=0` ⇒ `D15zero`, size **423**, weighted sum `Z15zero=4.349988393135`;
- `d3=±V`: required syndrome `K15 d15=∓s`; let `N_s=#{d15∈box:K15d15=s}` and `Q_s=Σ_{K15d15=s}u1^wt(d15)`. Then
  `D18(s)=423+N_s+N_{-s}`, `Z18(s)=Z15zero+u1^3(Q_s+Q_{-s})` (extra `u1^3` from `d3=±V`, weight3).
At `s=0`: `D18=3·423=1269`, `Z=Z15zero(1+2u1^3)=5.836946568353`; this is direct product K15⊕line with `Rphi=.721743971163+.152490662954=.874234634117` (above current n18 record).

---

## 2. All 16807 shears: D/Z profile

Chunked enumeration of `box 3^15=14,348,907` offsets with syndrome counts in `F7^5` (verified total counts `14,348,907`, `N_0=423`, `Q_0=4.349988393135`):
- **D18 range 1269–2463**; histogram (full dict in JSON) is broad and concentrated near ~1900–2400;
- minimum **1269 at s=0** (the product); all nonzero shears have D≥1377 (next values1377 etc); maximum **2463 at s=(1,6,4,6,1)** (2 shears);
- **Z18=5.836946568353 constant across all16807 shears** (float spread ~3e-15) while D size varies — Z not a shear discriminant; D profile does vary.
- For other base K15/other hitting lines D profiles would differ; this enumeration is specific to the Phase51 K15 D141⊕line base and L=(1,2,3).

---

## 3. Order, additivity, kernel and Rphi effects

- Direct product s=0: contiguous blocks additive `Rphi=.874234634117`, R2 `.504091657859`, D1269; K15 itself is tensor of D141 K12 and line: Rphi `.569253308209+.152490662954+.152490662954`; block-contiguous order gives additivity. Coordinate permutations preserve D up to relabeling, Z, weight multiset, Ea, target, Cfull, Rfull, H−L but change sequential R2/Rphi/RJ; interleaving breaks block additivity. The n18 record `.859365582298` is n9C1² direct square; its block order direct. Optimizing order can lower Rphi (n12 D141 optimized order dropped `.004646`; n15 predicted/verified drop `.004645835` from factor order), so n18 order variants are relevant even at s=0 product; no n18 order search in this theory member.
- Nonzero shear changes D profile (generally increases D from1269), `E[a]`/target, `C_full`, and the q/kernel transition law; D-trie row kernel weights over offsets become structured by syndrome groups. Rphi is **not additive** under shear; only s=0 product is. Rphi may go up or down; shear changes both target and sequential phi contributions. No monotonic relation between D size and Rphi (Phase50 n12 D119–169; here D1269–2463).
- **Lowering mechanisms:** (i) shear-induced collision/tail structure or target changes, (ii) optimized coordinate order (already gave n12/n15 factor-order drops), (iii) other hitting lines/bases/twists. Current record `.859365582298` is below product `.874234634117` by `.014869051819`, so at this base the whole shear family would need a large drop to beat record; possible in principle, not observed/proved. D minimum at product does not prove Rphi minimum there.
- Bounds only `Rphi≥R2≥RJ`, `Rphi≥−target`, `Rphi≤H−L`; no sharp lower bound/obstruction, no proof any shear/order reaches the n18 record, n9 `.429682791149`, or ≤0. All tested values positive. No Rphi evaluation of these shears in this theory member (w1/w2/w4 full scans); no new best/negative claimed; no invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase52/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_n18_shear_theory.py` → `outputs/01_n18_shear_theory.json`, `outputs/01_run.log` | K15 rank/hitting check, chunked F7^5 syndrome counts N_s/Q_s, all16807 D18/Z18 profile/min/max/hist, construction/order/additivity/lowering theory |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: Phase51 synthesis/K15 rows, phase52 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| K15 rank5, hitting0/16806 bad; D15zero423, Z15zero4.349988393135; shear K18=hom K15 to F7^3 collapse to7^5=16807 classes | verification+derivation | §1; JSON |
| All16807 shears: D18 range1269–2463; min1269 at s=0 product; max2463 at s=(1,6,4,6,1); Z18=5.836946568353 constant; nonzero D≥1377 | exact chunked enumeration | §2; JSON |
| s=0 product Rphi .874234634117 (n15 .721743971163+line .152490662954), above record .859365582298; shear nonadditive; order/perms preserve invariants not sequential sums | theory+arithmetic | §3 |
| D no monotonic Rphi bound; lowering via shears/tails/target/order heuristic; no proof beat record/n9/≤0; no shear Rphi scan here (w1/w2/w4) | **OPEN** | §3; blocker |
| Any Θ(C7) corridor movement | none | — |
