# c7-e-w3 — Phase 51: n15 line/shear extension and n18 twist theory; additivity/order; predicted n15 drop from optimized D141 factor

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-221`) |
| Phase-51 target | theory n15 line/shear extension, n18 twist structure; D/trie/additivity/order; possible lower bound/drop mechanism; relation records `.726389806580`/`.859365582298`/n9; no overclaim |
| Status | `partial` — theory/arithmetic only (no n15/n18 scan/evaluation in this member; w1/w2/w4). n15 extension: direct sum `K12⊕L3` or shear `K15={(v,φ(v)):v∈K12}⊕{(0,tL)}`, `φ` linear `K12→F7^3`; first block K12 hitting and `L=(1,2,3)` hitting ⇒ **every linear φ gives rank5 hitting K15**; `D3={0,±v}`, `v=(1,1,6)`; D15 depends on φ through 4 scalar evaluations ⇒ up to `7^4=2401` D classes (product `φ=0`: `D15=3·D12`). Direct sums additive for contiguous order: `Rphi,R2,RJ,Rfull,H−L` and target add. **Key theory prediction:** current n15 record `.726389806580` = old-order n12 Rphi `.573899143626` + line `.152490662954`; using the newer optimized-order D141 n12 value `.569253308209` as adjacent factor predicts **n15 Rphi `.721743971163`, R2 `.422840446770`, D423**, a drop `.004645835417` (beats current record by 0.64%), *if* the same D141 plane/order can be used as factor and additivity applies; this is an unverified prediction to reproduce w1/w2/w5, not a measured n15 value here. n18: current `.859365582298` = `2·n9C1` direct square (`R2=.522902975302`, D1681); other direct sums n12D141opt⊕n6φ `.866100712555`, n15pred⊕line `.874234634`; twists `K18={(v,φ(v)):v∈K1}⊕K2` preserve hitting when blocks hitting, change D/target/collisions, Rphi not additive; no twist scan here; possible drop no proof/obstruction; all tested positive. No Θ claim. |
| Corridor | unchanged; EOH out of scope. |

---

## 1. n15 line/shear extension (`scripts/01_n15_n18_theory.py` → `outputs/01_n15_n18_theory.json`)

Let `K12≤F7^12` rank4 hitting and `L=(1,2,3)` the hitting line in `F7^3`. Direct sum `K12⊕L3` is rank5 hitting n15. More generally upper-block shear:
```
K15 = { (v, φ(v)) : v∈K12 } ⊕ { (0, tL) : t∈F7 },   φ∈Hom(K12,F7^3) linear.
```
If `v∈K12` nonzero, V's first12 coordinates already hit (K12 hitting) independent of φ; if v=0, `tL` hits for every nonzero t. Thus **every linear φ gives a rank5 hitting K15**.

`L⊥∩{0,±1}^3={0,±v}`, `v=(1,1,6)` (`L·v=21≡0`); `D15` depends on φ via the four scalar evaluations on a K12 basis (syndrome vector `s∈F7^4`), so at most `7^4=2401` distinct D/shear classes; direct product `φ=0` has `D15=D12×D3`, size `3·D12`. Unlike n12 (K9 dim3 →343 classes), n15 has 4 shear parameters.

---

## 2. Additivity, order, and predicted n15 record drop

For contiguous direct-sum blocks, `K⊥=K1⊥×K2⊥`, uniform `p=p1⊗p2`, `D=D1×D2` weights product, prefix trie concatenates, so `R2,Rphi,RJ,Rfull` and target are additive; `H−L` additive. Coordinate order matters for sequential sums: only `D,Z,weights,Ea,target,Cfull,Rfull,H−L` are order-invariant; `R2/Rphi/RJ` change under permutations. Interleaving blocks breaks block-contiguous additivity (tensor additivity needs corresponding order); block order lets one optimize the factor order before product.

Known values:
- `n12` D141 old-order Rphi `.573899143626`; `+ line` `.152490662954` = **`.726389806580`**, exactly current n15 record.
- Newer D141 Rphi-optimized order `.569253308209` (R2 `.341589235681`, D141; Phase47). Using it as the n12 factor and appending the line yields predicted
  - **`Rphi = .569253308209 + .152490662954 = .721743971163`**;
  - `R2=.341589235681+.081251211089=.422840446770`;
  - `D=3·141=423`.
- Predicted drop vs current n15 record: `.726389806580−.721743971163=** .004645835417**` (0.64%).

**Caveat/no overclaim:** this is a conditional arithmetic/additivity prediction, not measured here. It assumes the n12 D141 Rphi-optimized crystal/order can be placed as a contiguous factor with the line appended and that the n12 record value is exact on that same plane/order. w1/w2/w5 must reproduce the actual n15 D-trie/Rphi; if confirmed, current n15 record is stale (used old n12 order) and should be updated to ≈`.721743971163`; if not confirmed, the discrepancy pinpoints hidden order/D dependence or record inconsistency. No claim below n9 `.429682791149` (prediction still far above) or ≤0.

---

## 3. n18 direct sums and twist structure

- `n9C1²` (direct square of n9 Rphi-min C1, block order): `Rphi=2×.429682791149=**.859365582298**`, `R2=2×.261451487651=.522902975302`, `D=41²=1681`; matches current n18 record. `n9best²` Rphi `1.032863149578`.
- Other direct sums: n12D141opt⊕n6φ `Rphi=.569253308209+.296847404346=.866100712555` (> .8593656); n15pred⊕line `.721743971+.152490663=.874234634` (>record); n12old⊕n6φ `.870746548` etc.
- **Twists:** for blocks `K1≤F7^{m1}`, `K2≤F7^{m2}` both hitting, `K18={(v,φ(v)):v∈K1}⊕{0}⊕K2` (upper-block linear φ into later coordinates); if v≠0 first block hits, if v=0 second block hits, so any linear twist preserves hitting/rank=dim1+dim2. Twists change D from product, target and conditional kernels; `Rphi` is **not additive** under twists and can in principle be lower or higher. n12 non-product shears beat literal product R2 (`2a`), and D141 record is non-product/optimized-order, so twist-based n18 lowering is plausible; no proof any twist beats `.859365582298` or reaches n9/zero; no twist scan/evaluation in this theory member (w2/w4). Current n18 record remains non-twisted n9C1².

---

## 4. Possible lower bound/drop mechanism; relation to n9

- Only general bounds: `Rphi≥R2≥RJ`, `Rphi≥−target`, `Rphi≤H−L`; no sharp lower bound for n15/n18, no obstruction theorem. All tested values positive.
- Lowering mechanisms: (i) **optimized-order factors in direct sums** (n15 prediction `.721743971`, a concrete arithmetic candidate), (ii) shear/twist parameters changing D/tails/target (n15 up to2401 classes; n18 twist space large), (iii) global coordinate order optimization. D size alone is not monotone (Phase50 D119–169 for n12); Z can be constant while D/Rphi vary. No proof these reach n9 `.429682791149` or Rphi≤0; no new measured best in this member.
- Relation to n9: predicted n15 `.721743971` is still ~1.68× n9 Rphi; n18 direct `.859365582298` ~2× n9; both far above n9; n9 remains tightest tested. No invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Artifacts

Under `runs/phase51/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_n15_n18_theory.py` → `outputs/01_n15_n18_theory.json`, `outputs/01_run.log` | n15 shear construction/rank-hitting argument, D/shear class count, additivity/order formulas, predicted n15 `.721743971163`/R2 `.422840446770`/D423, n18 direct-sum/twist theory and lower-bound caveats |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: Phase47/49/50 syntheses, phase51 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| n15 shear K15=(v,φ(v))⊕(0,tL); every linear φ rank5 hitting; D3={0,±v}; up to7^4=2401 D classes; product φ0 D=3·D12 | derivation | §1; JSON |
| Direct sums contiguous additive R2/Rphi/RJ/Rfull/H−L/target; order permutations preserve invariants not sequential sums | theory | §2 |
| Current n15 record .72638980658 = old n12 order .573899143626 + line .152490662954; optimized D141 factor predicts n15 .721743971163 (drop .004645835417), R2 .422840446770,D423 | arithmetic prediction, unverified | §2; JSON |
| n18 record .859365582298=2×n9C1 Rphi, R2 .522902975302,D1681; other direct sums higher; twists preserve hitting but Rphi nonadditive, possible lower unknown | theory/arithmetic | §3 |
| Twist/shear scan minima below records/n9/≤0; lower-bound proof | **OPEN**, w1/w2/w4 | §3–4; blocker |
| Any Θ(C7) corridor movement | none | — |
