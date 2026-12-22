# c7-e-w3 — Phase 50: why 343 n12 shears, D/trie profiles, order dependence and Rphi effects; relation to D141 `.569253`

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-218`) |
| Phase-50 target | theory 343 shear structure/order dependence/Rphi effects; why343; possible lower bound/drop mechanism; relation n12 D141 `.569253`; no overclaim |
| Status | `partial` — theory + D-profile enumeration. n12 shear construction recovered from Phase44/45 scripts: `K12={(v,φ(v)):v∈K9}⊕{(0,tL)}` with `L=(1,2,3)` hitting line and **arbitrary linear `φ∈Hom(K9,F7^3)`**; first block `K9` is hitting so every nonzero `v∈K9` hits in first9 coords regardless of φ, and `tL` hits for all nonzero t. `D3=L⊥∩{0,±1}^3={0,±v}`, `v=(1,1,6)`, `L·v=0`; `D12` depends on φ only through the three scalar evaluations/syndrome shift `s∈F7^3`, giving **7^3=343** shear classes (though `|Hom|=7^9`, D/R values collapse to343). For C1 n9 base: D9zero41; across343 shears **D size ranges119–169**, histogram min119 at `s=(3,5,0)` (2 shears), max169 at `s=(0,0,3)` (44), D141 occurs in range (record); **Z=3.241831803465 is constant across all343 shears** (though D varies). D size not monotone with Rphi: no lower bound from D; target/Ea/sequential collisions also change. Order permutations preserve D/Z/weights/Ea/target/Cfull/Rfull/H−L but change sequential R2/Rphi/RJ; D141 `.569253308209` is a shear plane with optimized order (prior `.573899143626`, drop .004646), not a new D/invariant. Rphi remains positive; no proof any shear/order reaches n9 `.429682791149` or ≤0; all sampled above; no actual Rphi scan in this theory member (w1/w2/w4). |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. The 343-shear construction (`scripts/01_shear_theory.py` → `outputs/01_shear_theory.json`)

Recovered from prior `01_n12_shear_scan.py`/`01_witness_structure.py`: for n9 hitting plane `K9` (dim3) and hitting line `L=(1,2,3)` in F7^3,
```
K12 = { (v, φ(v)) : v∈K9 } ⊕ { (0, tL) : t∈F7 },
```
with `φ∈Hom(K9,F7^3)`. Every nonzero multiple of `L=(1,2,3)` has a coordinate in `{3,4}` (multiples: (1,2,3),(2,4,6),(3,6,2),(4,1,5),(5,3,1),(6,5,4)), so the line part is hitting. If `v∈K9` is nonzero, `v` itself has a coordinate3/4 since K9 is hitting, so `(v,φ(v))` hits in its first9 coordinates independent of φ. Thus **every linear φ gives a rank4 hitting K12** (2400/2400 nonzero words).

**Why only 343 classes:** `D3=L⊥∩{0,±1}^3={0,±v}` with `v=(1,1,6)` (`1+2+18=21≡0`). For `d3=0`, the condition is `K9 d9=0` ⇒ `D9zero` size41. For `d3=±v`, the required K9 syndrome is `∓φ(v)` (componentwise evaluations φ_i(v)=s_i); only the 3-vector `s∈F7^3` matters for the offset multiset. Hence `7^3=343` distinct D/R shear classes, even though `|Hom(K9,F7^3)|=7^9`; the scan fixes φ columns to `s_i e1` as representatives. 343 is forced by `dim K9=3`/syndrome space `F7^3`, not an accident.

For the C1 n9 Rphi-min base (`K rows [[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`), D-profile over all343 shears:
- D size histogram: `{119:2,123:3,125:4,127:6,129:10,131:4,133:8,135:4,137:8,143:2,145:4,147:10,149:4,151:14,153:22,155:22,157:26,159:28,161:54,163:20,165:24,167:20,169:44}`;
- D min **119** at `s=(3,5,0)` (two shears), D max **169** at `s=(0,0,3)`;
- **`Z=Σ_d u^{wt(d)}=3.241831803464918` is constant across all343 shears** (same float value as earlier n12/n9 constructions), while D size/distribution varies. So Z alone is not a shear discriminant; D profile/weights/order matter.

---

## 2. Order dependence and relation to n12 D141 `.569253308209`

Coordinate permutations preserve `D` (as a set up to relabeling), `Z`, weight multiset, `E[a]`, `target`, `C_full`, `R_full`, `H−L`, rank and hitting, but **R2/Rphi/RJ are order-dependent** via prefix conditional collisions. Thus shear and order are independent levers:

- 343 shears vary D profile/weights/target and the kernel; a shear class has fixed D (e.g. D141).
- For a fixed sheared D, `12!` coordinate orders change sequential `C_i`; order optimization on the D141 Rphi-best plane lowered Rphi from prior `.573899143626` to **`.569253308209`** (drop `.004646`), with R2 `.341589236`, D141 (Phase47 synthesis). This is not a new D or invariant; it is the same D141 shear plane with better order.
- Outer record `.569253` remains far above n9 `.429682791149`, and Rphi positive. Other shear D sizes 119–169: D size alone gives no monotonic lower bound (D119 is smaller than D141 but Rphi not necessarily lower; D169 larger; target/order also matter).

---

## 3. Rphi effects, possible lower bound and drop mechanism

- `Rphi=Σ_iEφ(C_i)−target`; shear changes D multiset, weights, `Z` (constant here), `E[a]`/target, `C_full` and conditional kernels. Target `=E[a]ln1/u`; larger/smaller D or Z does not order Rphi. No D-size/Z lower bound; only general `Rphi≥R2≥RJ`, `Rphi≥−target`, `Rphi≤H−L` (and φ≥−lnC) hold.
- **Possible drop mechanism:** a shear/order can create a smaller/structured D profile or more deterministic/high-collision tails, delay collision decay, and/or lower `target`; order then rearranges conditional phi penalties. This is heuristic; no proof a shear/order beats the current record or n9 or reaches ≤0. All tested Rphi values remain positive; n9 `.429682791149` remains the lowest n9 value. `D141` record `.569253` is positive and above n9; no obstruction theorem to further drop and no negative found.
- Coverage in this theory member: all343 shear classes' D profiles for C1 base computed; **no R2/Rphi evaluation of these shears/orders performed here**—w1/w2/w4 scan/evaluate exact values for many bases and order variants. No new best/negative claimed; no invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase50/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_shear_theory.py` → `outputs/01_shear_theory.json`, `outputs/01_run.log` | shear construction/why343 theory, D3/B3 and D9zero verification, all343 D-size histogram/min/max and constant-Z verification, order/D141 relation and Rphi/drop-mechanism theory |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase44/45 shear scripts, phase47 synthesis (D141 Rphi records), phase49 synthesis, phase50 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Shear construction K12=(v,φ(v))⊕(0,tL), L=(1,2,3) hitting; every linear φ gives rank4 hitting K12; D3={0,±v}, v=(1,1,6), L·v=0; D depends on φ only via s∈F7^3 ⇒343 classes (not7^9) | derivation+verification | §1; `01_shear_theory.json` |
| C1 base all343 D sizes119–169 (hist as listed), min119 at s=(3,5,0), max169 at s=(0,0,3); Z=3.241831803465 constant across all343 | exact enumeration | §1; JSON |
| Coordinate permutations preserve D/Z/weights/Ea/target/Cfull/Rfull/H−L but not R2/Rphi/RJ; D141 Rphi .569253308209 is D141 shear plane + optimized order (prior .573899143626), not new D; D-size no monotonic bound | order theory + prior record | §2 |
| Rphi positive, n9 .429682791149 lowest; possible drop via structured D/target/tails/order heuristic; no proof/obstruction; no Rphi scan/evaluation here (w1/w2/w4) | **OPEN** | §3; blocker |
| Any Θ(C7) corridor movement | none | — |
