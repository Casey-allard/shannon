# c7-e-w4 — Phase 36: n21 7D hitting subspaces; MITM 10+11 D-trie direct sums; no drop below n9, no R2/Rφ≤0

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 36; same roster) |
| Target | n21 7D hitting K≤F7^21; MITM 10+11 D-trie R2/Rφ; direct sums, shears/permutations, greedy covers; seek below n9 `.006290758767` / Rφ `.429682791149` or negative |
| Status | **No R2≤0/Rφ≤0 and no drop below n9.** Direct sums evaluated via MITM D-trie: min n21 R2 **`.067784974717`** at n12(K*⊕K*)⊕n9best (and equivalent n9best⊕K*⊕K*, n15(K*⊕n9best)⊕K*); min Rφ **`1.137074398132`** at K*³⊕line. All positive and far above n9 baselines. **Shears/order permutations/random greedy 7D covers were not completed before deadline**; coverage is 6 direct sums only (partial). EOH out of scope; corridor unchanged. |

## 1. MITM 10+11 D-trie n21

`D=K⊥∩{0,±1}^21` built by meet-in-the-middle split10+11: enumerate
3^10=59049 and 3^11=177147 offset vectors, synd=Kd∈F7^7, match opposite
syndromes; D sizes direct sums 3993–4719. Row weights `W_d=u1^{wt(d)}`,
`Z=ΣW_d`, D-trie computes `R2`, `Rφ`, target; `H−L=14ln7−21lnθ=2.0582424476`.
`scripts/01_hitting7d_n21.py`, `outputs/hitting7d_n21.json`. Direct sums hit
by construction (dim7; all component hitting subspaces); MITM values agree
with tensor additivity.

## 2. Direct sums evaluated (n21 dim7)

| construction | D | R2 | Rφ | additive check |
|---|---:|---:|---:|---|
| **n9best²⊕L3** | 4563 | .093832728623 | 1.185353812145 | 2×.006290758767+.081251211=.093832729 |
| **n12(K*²)⊕n9best** | 4719 | **.067784974717** | 1.172820731408 | .061494216+.006290759=.067784975 |
| **n9best⊕K*⊕K*** | 4719 | .067784974717 | 1.172820731408 | .006290759+2×.030747108=.067784975 |
| n18(n9best²)⊕L3 | 4563 | .093832728623 | 1.185353812145 | same n9best²⊕line |
| n15(K*⊕n9best)⊕K* | 4719 | .067784974717 | 1.172820731408 | .037037867+.030747108=.067784975 |
| **K*³⊕L3** | 3993 | .173492535014 | **1.137074398132** | 3×.030747108+.081251211=.173492535 |

All R2/Rφ positive. n21 R2 min saved `.0677849747` > n9 `.0062907588`;
Rφ min `1.137074398` > n9 `.429682791`. Other candidate constructions from
the brief (n18bestR2⊕line etc) equal or exceed these; n12 PodS best-R2
`.043910864` + n9best would give `.050201623` if using that order-min
n12 variant, still > n9 (not independently evaluated here).

## 3. Coverage / status

Only **6 direct-sum bases** were evaluated by MITM (all positive). Random
shears/twists, coordinate/order permutations around n9best²⊕line,
n12K*K*⊕n9best, n18⊕line and random 21-column greedy covers were **not
completed** before deadline; no claim of n21 global minimum. No R2/Rφ≤0;
no drop below n9 baseline; no new counterexample. No uniform proof; no
unconditional Θ claim; EOH out of scope; corridor unchanged.

## 4. Artifacts

* `scripts/01_hitting7d_n21.py` → `outputs/hitting7d_n21.json`, `.log`
Read-only inputs: n6/n9/n12/n15 bases and prior values. Only this member
dir written; no pycache; no git.
