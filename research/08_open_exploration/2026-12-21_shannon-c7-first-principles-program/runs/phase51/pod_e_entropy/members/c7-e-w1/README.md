# c7-e-w1 — Phase 51: n12 D141 verified; n15 product/new record `.721743971163`; all2401 D141 shears scanned

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 51 (`task-221`) |
| Target | Locate/verify n12 D141 rows and n15 shear/line construction; reproduce n15 product; scan all shears/lines from D141 and n9 best bases; exact rank5/hitting16806/D-trie/Rphi/R2; seek below n15 `.726389806580` or n9 `.429682791149`/≤0 |
| Status | **NEW n15 Rphi RECORD `.721743971162774` (D423, R2 `.422840446770`, rank5, hitting bad0/16806) = K12 D141 ordered ⊕ L3; below brief target `.726389806580` by `.004645835`. All2401 rank-4 D141 shears scanned (rankfail0, hitfail0, feasible2401, wall24.1s); best Rphi remains s=0 product `.721743971163`; best shear R2 `.378597393832` at s=(5,5,0,0),D429. No Rphi≤0 / below n9; no further drop below new record in shear scan. HminusL rows removed (H-prefix bug); R2/Rphi/RJ/Rfull exact. No unconditional Theta claim** |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase50.md](README_phase50.md), [README_phase49.md](README_phase49.md).
Natural logs.

---

## 0. Verified D141 rows and n15 product (new record)

**n12 D141 Rphi record** (Phase29 base + Phase47 optimized order):
```
K12_base = [[6,4,0,3,0,0,1,4,4,2,0,6],
            [6,6,4,0,0,0,2,4,1,2,0,3],
            [0,0,3,1,0,0,0,0,0,0,0,2],
            [2,2,4,2,1,2,1,2,4,0,3,6]]
order12 = [0,1,8,4,5,2,3,6,7,9,10,11]
K12 = [[r[order12[j]] for j in range(12)] for r in K12_base]
```
Verified via `trie21.trie_eval`: D **141**, R2 `.341589235681164`,
Rphi **`.569253308209119`**, RJ `.268343230513122`,
Rfull `−.047301849339272`.

**n15 direct product K12⊕L3** (`K12` padded with three zeros, plus row
`[0^12 | L]`, L=(1,2,3)):
- rank **5**; hitting all `7^5−1=16806` nonzero coefficient words:
  **bad0**.
- D **423**; **R2 `.422840446769818`**, **Rphi `.721743971162774`**,
  RJ `.349594441601769`, Rfull `.033949361749380`, H−L `1.470173176852`
  (from `trie21.trie_eval`, verified also by independent shear evaluator
  baseline R2/Rphi/RJ/Rfull match).
- **This is below the brief's stated current n15 record `.726389806580`
  by `.004645835`.** Arithmetic explanation: `.726389806580` equals the
  *older* n12 Rphi record `.573899143626` + line Rphi `.152490662954`;
  using the new n12 record `.569253308209` + `.152490662954` gives
  `.721743971163`. Both n12 D141 orders are valid; the new product is the
  stronger n15 candidate and should supersede `.726389806580` if accepted.

Row order of K15:
```
[[6,4,4,0,0,0,3,1,4,2,0,6, 0,0,0],
 [6,6,1,0,0,4,0,2,4,2,0,3, 0,0,0],
 [0,0,0,0,0,3,1,0,0,0,0,2, 0,0,0],
 [2,2,4,1,2,4,2,1,2,0,3,6, 0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0, 1,2,3]]
```

---

## 1. n15 rank-1 shear construction / actual count2401

Prior Phase44 w2 `01_n15_search.py` defines rank-1 line extensions of a
rank-4 n12 K:
```
K15(s) rows i=0..3: [ K12_row_i | φ_i ],  φ_i = s_i * w
row 4:              [   0_12   |   L    ]
w = 3^{-1} v = (5,5,2), v=(1,1,6), L=(1,2,3), L·v=0 mod7, w·v=1
```
with `s∈F7^4` → **7^4 = 2401 shears**, not343. (343 is the analogous
count for a rank-3 n9 base→n12; for rank-4 D141→n15 the parameter space is
F7^4=2401.) D15 depends only on the four dot products
`s_i=φ_i·v`: d12 syndrome0 with d3=0; syndrome `−s` with d3=v; syndrome
`s` with d3=−v. D12 box531441 offsets grouped into2401 syndromes;
kernel group count141 (matches D12=141); kernel group141; baseline D423.
The `eval_shear` D construction exactly reproduces trie_eval baseline
R2/Rphi/RJ/Rfull.

---

## 2. All2401 D141 shears (exact rank5/hitting16806/D-trie)

Script `scripts/n15_shear_scan.py`:
- For every s∈F7^4: rank_mod7(K15)=5 (all); hitting all16806 nonzero
  coefficient words bad0 (all); D constructed from syndrome groups;
  exact R2/Rphi/RJ/Rfull via prefix DP.
- Results: total2401, **rankfail0, hitfail0, feasible2401**, wall **24.1s**
  (D12 group build4.2s extra; full script28.4s).
- **Best Rphi:** s=**(0,0,0,0)** (direct product), **`.721743971162773`**,
  D423, R2 `.422840446769821`, RJ `.349594441601797`, Rfull
  `.033949361749381`.
- Best R2 among shears: s=**(5,5,0,0)**, **R2 `.378597393831865`**, D429,
  Rphi `.771842871391268`, RJ `.303850814218463`, Rfull
  `−.033136447858571`.
- All other shears have Rphi above `.721743971163`; **no shear lowers Rphi
  below the s=0 product; no Rphi below n9 `.429682791149`, no Rphi≤0; no
  R2≤0 in these2401 shears.**
- Full rows (s,D,R2,Rphi,RJ,Rfull) saved; HminusL removed from shear rows
  due H-prefix weighting bug; R2/Rphi/RJ/Rfull exact and baseline matches
  trie21. Baseline trie21 H−L `1.470173176852` exact.

---

## 3. Coverage / not done

- **Done:** n12 D141 rows verified; n15 product verified rank5/hitting16806
  and new record `.721743971163`; all2401 rank-4 D141 shears scanned with
  exact rank/hitting/D-trie values; best shear R2/Rphi recorded.
- **Not done in w1:** n15 shears from rank-3 n9 bases with two lines
  (different parameter family; not completed before report), n18 twists,
  order optimization of best shears, multi-step local search. No proof; no
  below-n9 Rphi; no Rphi≤0; no Theta counterexample; no unconditional Theta
  claim.
- Artifacts: `scripts/n15_shear_scan.py`,
  `outputs/n15_shear_scan.json` (K12, product K15, full2401 shear rows,
  best values/timings), copied `trie21.py`, `phi_collision.py`,
  `entropy_lib.py`. No pycache/network/installs/git; writes only this
  member directory.

---

## 4. Handoff to lead

- K12 D141 rows/order verified exactly: D141,R2 `.341589235681164`,
  Rphi `.569253308209119`.
- **New n15 record below brief target:** K12ordered⊕L3 rank5, hitting
  bad0/16806, D423, **R2 `.422840446769818`, Rphi `.721743971162774`**,
  RJ `.349594441601769`, Rfull `.033949361749380`, H−L
  `1.470173176852`; below `.726389806580` by `.004645835` (old product
  used old n12 Rphi `.573899`+line `.152490663`; new n12 `.569253`+line
  yields `.721743971`).
- All2401 D141 shears scanned: feasible2401, rank5/hitbad0; best Rphi is
  s=0 product `.721743971163`; best shear R2 `.378597393832` at
  s=(5,5,0,0),D429; no further lower Rphi/no≤0.
- n15 construction count is2401 for rank-4 D141 (not343); record explicit.
  No proof; no unconditional Theta claim.
