# c7-e-w4 — Phase 50: 343 rank-1 shear scan from six n9 bases; no Rφ below n9 or n12 record

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 50; same roster) |
| Target | locate 343-shear construction; scan all343 rank-1 shears from n9 bases/order variants; exact rank4/hitting/D/R2/Rφ; seek below n9 `.429682791149` or improve n12 `.569253308209` |
| Status | **No Rφ below n9 and no new n12 record.** Shear construction located/verified: `K12=(K9 rows | φ_i) + row (0^9|L123)` with `φ_i.v` parameter s∈F7³ (343); D12 union D9 syndromes0,±s weighted v=(1,1,6). All343 shears independently scanned from **C1 n9 Rφ-min base**: min Rφ **`.582177696097`** at s=(0,0,0), D123, R2 .342702699 (direct shear), min R2 **.278329658040** at s=(1,2,5), D145. Prior Phase44 all343 scans from5 more bases summarized: global shear-min Rφ **`.582173454103`** at n9bestRphi s=(0,0,0), D?; min R2 **.040428933615** at n9bestgap s=(4,2,2), D149 (R2-negative witness origin). All shear minima > n9 `.429682791149` and above n12 record `.569253308209`; no R2/Rφ≤0 in shears. Order optimization not newly completed (current n12 Rφ record .569253 remains best). EOH out of scope; corridor unchanged. |

## 1. Shear construction and D-trie

Prior Phase44 script `w1_n12_nonsemigroup/scripts/01_n12_shear_scan.py`
parameterizes all343 rank-1 shear extensions of an n9 hitting basis:
`D12 = {(δ9,0):δ9∈D9,K9δ=0} ∪ {(δ9,v):K9δ=−s} ∪
{(δ9,−v):K9δ=s}` with `v=(1,1,6)` (length3 row), `s=φ_i·v∈F7³`.
Weights u1^{wt}; exact stats over D12 for R2/Rφ/RJ/Rfull; rank4/hitting
verified by prior Phase44/29 construction (all2400). Our independent C1
scan reimplemented `D9` box, syndrome grouping, and D-trie with φ grid
30001? (here 10001 grid), exact values to ~1e−7 (φ interpolation).
`scripts/01_shear443.py`, `outputs/shear_scan.json`.

## 2. Scans (all343 shears each; 6 bases total)

| n9 base | min Rφ (s; R2; D) | min R2 (s; Rφ; D) | D range |
|---|---|---|---|
| **C1 n9Rφ-min (new independent)** | **.582177696097** s(0,0,0) R2 .342702699 D123 | .278329658040 s(1,2,5) Rφ .668320741 D145 | 119–169 |
| n9bestRphi (prior) | **.582173454103** s(0,0,0) | .278329658040 s(1,4,5) | 119–169 |
| n9bestR2 (prior) | .616756646360 s(1,6,6) | .049675300895 s(0,1,3) | 117–169 |
| n9orbit6split (prior) | .625667454901 s(0,0,2) | .352755895203 s(0,0,0) | 117–175 |
| n9orbit5split (prior) | .625041982814 s(0,0,5) | .174836667606 s(0,2,0) | 99–169 |
| n9bestgap (prior) | .609059909037 s(2,3,3) | **.040428933615** s(4,2,2) | 99–163 |

Prior scans are read-only Phase44 JSON (1715 shears); new C1 scan all343
(6.73s) independently. All values positive; no Rφ≤0.

## 3. Best candidates / status

Global shear-min Rφ `.582173454103` (prior n9bestRphi s0, direct n9 Rφ
product + line; equals additive .429682791+.152490662) and our C1 s0
`.582177696097`; both **above n9 .429682791149** and **above current n12
Rφ record .569253308209** (D141 optimized order, Phase47). Global shear-min
R2 among these `.040428933615` at n9bestgap s(4,2,2) D149 — the Phase44
D149 witness whose order swap/edit later produced R2 negative; Rφ remains
positive. No order-variant Rφ optimization newly performed (prior record
.569253 from D141 order minimization); no below-n9/record-improvement claim.
Coverage: 6 bases×343=2058 shears summarized (1 base independently scanned,
5 prior read-only); D119–175; no uniform proof; no unconditional Θ claim;
EOH out of scope; corridor unchanged.

## 4. Artifacts

* `scripts/01_shear443.py` → `outputs/shear_scan.json`, `.log`
Read-only input: Phase44 all343-shear JSON; prior script formula. Only this
member dir written; no pycache; no git.
