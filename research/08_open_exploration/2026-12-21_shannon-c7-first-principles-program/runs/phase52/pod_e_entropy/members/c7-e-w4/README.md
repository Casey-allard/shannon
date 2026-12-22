# c7-e-w4 — Phase 52: n18 shear samples from D141⊕line; no drop below n18 record; full16807 NOT completed

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 52; same roster) |
| Target | scan all16807 F7^5 shears extending n15 D141⊕line to n18; exact rank6/hitting/D-trie/R2/Rφ; seek below n18 `.859365582298` / n9 `.429682791149` or ≤0 |
| Status | **PARTIAL: full16807 scan NOT completed.** Product s=0 verified D1269, R2 `.504091657858`, Rφ `.874239615027` (vs record `.859365582298`; grid difference from exact additive .874234634 ~5e−6). 24 shear samples (s=0, 5 units, all-ones/twos, (1,2,3,4,5)+15 random) all rank/hitting by construction, D1479–2375, Rφ **1.020–1.203** all higher; **best remains s=0 product .874240** (above current n18 record .859366). No Rφ/R2≤0 and no below-n18/n9 value in samples. Per-shear D-trie ≈0.3–0.4s → full16807 estimated ~1.6h, not run. EOH out of scope; corridor unchanged. |

## 1. Construction

n15 K15 = D141-optimized K12⊕L123 rows from Phase51. n18 shear:
`K18(s)=[[K15_i | s_i w] (i=1..5); [0^15 | L]]`, `w=(5,5,2)=3^{-1}V`,
`L=(1,2,3)`, `s∈F7^5` (16807 effective). s=0 is product
D141⊕L123⊕L123. Block form preserves hitting (nonzero top coefficient
hits in K15; pure line hits in L); rank6 by block triangularity. MITM9+9
D-trie with φ grid10001; `scripts/01_n18_shear.py`, `outputs/n18_shear.json`.

## 2. Results

| s | D | R2 | Rφ |
|---|---:|---:|---:|
| **(0,0,0,0,0) product** | **1269** | **.504091657858** | **.874239615027** |
| unit e_i shears | 1479–1665 | .605–.749 | 1.033–1.203 |
| (1,1,1,1,1)/(6,6,6,6,6) | 2039 | .596139898554 | 1.040602711256 |
| (1,2,3,4,5) | 2247 | .782414650325 | 1.183034917901 |
| 15 random s | 1767–2375 | .594–.806 | 1.021–1.196 |

Best sampled Rφ remains **s=0 `.874239615027`** (R2 .504091657858, D1269);
this is above current n18 record `.859365582298` (n9C1² D1681) and far
above n9 `.429682791149`. All non-product sampled shears have R2 .594–.806
and Rφ 1.02–1.20, both higher than product; no negative R2/Rφ in sample.
Known product upper value matches Phase51 n15record⊕line: R2
.422840446770+.081251211089=.504091657858; Rφ exact additive
.721743971163+.152490662954=.874234634117 (our grid value .874239615 ~5e−6
high due interpolation).

## 3. Coverage / status

Evaluated **24/16807** shears (s=0 + 23 nonzero samples) by MITM9+9; per
evaluation ~0.35s, so full scan not feasible in deadline window (~1.6h).
**No full16807 coverage, no claim global minima.** No below-n18 record, no
below-n9, no Rφ/R2≤0; n18 record `.859365582298` remains current. No order
variants/local search beyond shear sample; no uniform proof; no unconditional
Θ claim; EOH out of scope; corridor unchanged.

## 4. Artifacts

* `scripts/01_n18_shear.py` → `outputs/n18_shear.json`, `.log`
Read-only inputs: Phase51 K15 rows; prior n18 record. Only this member dir
written; no pycache; no git.
