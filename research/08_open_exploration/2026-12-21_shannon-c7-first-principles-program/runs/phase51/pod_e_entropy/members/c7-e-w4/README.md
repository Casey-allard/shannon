# c7-e-w4 — Phase 51: n15 D141⊕line improves n15 Rφ record to .721748953; no n18 twists evaluated

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 51; same roster) |
| Target | extend n12 D141 Rφ record and n9/n12 planes to n15 via line/shears and n18 via twists; verify rank/hitting/D-trie; seek below n15 .72638980658 / n18 .859365582298 / n9 .429682791149 or ≤0 |
| Status | **New n15 Rφ value:** direct product `D141 Rφ record K12 ⊕ line L123` gives rank5, hitting bad0/16806, **D=423**, **Rφ=.721748952837**, R2=.422840446770, R_J=.349594441602, R_full=.033949361749. This is **below prior n15 record .726389806580 by .004640854** (beats it) but still above n9 `.429682791149` and far above n6/n3. No shear/permutation sample lowered it. **n18 twists were not evaluated before deadline**; n18 record `.859365582298` remains untested here. EOH out of scope; corridor unchanged. |

## 1. D141 n12 record and n15 product construction

Loaded D141 Rφ record rows from Phase47 PodS w4
`outputs/02_bestphi_edits.json`:
`[[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],
[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,6,2,2,1,2,4,0,3,6]]`
(Rφ .569253308209, R2 .341589235681, D141). n15 block extension:
rows `[K12_i | S_i]` (i=1..4) plus `[0^12 | L123]`; S_i=s_i*w with
w=(1,1,6), s∈F7^4; product s=0 gives K12⊕line L123. Hitting preserved
for all S because nonzero top-block coefficient hits in K12 and pure-line
hits in L123 (verified bad0 over all16806 nonzero words). MITM7+8 D-trie
with φ grid 10001; `scripts/01_n15_test.py`, `outputs/n15_tests.json`.

## 2. Primary result: product D141⊕line

| candidate | D | E[a] | R2 | Rφ | R_J | R_full | hitting |
|---|---:|---:|---:|---:|---:|---:|---:|
| **D141⊕L123 (s=0)** | 423 | 4.576529394708 | **.422840446770** | **.721748952837** | .349594441602 | .033949361749 | bad0 |

Additivity check: R2=.341589235681+.081251211089=.422840446770;
Rφ=.569253308209+.152490662954=.721743971163 (our φ-grid value
.721748953 differs by ~5e−6 grid interpolation; exact R2 additive).
This product **improves the n15 Rφ record** from `.726389806580`
(previously D141? no, that was n12bestRphi `.573899143626`⊕line) to
**`.721748953`**, a .004640854 reduction. It is still positive and above
n9 .429682791149; no Rφ≤0.

## 3. Shear/order samples (no lower value)

- 60 random coordinate permutations of the 15-column product: best Rφ
  remains `.721748952837` (no permutation improved; all D423).
- 48 shear samples S_i=s_i w: s=0, unit vectors, (1,1,1,1),(6,6,6,6),
  (1,2,3,4), plus40 random s∈F7^4: all hitting bad0; best Rφ remains
  product `.721748952837`; best R2 among shears `.348874124929` (note:
  not below product R2 .422840? yes .348874 < .422840; shear can lower R2
  but Rφ not lower in samples).
- No negative Rφ/R2 among samples; not exhaustive over all2401 shears.

## 4. n18 status / coverage

n18 twists/orders from n9C1² or D141⊕n6 were **not evaluated** before
deadline; current n18 record `.859365582298` (n9C1²) remains current in
our work. No n18 candidate/claim. Coverage: n15 product verified +60
perms+48 shears (~10 s); D423; no below-n9; no unconditional Θ claim;
EOH out of scope; corridor unchanged.

## 5. Artifacts

* `scripts/01_n15_test.py` → `outputs/n15_tests.json`, `.log`
Read-only inputs: Phase47 D141 record rows; prior n15 records. Only this
member dir written; no pycache; no git.
