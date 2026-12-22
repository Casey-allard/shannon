# c7-e-w4 — Phase 34: n18 6D hitting subspaces; MITM D-trie; no drop below n9 .006290758767, no R2/Rφ≤0

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 34; same roster) |
| Target | n18 6D hitting K≤F7^18; MITM D-trie R2/Rφ; direct sums, permutations/shears around n9best pair, n15best⊕line, n12+n6; greedy/random covers; seek <n9 R2 .006290758767 or ≤0 |
| Status | **No R2≤0/Rφ≤0 and no drop below n9 R2 .006290758767.** Best n18 R2 **.012581517534206554** at n9best⊕n9best (and its 40 order permutations); best Rφ **.9619959532215581** at n9(K6+line)⊕n9(K*+line). 48 permutations/≥50 hitting shears evaluated; direct sums all positive; n18 best R2 remains 2×n9 baseline. EOH out of scope; corridor unchanged. |

## 1. MITM D-trie n18

`D=K⊥∩{0,±1}^18` built by **meet-in-the-middle split9+9**: enumerate
3^9=19683 left and right offset vectors, syndromes Kd∈F7^6, match opposite
syndromes; D sizes 1287–2197. Row weights `W_d=u1^{wt(d)}`, `Z=ΣW_d`, D-trie
gives EC/Y moments, `R2`, `Rφ`, target; `H−L=12ln7−18lnθ=1.7642078122`.
All direct-sum bases checked hitting over all 7^6−1=117648 nonzero codewords.
`scripts/01_hitting6d_n18.py`, `outputs/hitting6d_n18.json`.

## 2. Direct sums (all positive; additive values verified)

| construction | D | R_full | R2 | Rφ |
|---|---:|---:|---:|---:|
| **n9best⊕n9best** | 1521 | +.006351570 | **.012581517534** | 1.032863149494 |
| n6³ KKK | 2197 | −.196041002 | .570760419079 | .986460146626 |
| n6³ K*K*K* | 1331 | +.144513333 | .092241323925 | .984583735363 |
| n6³ KK*K* | 1573 | +.030995221 | .251747688976 | .985209205784 |
| n12(K*+K*)⊕K* | 1331 | +.144513333 | .092241323925 | .984583735363 |
| n15(K*⊕n9best)⊕line | 1287 | +.132598107 | .118289077831 | .997116816147 |
| n15(K6⊕n9best)⊕line | 1521 | +.019079995 | .277795442882 | .997742286568 |
| **n9(K6+line)⊕n9(K*+line)** | 1287 | +.145326532 | .383503003178 | **.961995953222** |

Additivity checks: n9best⊕n9best R2=2×.006290758767=.012581517534; Rφ
=2×.516431574789=1.032863149578; R_full=2×.003175785=.006351570.
n6³ K* R2=3×.030747107975=.092241323925; KK*K* R2=.190253473+.061494216
=.251747689; n12(K*²)⊕K* R2=.061494216+.030747108=.092241324;
n15(K*⊕n9best)⊕line R2=.037037867+.081251211=.118289078. All positive.

## 3. Permutations / shears / random-order search

- **40 random order permutations** of n9best⊕n9best (includes structured
  interleaving): min R2 **.012581517534206554** unchanged (no order lowers
  n18 pair R2 below 2×n9); min Rφ improves to **.973515619140342** (from
  1.032863149494). No below n9 .006290758767.
- **Shears/twists** around n9best pair and n15(K*+n9best)⊕line: ≥**50
  distinct hitting shears** evaluated (shears count ≥50 hits≥50; final run
  killed at deadline after 50); observed min R2 `.012581517534205666` (same
  direct value to rounding), min Rφ `.9619959532215581` (direct-sum row
  n9(K6+line)⊕n9(K*+line) remains best), no improvement below n9 and no
  negative. Shears did not discover lower R2/Rφ; R_full varies/negative on
  some twists, irrelevant to live R2/Rφ targets.
- No independent dense 6D randomized cover was completed before deadline;
  direct sums and random shears/permutations covered the constructions.
  Coverage is non-exhaustive; no claim that n18 minimum is .01258.

## 4. Status / missing lemma

n18 R2 min saved .012581517534 (n9best²/order perms), Rφ min saved
.961995953222; both positive and above n9 baseline R2 .006290758767 /
Rφ .429682791. No R2/Rφ≤0; no below-n9 R2. R_J/R_full remain refuted
positivity targets (e.g. n6³ KKK Rfull −.196041). No uniform proof; no
unconditional Θ claim; EOH out of scope; corridor unchanged.

## 5. Artifacts

* `scripts/01_hitting6d_n18.py` → `outputs/hitting6d_n18.json`, `.log`
Read-only inputs: n6/n9/n12/n15 bases and Phase33 values. Only this member
dir written; no pycache; no git.
