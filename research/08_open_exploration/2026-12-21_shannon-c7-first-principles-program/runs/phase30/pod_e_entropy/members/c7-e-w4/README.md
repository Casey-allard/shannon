# c7-e-w4 — Phase 30: n15 5D hitting subspaces; MITM D-trie R2/Rφ; no R2/Rφ≤0

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 30; same roster) |
| Target | independent search n15 5D hitting K: direct sums/twists n6+n9, n6+n6+line, n12 best+line, shears/random; compute R2/Rφ via D-trie; seek ≤0 |
| Status | **No R2≤0 or Rφ≤0.** Saved min R2 **.037037866742 at K*⊕n9best**; saved min Rφ **.777532646 at shear n12(K*+2lines)+line_sh26**. n9 baseline R2 .0062907588 / Rφ .429682791 remains lower. 311 distinct hitting shears evaluated, none negative; direct sums/twist all positive. EOH out of scope; corridor unchanged. |

## 1. n15 MITM D-trie evaluator

For dim5 `K≤F7^15`, uniform p on `K⊥` (`|K⊥|=7^{10}=282475249`), but only
compatible differences `D=K⊥∩{0,±1}^15` enter the translation-invariant row:
`K_x(x+d)=W_d/Z`, `W_d=u1^{wt(d)}`, `Z=Σ_D W_d`, `m=Z/|K⊥|`,
`C_full=ΣW_{u1²}(d)/(|K⊥|²m²)`, `R2=ΣE[−lnC_i]−target`,
`Rφ=ΣEφ(C_i)−target`, `target=E[a]ln1/u`; prefix D-trie over leaf weights
`W_d/Z`. D is built by meet-in-the-middle: enumerate 3^7 left + 3^8 right
differences with syndromes `K·d∈F7^5`, match opposite syndromes → |D|~300–500;
no 3^15 brute force. `scripts/01_hitting5d_n15.py`, `outputs/hitting5d_n15.json`.
Hitting checked over all 7^5−1=16806 nonzero codewords for every saved plane;
all hit `{3,4}`. D sizes: direct sums 297–507; sheared planes mostly 297–507.

## 2. Direct sums (MITM D-trie; verified additive against n6/n9 values)

Inputs: K6 R2 .190253473/Rφ .328820051/Rfull −.065347001; K* R2 .030747108/
Rφ .328194578/Rfull .048171111; n9best-shear R2 .006290758767/Rφ .516431575/
Rfull .003175785; line L3 R2 .081251211/Rφ .152490663.

| construction | D | R_full | R2 | Rφ |
|---|---:|---:|---:|---:|
| K6⊕n9best | 507 | −.062171216 | .196544232 | .845251625 |
| **K*⊕n9best** | 429 | +.051346896 | **.037037866742** | .844626153 |
| K6⊕K6⊕L3 | 507 | −.049442791 | .461758157 | .810130764 |
| K*⊕K*⊕L3 | 363 | +.177593433 | .142745427 | .808879820 |
| K6⊕K*⊕L3 | 429 | +.064075321 | .302251792 | .809505292 |
| n12(K*+K*)⊕L | 363 | +.177593433 | .142745427 | .808879820 |
| **n12(K*+2lines)⊕L** | 297 | +.291924744 | .274500741 | **.785666567** |
| n12(K6+K6)⊕L | 507 | −.049442791 | .461758157 | .810130764 |
| n12(K6+K*)⊕L | 429 | +.064075321 | .302251792 | .809505292 |

Additivity checks: K*⊕n9best R2=.030747108+.006290759=.037037867; K*⊕K*⊕L
R2=2×.030747108+.081251211=.142745427; K6⊕K6⊕L R2=2×.190253473+.081251211
=.461758157; n12(K*+2lines)⊕L R2=.193249530+.081251211=.274500741. All positive.

## 3. Shear/twist search

Around five bases (K6⊕n9best, K*⊕n9best, K6⊕K6⊕L, K*⊕K*⊕L,
n12(K*+2lines)⊕L), sampled random column shears, sign flips and coordinate
permutations (1–3 ops), filtered by hitting over all16806 nonzero codewords.
**311 distinct hitting shears evaluated** (335 hitting hits total; ~19.6 s
including direct sums). Results:
- Minimum R2 over all saved rows remains **.037037866742** at K*⊕n9best
  (shears K*+n9best_sh28/69/104 match it); no shear lowered R2 below the
  direct sum. No negative.
- Minimum Rφ improved from direct .785666567 to **.777532646** at
  `n12(K*+2lines)+line_sh26` (R2=.283953109, R_full=.177593433; still positive).
- Some shear rows have R2 .063662672/ Rφ .855328960 and R_full .000573933
  (K*+n9best_sh38), showing R_full near/negative across twists; R_full is not
  a positivity target. No R2≤0/Rφ≤0 found.

## 4. Coverage / minima / status

Saved coverage: 9 direct-sum/extension constructions + 311 distinct hitting
shears (≈335 hit candidates). Minima saved: **R2=.037037866742**
(K*⊕n9best), **Rφ=.777532646** (shear sh26). Both exceed n9 baselines
(.0062907588 R2; .429682791 Rφ) and are far above zero. R_full is negative on
several constructions (K6⊕n9best −.062171; K6⊕n6⊕L −.049443; shears); R_J
already refuted n6/n9. Search is randomized shears around direct sums, not
exhaustive over 5D hitting planes; no R2/Rφ≤0 and no uniform proof. No
unconditional Θ claim; EOH out of scope; corridor unchanged.

## 5. Artifacts

* `scripts/01_hitting5d_n15.py` → `outputs/hitting5d_n15.json`, `.log`
Read-only inputs: Phase-27/28/29 bases and values, prior briefs. Only this
member dir written; no pycache; no git.
