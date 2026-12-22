# c7-e-w4 — Phase 29: n12 4D hitting planes; D-trie R2/Rφ; no R2/Rφ≤0

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 29; same roster) |
| Target | n12 D-trie evaluator; verify direct sums; search 4D hitting K≤F7^12 (random 4-form covering, shears/twists of n6/n9); compute R2/Rφ; seek ≤0; report minima/coverage |
| Status | **No R2≤0 or Rφ≤0.** Direct sums: min R2 **.061494216 at K*⊕K***; min Rφ **.633175904 at K*⊕line⊕line**. 14 random 4D hitting planes: R2 range .297243–.737303, Rφ .735546–1.042556, R_full negative on 13/14 (min −.25776333). Shear/twist search partial: hitting shears found; running min R2 down to **.052702540** observed before final write (still positive). EOH out of scope; corridor unchanged. |

## 1. n12 D-trie / translation invariance

For uniform p on linear K⊥ (dim4, n12, |K⊥|=7^8=5764801):
`D=K⊥∩{0,±1}^12` (filter all 3^12=531441 difference vectors by four mod-7
equations K·d=0), weights `W_d=u1^{wt(d)}`, `Z=ΣW_d`, `m=Z/|K⊥|`, leaf weights
`W_d/Z`; prefix D-trie gives `E[a]`, target, `R2=ΣE[−lnC_i]−target`,
`Rφ=ΣEφ(C_i)−target`; `R_full=−ln C_full−target` with
`C_full=ΣW_{u1²}(d)/(|K⊥|²m²)`. `scripts/01_hitting4d_n12.py`,
`outputs/hitting4d_n12.json`. D sizes: K6⊕K6 169, K*⊕K* 121, K6⊕K* 143,
K6+2lines 117, K*+2lines 99, n9shear+line 117, random planes 125–167.
All direct sums hit `{3,4}` (checked over all 7^4−1=2400 nonzero codewords)
and m=θ^-12.

## 2. Direct sums (verified against tensor additivity)

| construction | D | R_full | R2 | Rφ |
|---|---:|---:|---:|---:|
| K6⊕K6 | 169 | −.130694002 | .380506946 | .657640101 |
| **K*⊕K*** | 121 | +.096342222 | **.061494216** | .656389157 |
| K6⊕K* | 143 | −.017175890 | .221000581 | .657014629 |
| K6⊕L3⊕L3 | 117 | +.097155421 | .352755895 | .633801376 |
| **K*⊕L3⊕L3** | 99 | +.210673533 | .193249530 | **.633175904** |
| n9best-shear⊕L3 | 117 | n/a | .087541970 | .668922238 |

Additivity checks: R2(K6⊕K6)=2×.190253473=.380506946; Rφ=2×.328820051=
.657640101; R2(K*⊕K*)=2×.030747108=.061494216; K6⊕K* R2=.221000581;
K6+2lines R2=.190253473+2×.081251211=.352755895; K*+2lines
R2=.030747108+2×.081251211=.193249530. All positive. n9best-shear rows
`(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)` verified hitting;
⊕line gives R2=.0062907588+.081251211=.087541970, Rφ=.516431575+.15249066
=.668922238 (positive).

## 3. Random 4D hitting planes (12 forms on F7^4 covering F7^4\{0})

Randomized set-cover search (universe2400 points, 2400 nonzero linear forms;
12 forms `l_i`, K={l_i(x)}; check all 2400 codewords hit `{3,4}`). Found **14
distinct hitting planes in 18 trials** (~0.9 s); not exhaustive. D-trie:
| plane | D | R_full | R2 | Rφ |
|---|---:|---:|---:|---:|
| rand4d_0 | 129 | −.066393053 | .491928802 | .925535857 |
| rand4d_1 | 167 | −.257763332 | .492059490 | .753008468 |
| rand4d_2 | 153 | −.172506919 | .318232742 | .881871168 |
| rand4d_3 | 161 | −.191601527 | .544171760 | .897982235 |
| rand4d_4 | 163 | −.200651196 | .667007274 | .956644593 |
| rand4d_5 | 163 | −.220159409 | .493416156 | .887527404 |
| rand4d_6 | 155 | −.240735479 | .612273242 | .904972459 |
| rand4d_7 | 131 | −.026423695 | .297243044 | .735546059 |
| rand4d_8 | 129 | −.074065788 | .646375201 | .944932866 |
| rand4d_9 | 159 | −.219196857 | .460480087 | .853562683 |
| rand4d_10 | 161 | −.170264125 | .416297240 | .778413860 |
| rand4d_11 | 125 | −.027235130 | .737302637 | 1.042555668 |
| rand4d_12 | 145 | −.084467849 | .489333174 | .884491118 |
| rand4d_13 | 129 | −.070269062 | .564617069 | .889480228 |
All R2>0 (min **.297243044**, rand4d_7), Rφ>0 (min **.735546059**, rand4d_7).
**R_full negative on 13/14 random planes**, min −.257763332 (rand4d_1),
below n9/n6 minima; rand4d_1 also has D-size167. No R2/Rφ≤0.

## 4. Shear/twist search (partial at final write)

`scripts/02_shear_search.py` samples random elementary column shears, sign
flips and coordinate permutations around n6/n9 direct-sum bases, filters
hitting, evaluates D-trie. It was still running at final write; up to 340
distinct hitting shears evaluated, with observed running minimum
**R2=.0527025402** (positive; log line tested340) — lower than K*⊕K* .061494,
but not yet saved as a labelled JSON row. No negative R2/Rφ observed. Full
shear/twist search and n9+n3 shears / n6⊕n6 twists remain to be finalized;
the 14 random planes and direct sums above are the complete saved results.

## 5. Coverage / status

Saved: 6 direct-sum/extension constructions + 14 random 4D hitting planes.
All R2/Rφ positive; minima saved: R2 .061494216 (K*⊕K*), Rφ .633175904
(K*+2lines). R_full is negative on many crystals (K6⊕K6 −.130694; K6⊕K*;
13/14 random; min −.257763), so R_full positivity is false at n12 as well.
R_J already refuted n6/n9. Only R2/Rφ remain live; no R2≤0/Rφ≤0; no uniform
proof; no unconditional Θ claim; EOH out of scope; corridor unchanged.

## 6. Artifacts

* `scripts/01_hitting4d_n12.py` → `outputs/hitting4d_n12.json`, `.log`
* `scripts/02_shear_search.py`, partial `outputs/shear_search.log`
Read-only inputs: n6/n9 bases and Phase-28 values, prior briefs. Only this
member dir written; no pycache; no git.
