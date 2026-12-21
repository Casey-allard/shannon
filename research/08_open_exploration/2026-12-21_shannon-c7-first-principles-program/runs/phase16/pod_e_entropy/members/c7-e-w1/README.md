# c7-e-w1 — Phase 16: actual `E_q[Z]`, failure of the candidate identity, and `R_rep`

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 16 (`task-117`) |
| Target | Implement actual `E_q[Z]`, `Z=∏_i C_i`; test candidate `m^{-2}Σp_xp_y²W_xy²`; compute `R_rep=−ln E_q[Z]−target`, Jensen gap, compare R2/Rphi across candidates |
| Status | **Candidate identity FAILS at p2 and other non-product points (actual E[Z]>candidate by ~.003–.0066).** Actual `R_rep>0` at every computed candidate; minimum `.08125121` at H u1 (also per n `.02708374`); no negative R_rep. No uniform proof; only this relaxation would die if negative, R2 itself may survive |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; no unconditional Theta claim |

Prior reports: [README_phase15.md](README_phase15.md),
[README_phase14.md](README_phase14.md), [README_phase12.md](README_phase12.md).
Natural logs. `q_i` sequential conditionals, `C_i=Σ q_i(z)²`,
`Z=∏_{i=1}^n C_i(x,Y_{<i})`, target `nΛ_n ln(1/s)=E_q[a]ln(1/s)`,
`R2=E[−ln Z]−target`, `R_rep=−ln E[Z]−target`, Jensen gap
`R2−R_rep=E[−ln Z]+ln E[Z]≥0`.
Candidate `Cand=m^{-2}Σ_{x,y}p_xp_y²W_xy²=Σ_x p_x Σ_y K_x(y)²`
(equals `E_q[Σ_y K_x(y)²]`, full-row collision, not `E[∏ C_i]`).

---

## 0. Outcome in one screen

1. **Actual `E[Z]` implemented exactly by enumerating `x` and compatible
   `y`-paths under `K_x`:** for each `x`, build per-level prefix collision
   `C_i(x,y_{<i})`, then
   `E[Z|X=x]=Σ_{y compatible} K_x(y) ∏_{i=0}^{n-1} C_i(x,y_{<i})`.
   `E[Z]=Σ_x p_x E[Z|X=x]`. Candidate `Cand=Σ_x p_x Σ_y K_x(y)²` computed in
   the same loop.
2. **Identity FAILS at p2 n2 exactly as reported:**
   - p2: actual `E[Z]=.617499500040`, candidate `.612973524595`, difference
     **`−.004525975445` (~.74%)**.
   - Other failures: p1⊗p2 actual `.438262417582` vs candidate
     `.435050164065` (`−.003212253517`); S62 `.612103163514` vs
     `.606900915081` (`−.005202248433`); S65 `.594519689670` vs
     `.589799541428` (`−.004720148242`); p* `.652551312742` vs
     `.645978919350` (`−.006572393392`); n2 S20 `.699844903360` vs
     `.695283936094` (`−.004560967266`); p2² `.381305632550` vs
     `.375736541854` (`−.005569090696`); p1²⊗p2 `.311051177616` vs
     `.308771321532` (`−.002279856084`).
   - Identity holds (within rounding) at n=1 p1 `.709737283274`, H u1
     `.587847182779`, H s=.6 `.533160637933`, uniform n1–n3, and all p1^m
     products (p1² `.503727011270`, p1³ `.357513840491`, p1⁴ `.253740901883`).
     Reason: candidate is the expected full-row collision `E[Σ_yK_x(y)²]`,
     while `Z` is the product of sequential conditional collisions; equal
     only when n=1 or the sequential collisions coincide with the full row
     collision (e.g. H: `C_1` const, `C_2=C_3=1`; uniform; p1-products).
   - At every failure actual `E[Z]>candidate`; hence candidate-based
     `−ln(candidate)−target` **overestimates** `R_rep` and cannot be used as a
     valid lower bound for the actual gap.
3. **Actual `R_rep` positive everywhere; lead pilot verified:**
   p1 `R_rep=.20499990` (`EZ=.7097372833`, R2=.26396303, Jensen gap .05896312);
   p2 `.25355816` (EZ=.6174995000, R2=.31146875, gap .05791058);
   H u1 `.08125121` (EZ=.5878471828, R2=.08125121, gap 0);
   H s=.6 `.16662106` (EZ=.5331606379, R2=.16662106, gap 0);
   H×H n6 `.16250242=2×H`; uniform n1 `.70359941`, n2 `1.40719882`,
   n3 `2.11079823`, all equal R2 with zero Jensen gap.
4. **All additional candidates positive; minimum `R_rep=.08125121` at H u1**
   (also minimum per n `.02708374` there and for all H^m). No negative or zero
   `R_rep` found among direct rows, BranchA n1 points, or scaled products
   H²/H³/H⁴/p1⁵/p1⁶/p2³/p1²⊗p2²/H⊗p1/H⊗p2.
5. **Hierarchy verified:** `R_rep ≤ R2 ≤ Rphi ≤ H−L` at all rows; Jensen gap
   `R2−R_rep≥0` (zero exactly when `Z` is deterministic/constant, e.g. H,
   uniform). Examples:
   - p1: Rrep .20499990 < R2 .26396303 < Rphi .32795693 < gap .32837590;
   - p2: .25355816 < .31146875 < .43168535 < .44801049;
   - S62: .23303594 < .28790137 < .40748063 < .419036;
   - p*: .22822529 < .34380106 < .48309750 < .488371.
   Thus `R_rep` is the weakest of the three lower bounds but still positive on
   all tested points; no uniform proof of `R_rep≥c n` is obtained.
6. **Tensor scaling verified:** `E[Z_{p⊗r}]=E[Z_p]E[Z_r]`, `R_rep`, R2, Rphi,
   target and gap additive (checks ≤2.6e-14). Scaled: H² n6 EZ `.34556431`,
   Rrep `.16250242`, R2 `.16250242`, Rphi `.30498133`;
   p1⁵ n5 Rrep `1.02499952`, R2 `1.31981513`, Rphi `1.63978466`;
   p2³ n6 Rrep `.76067449`; p1²⊗p2² n6 `.91711613`; H⊗p1 `.28625111`;
   H⊗p2 `.33480937`. All positive linear.

---

## 1. Direct results (`E[Z]`, candidate, R_rep, R2, Jensen gap)

Artifacts: `outputs/sequential_chain.json` (now includes `EZ,candidate,Rrep,R2`),
`outputs/rep_scaling.json`, `outputs/brancha_rep.json`; scripts
`sequential_chain.py`, `rep_scaling.py`, `brancha_rep.py`.

| point | n | actual `E[Z]` | candidate | cand−actual | **R_rep** | R2 | Jensen gap | Rphi |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| p1 | 1 | .7097372833 | .7097372833 | 0 | **.20499990** | .26396303 | .05896312 | .32795693 |
| uniform n1 | 1 | .3629939408 | .3629939408 | 0 | .70359941 | .70359941 | 0 | .73993289 |
| p1² | 2 | .5037270113 | .5037270113 | 0 | .40999981 | .52792605 | .11792625 | .65591386 |
| **p2** | 2 | **.6174995000** | **.6129735246** | **−.00452598** | **.25355816** | .31146875 | .05791058 | .43168535 |
| uniform n2 | 2 | .1317646010 | .1317646010 | 0 | 1.40719882 | 1.40719882 | 0 | 1.47986578 |
| p1³ | 3 | .3575138405 | .3575138405 | 0 | .61499971 | .79188908 | .17688937 | .98387080 |
| p1⊗p2 | 3 | .4382624176 | .4350501641 | −.00321225 | .45855807 | .57543177 | .11687371 | .75964228 |
| H u1 | 3 | .5878471828 | .5878471828 | 0 | **.08125121** | .08125121 | 0 | .15249066 |
| H s=.6 | 3 | .5331606379 | .5331606379 | 0 | .16662106 | .16662106 | 0 | .19729846 |
| uniform n3 | 3 | .0478297518 | .0478297518 | 0 | 2.11079823 | 2.11079823 | 0 | 2.21979867 |
| S62 | 3 | .6121031635 | .6069009151 | −.00520225 | .23303594 | .28790137 | .05486544 | .40748063 |
| S65 | 3 | .5945196897 | .5897995414 | −.00472015 | .25151389 | .31564481 | .06413093 | .43965000 |
| p* | 3 | .6525513127 | .6459789194 | −.00657239 | .22822529 | .34380106 | .11557578 | .48309750 |
| n2 S20 s=.6 | 2 | .6998449034 | .6952839361 | −.00456097 | .20374654 | .26209752 | .05835098 | .35922273 |
| p1⁴ | 4 | .2537409019 | .2537409019 | 0 | .81999961 | 1.05585210 | .23585249 | 1.31182773 |
| p2² | 4 | .3813056326 | .3757365419 | −.00556909 | .50711632 | .62293749 | .11582117 | .86337070 |
| p1²⊗p2 | 4 | .3110511776 | .3087713215 | −.00227986 | .66355797 | .83939480 | .17583683 | 1.08759892 |
| p1×p2×p1 | 4 | .3110511776 | .3087713215 | −.00227986 | .66355797 | .83939480 | .17583683 | 1.08759892 |

BranchA n1 (exact rational grid, `outputs/brancha_rep.json`):
s=.56 Rrep `.20559500`, R2 `.26399268`;
s=.58 Rrep `.20745468`, R2 `.26339370`;
s=.60 Rrep `.20850467`, R2 `.26166951`;
s=.625 Rrep `.12999149`, R2 `.17542542` (outside primary window but positive).
All >0.

---

## 2. Product scaling

`outputs/rep_scaling.json`; verification diffs:
`|ΔEZ|≤5.7e-15`, `|ΔRrep|≤2.6e-14`, `|ΔR2|≤7.7e-15`,
`|ΔRphi|≤8.0e-15` for p1²,p1³,p1⁴,p1⊗p2,p2⊗p1,p2²,p1²⊗p2,p1⊗p2⊗p1.
Candidate is also multiplicative (`Cand(p⊗r)=Cand(p)Cand(r)`), but the
identity gap `actual−candidate` accumulates (e.g. p2² `−.005569`).

| scaled point | n | E[Z] | **R_rep** | R2 | Rphi | R_rep/n |
|---|---:|---:|---:|---:|---:|---:|
| **H² (H×H)** | 6 | .34556431 | **.16250242** | .16250242 | .30498133 | .02708374 |
| H³ | 9 | .20313901 | .24375363 | .24375363 | .45747199 | .02708374 |
| H⁴ | 12 | .11941469 | .32500484 | .32500484 | .60996265 | .02708374 |
| p1⁵ | 5 | .18008938 | **1.02499952** | 1.31981513 | 1.63978466 | .20499990 |
| p1⁶ | 6 | .12781615 | 1.22999942 | 1.58377816 | 1.96774159 | .20499990 |
| p2³ | 6 | .23545604 | .76067449 | .93440624 | 1.29505605 | .12677908 |
| p1²⊗p2² | 6 | .19207395 | .91711613 | 1.15086354 | 1.51928457 | .15285269 |
| H⊗p1 | 4 | .41721706 | .28625111 | .34521424 | .48044760 | .07156278 |
| H⊗p2 | 5 | .36299534 | .33480937 | .39271996 | .58417601 | .06696187 |

All positive; min `R_rep=.08125121` absolute, per n `.02708374` at H u1 and
H^m. No negative R_rep in any direct, BranchA, product or scaled row.

---

## 3. Status / missing lemma

**Proved/verified:**
- exact actual `E[Z]` enumeration; candidate formula equals
  `E_q[Σ_y K_x(y)²]`, **not** `E[∏ C_i]`; failure at p2 etc. with values above;
- Jensen `R_rep≤R2≤Rphi≤H−L`; all nonnegative, `R_rep>0` at all known points;
- tensor multiplicativity of E[Z] and additivity of R_rep;
- pilot values and identity failure reproduce lead exactly.

**Missing uniform lemma:** prove `R_rep=−ln E_q[∏ C_i]−nΛ ln(1/s)≥c n>0`
for all window global minimizers. No proof; no negative R_rep found. If a
counterexample `R_rep≤0` appeared it would kill only this stronger relaxation
(R2 itself could remain positive, since `R2≥R_rep`). If `R_rep≥c n` proved,
then `R2≥c n` and `H−L≥R2≥c n`, giving TRMI(`c/lnθ`) and conditional
`Theta<theta` via Phase-7. No unconditional Theta claim; EOH out of scope.

---

## 4. Reproduction

From `runs/phase16/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New/updated Phase-16 scripts:
- `sequential_chain.py` (added `EZ,candidate,Rrep,R2`; outputs `sequential_chain.json`)
- `rep_scaling.py` -> `outputs/rep_scaling.json`
- `brancha_rep.py` -> `outputs/brancha_rep.json`
Copied Phase-0..15 scripts/outputs remain; no pycache/network/installs/git;
writes only this member directory.

---

## 5. Handoff to lead

- Actual `E[Z]`/R_rep independently implemented; identity failure confirmed:
  p2 actual `.617499500040` vs candidate `.612973524595`; p1,H u1,H s=.6,
  uniform,E Z values match lead; H×H `R_rep=.16250242=2×.08125121`.
- Pilot R_rep: p1 `.20499990`, p2 `.25355816`, H u1 `.08125121`,
  H s=.6 `.16662106`, uniform `.70359941/1.40719882/2.11079823`.
- All candidates positive; min `.08125121` at H u1 (per n `.02708374`).
  No negative; hierarchy `R_rep≤R2≤Rphi≤H−L`.
- Missing uniform proof `R_rep≥c n>0`; identity failure means candidate
  formula cannot replace actual E[Z]; only this relaxation is at risk if a
  negative is ever found, R2/Rphi remain separate candidates.
