# Pod E — Phase 34 brief (goal round 33): n18 6D hitting subspaces K≤F7^18; R2/Rphi via D-trie; seek drop/≤0

**Program:** Shannon C7 first-principles program · **Phase:** 34 (goal round 33)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-170` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase34/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Search **6D subspaces `K≤F7^18` hitting `{3,4}`** (every nonzero k∈K has some
coordinate in `{3,4}`), so `K∩D18={0}`, `K⊂A18`, uniform `p` on K⊥ (size
`7^{18−6}=7^12=13,841,287,201`) is exact P18 u1 minimizer. Evaluate **R2 and
R_phi via D-trie**; **seek further drop below n9 R2 `.006290758767` or
R2/Rphi≤0**. Include constructions/direct sums/shears/random greedy. Deliver
PHASE34_RESULTS/blocker/ledger. No unconditional Theta claim; EOH out of
scope.

## D-trie / MITM

`D=K⊥∩{0,±1}^18`, weights W_d=u1^{wt(d)}, Z=ΣW_d, leaves W/Z;
`m=Z/|K⊥|`, row K_x(x+d)=W_d/Z translation-invariant. `R2=Σ_i E[−ln C_i]
−target`, `Rphi=Σ_i E[φ(C_i)]−target`, `target=E[a]ln1/u`,
`E[a]=Σ_d(W/Z)wt`. Actual `H−L=12ln7−18lnθ=1.7642078122...` (6×n3
`.29403463537`). Naive offsets 3^18=387,420,489 huge: use **meet-in-middle
split9+9** (3^9=19,683 each) match syndromes Kd∈F7^6 summing to0, or direct
box enumerate for product D. Verify direct-sum additivity/tensor values.
D-trie cost grows with D; direct sums of n9 shear pairs D=39×39=1521;
n9 Rphi-best pair etc.

## Baselines (Phase29/30/31/33; global tested minima)

- n9 best-R2 shear rows `(4,5,0,2,5,1,1,0,0)`,`(5,3,4,5,5,6,6,1,1)`,
  `(0,0,0,0,0,0,1,2,3)`: R2 `+.0062907587671`, R_J `−.0208225701`,
  Rphi `+.516431574789`, R_full `.003175785`, H−L `.882103906111`, D39.
- Global n9 Rphi min `+.429682791149` at a DIFFERENT n9 shear (R2
  `.348599872`-ish/w3 earlier values; see Phase29 synthesis/PodS outputs).
- n12 PodS best R2 `+.043910864451` (order-min K*⊕K*), best Rphi
  `+.573899143626`; n15 best R2 `+.028246190993` (n6bestR2⊕n9shear), best
  Rphi `+.72638980658`; n18 direct sums: n9best⊕n9best R2
  `2×.006290758767=.012581517534`, Rphi `2×.516431574789=1.032863149578`,
  D=1521; H−L `1.7642078122`; no R2/Rphi≤0 found anywhere so far.
- R_J/rfull positivity already refuted; R2/Rphi only live target; all tested
  positive; n9 R2 tiny `.00629` remains overall lowest tested (to beat).
- n18 constructions dim6: n9(3D)⊕n9(3D), n6(2D)^3, n6⊕n12(4D), n15(5D)⊕line,
  K* repeats, shears/twists triangular across blocks, greedy/random 18-column
  covers of F7^6 (every nonzero k∈F7^6 hit{3,4}), order permutations.

## Phase-34 tasks

1. **w1:** implement n18 D-trie using MITM 9+9 matching syndromes in F7^6
   (or direct product box), verify known n9/n12/n15 and n18 direct sums
   additive (n9best⊕n9best D1521 etc), timing; report.
2. **w2:** construct/search n18 6D hitting K via direct sums/twists/shears
   (n9⊕n9 variants, n6^3, n15⊕line, random greedy covers); compute R2/Rphi;
   seek further drop or negative; report minima/bases/coverage.
3. **w3:** theory: n18 dim6 hitting ⇔ PG(5,7) (7^6−1)/6=19608 points /
   117648 nonzero vectors covered 3 classes; triangular upper-block shears
   preserve hitting; dimension/direct-sum behavior; why R2 may/may not
   continue drop; obstruction to negative.
4. **w4:** independent constructions/adversarial search: shears/order
   permutations around n9-best pair, n15best⊕line, n12+n6, greedy/random
   6D hitting covers; compute minima; seek negative/drop below .00629.
5. **w5:** PTC audit: independent n18 MITM/D-trie direct-sum values/H−L,
   audit w1–w4 minima/claims; deterministic PASS/FAIL.

## Deliverables

Root: `PHASE34_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
