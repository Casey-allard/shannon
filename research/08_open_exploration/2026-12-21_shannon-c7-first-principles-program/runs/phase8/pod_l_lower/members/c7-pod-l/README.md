# c7-pod-l — Phase 8 lead member: histogram decomposition certifies a=1,2,3; a=0 and a≥4 remain

**Role:** lead `c7-pod-l` (same 6 roster: lead + `c7-l-w1`..`c7-l-w5`).
**Tree/task:** `tree-6be26c8968d658d3`, `task-90` (`solve-p8-l`).
**Phase-8 dir:** `runs/phase8/pod_l_lower/`.

## Objective

Continue exact `α(Q²)` from the 90 known orbits; seek stronger symmetry/cuts
or a 22-set. Exact proof required; no finite-only Θ claim.

## Result

**Exact value NOT settled; rigorous interval stays `21 ≤ α(Q²) ≤ 22`
(`α(G′)∈[20,21]`).** No new orbit, no 22-set, no full exhaustion certificate.
**New Phase-8 lead result:** histogram-of-twos decomposition
(`a=#rows with m_x=2`) on the 90 known orbits gives `a∈{0:84,1:3,2:1,3:2}`
(no known orbit has a≥4). For `a=1,2,3` the fixed-doubled-row-support binary
MILPs are **all infeasible**, so there are **no unknown size-22 row-fibre
orbits with a=1,2,3**. Remaining open: `a=0` (binary supports,84 known
orbits; 49-var MILP timed out) and `a≥4` (no known orbit; SA found no
feasible pattern, best penalty>0; no proof).

### Histogram decomposition (`scripts/p8_fixedW.py`)

For `m_x∈{0,1,2}`, let `W={x:m_x=2}` (`|W|=a`), `b=#ones=22-2a`; `m` is
determined by `(W, U)` with `W⊆U={m≥1}`. Constraint for maximal clique `C`:
`2|W∩C|+|U\W∩C|≤4`. Thus `|W∩C|≤2`. `Aut(Q)` acts on `W`; for each
`Stab_Aut(Q)(0)`-orbit of `W` (translate a doubled row to0 for a≥1), fix
`w=1_W`, reduce to 49 binary variables `u_i=[m_i≥1]`, with `u_i=1` on `W`,
`Σu=22-a`, clique rows `Σ_{i∈C}u_i≤4-|W∩C|`, and sparse exact no-good cuts
`Σ_{i∈S'}u_i≤|S'|-1` on the `u`-supports of all known same-a orbit images
whose `w`-support equals `W`.

Results (HiGHS, exact status):
- **a=1:** W orbit reps1 (`{0}`), cuts15, **kInfeasible** (6.2s).
- **a=2:** W orbit reps10, cuts0/6, **all10 kInfeasible** (0.0–2.8s each).
- **a=3:** W orbit reps198, cuts0/6, **all198 kInfeasible** (10.8s total).
  Files `outputs/fixedW_a1.json`, `fixedW_a2.json`, `fixedW_a3.json`, logs.
- Therefore no unknown a=1,2,3 orbits. (Known3+1+2=6 non-binary orbits are
  exactly the known a=1,2,3 ones; all unknown possible orbits must be a=0
  or a≥4.)
- Known a=0 binary orbits=84. `scripts/p8_binary.py`: 49 binary vars,1379
  clique rows, cuts for all u0=1 images of84 binary orbits (10,142 cuts);
  HiGHS **kTimeLimit at55s** no solution/no infeasibility. Open.
- a≥4: known0; maximum `|W|` with `|W∩C|≤2` is10 (MILP, 1.6s), so not
  trivially impossible. `scripts/sa_hist.cpp` SA at fixed histogram a=4..11
  with swap moves preserving histogram did not reach penalty0 (bestP a4:2,
  a5:3,a6:3,a7:4,a9:5,a10:5; a8 poor mixing); no feasible pattern found, no
  proof of infeasibility. Open.

### Other lead checks

- **SA over all m∈{0,1,2}^49, sum22**, unit transfers with clique-excess
  penalty (`scripts/sa_m22.cpp`): 10.2M steps first run + more in second;
  zero-penalty states all lie in the known raw90 orbit images (18,744
  checked zero-known); **0 new feasible patterns**. Suggestive only.
- Canonical union of all accessible sources copied/verified = **90 distinct
  orbits** (`outputs/known_union_all.json`), all lifts UNSAT.
- 49-integer-variable random sampling without cuts in Phase7 gave0 new
  (carried); no new here.
- Binaries deleted.

### Workers (partial unless noted)

- w1: long highspy run on 90-cut model; logs show kTimeLimit (180s, no
  primal, nodes3590); partial.
- w3: verified raw count 23,912 = exact image set of known90 (orbit sizes
  294×73+147×16+98×1), all valid; custom B&B prototypes did not finish;
  no new pattern; partial, no exhaustion proof.
- w4: independent highspy + branch experiments; partial (timeouts).
- w5: penalty SA 914 chains, 2.24M steps, best penalty0 only at known
  patterns;0 new;5 MILP samples all known and lift-UNSAT; partial.
- w2: theta/H3 consolidation; H3 route closed for all C; no new strict
  multiplicative upper<θ(Q); Q theta-tightness open.

### Theta context

θ(Q)=5.216754752740535; θ(Q²)=27.214530150240957; θ(G′)∈[20,27.21453015]
unsolved; θ=θ′=Delsarte LP; fractional Haemers √21≤Θ(Q)≤H_f≤6.125 no
d/s<5.21675; H3 route dead for all constants via U1=4.0628815876,
U2=4.0122175913 and α≥21; universal finite H3 open. Rates: α21→√21=
4.582575695; α22→√22=4.690415760; both<θ(Q). One-way conditional
Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7); converse not established. No finite-only Θ claim.

## Files

`scripts/{build_cuts.py,p8_fixedW.py,p8_binary.py,p8_hist.py,sa_m22.cpp,sa_hist.cpp,hom_pattern.cpp?}`; `outputs/{known_union_all.json,known_canon.txt,cliques.txt,perms.txt,fixedW_a1/2/3.json,fixedW_a3.log,binary_result.json,sa_new*.txt,sa_log*.txt,sa_hist logs}`. All sources only; no binaries/scratch.

## Status

Phase 8 complete at lead deadline. **Proved:** no unknown size-22 orbits with
a=1,2,3; known raw count23,912 valid. **Open:** a=0 binary (MILP timeout),
a≥4 (no feasible found, unproved), theta-tightness/H3. Rigorous interval
`21≤α(Q²)≤22`; no22-set; no proof α≤21; no finite-only Θ claim.
