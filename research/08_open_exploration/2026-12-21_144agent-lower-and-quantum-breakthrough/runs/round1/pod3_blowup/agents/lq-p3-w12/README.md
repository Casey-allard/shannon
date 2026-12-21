# lq-p3-w12 — weighted vertex-blow-up / fiber-code lift engine

Status: complete for Round 1 (exact arithmetic; no baseline improvement).

## Result in one paragraph

I formalised the seed-aware replacement lift: a base seed `A ⊂ Z7^d` is replaced by
fiber codes `F_b ⊂ Z7^e`, giving a lift in `Z7^{d e}` of exact size
`W(A) = Σ_{a∈A} ∏_i |F_{a_i}|`. The sufficient seed-aware condition is: each `F_b`
is independent in `C7^{⊠e}`, and for every pair of symbols at cyclic base distance
`≥ 2` (which all five seeds require, since every seed uses all 7 symbols in every
coordinate) every cross pair is strongly separated. I verified all five seeds are
independent by an exact cyclic box-count (and direct Chebyshev on d≤5).

Explicit realisable families constructed and machine-checked:
- `e=1`: `F_b={(b)}`, weights all `1` (exhaustive search over all 492 realisable
  weight vectors shows max `W` per seed equals `|A|`, never beats baseline).
- `e=2`: `F_b={(b,t): t∈{0,2,4}}`, weights all `3`, `W=3^d |A|`, `D=2d`.
- `e=3`: `F_b={(b,x,y): (x,y)∈I2}` with an explicit maximum independent 10-set
  `I2 ⊂ Z7^2`, weights all `10`, `W=10^d |A|`, `D=3d`.

All constructed lifts are strictly below the certified baseline. The **best
constructed exact root is the original d5 seed lifted trivially (`e=1`)**:
`D=5, W=367, root=3.2578659667835159504... < B=3.2588407547461085`. The best
nontrivial lift is `e=3`, `d5_M367`: `D=15, W=36,700,000,
root=3.193824668294324027... < B`.

Exact kill for the all-pairs variant: if *all* distinct symbols' fibers must be
mutually cross-separated, then their union is independent in `C7^{⊠e}`, so
`W ≤ α(C7^{⊠e})^d` and the root is `≤ α(C7^{⊠e})^{1/e}`:
`3` (e=1), `√10=3.162277...` (e=2), `33^{1/3}=3.207534...` (e=3), all `< B`.
For `e=1` no seven nonempty pairwise cross-separated fibers exist at all
(at most three singletons fit, since `α(C7)=3`); the seven singletons are
mutually cross-separated only under the weaker seed-aware condition (adjacent
base symbols are not required to be separated).

An exhaustive e=1 search and the e=2 triple-sum relaxation
(`Σ_{b∈{k,k+2,k+4}} w_b ≤ α(C7^2)=10`) show where any weight>3 family would
have to live, but none was materialised in Round 1. **Honest status: no lift
found here beats `B`; no claim that weight>3 fiber families are impossible.**

## Materialised exact witness (two independent checks passed)

- File: `lq-p3-w12-discrete_z7-d8-M8748-v1.json`
- `kind=discrete_z7`, `d=8`, `claimed_M=len(points)=8748` distinct points.
- Source: `d4_M108` seed × `e2-uniform3` (`t_i∈{0,2,4}`), interleaved
  `(a_1,t_1,...,a_4,t_4)`.
- `W=3^4·108=8748`, exact root `8748^{1/8}=3.109843948884232563... < B`.
- sha256: `9a3d408685dcb722081b925c7e2e99687c7e9d8c9a4648e75823ef19f7ec1221`.
- Method 1 (exact cyclic box-count on `Z7^8`, integer numpy): every code point
  has closed-box count exactly 1, 0 conflicts.
- Method 2 (direct pairwise cyclic-coordinate `L∞`, 38,259,378 pairs): 0 conflicts.
- `verify_lifts.py` re-checks all three fiber families as well.

## Files

- `blowup_engine.py` — main exact script (seed checks, fiber families,
  e=1 exhaustive 492-vector enumeration, all-pairs kill, lift evaluation,
  witness materialisation).
- `blowup_engine.log`, `exact_output.json` — captured exact run output.
- `fiber_families.json` — explicit families, e=1 exhaustive table, all-pairs kill.
- `lifted_codes.json` — all 15 `(family, seed)` lifts with exact `D, W, root`
  and `beats_baseline=false`; compact generator descriptors for non-materialised
  lifts (fiber family + seed + interleaving formula; verified by block lemma).
- `verify_lifts.py`, `verify_lifts.log`, `verification_output.json` — independent
  two-method exact verification of the materialised witness.
- `e2_weight_relaxation.py`, `e2_relaxation.json` — e=2 necessary-condition
  relaxation maxima (targets only; d5/d7/d8 would beat B if the weight vectors
  with 4s were realisable, d4/d6 cannot even under relaxation).
- `kill_records.json` — exact kills and honest non-realisation notes.
- `submission.json` — machine-readable handoff.

## Exact commands

```
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w12
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error blowup_engine.py > blowup_engine.log 2>&1
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_lifts.py > verify_lifts.log 2>&1
```

## Limitations

- The full all-pairs variant is killed only for `e=1,2,3` (using known
  `α(C7)=3`, `α(C7^2)=10` and campaign-cited `α(C7^3)=33`).
- For the seed-aware variant, `e=2` weight>3 families were searched by MILP and
  not found; the relaxation permits beating `B` at d5/d7/d8 only with weight
  patterns containing 4s (e.g. `(3,3,4,4,3,3,3)`), which remain unconstructed.
- The `D` used is the honest dimension `d·e` of the replacement lift, not the
  prompt's ambiguous `d+e` shorthand. A literal `d+e` dimension cannot host
  these product lifts.
