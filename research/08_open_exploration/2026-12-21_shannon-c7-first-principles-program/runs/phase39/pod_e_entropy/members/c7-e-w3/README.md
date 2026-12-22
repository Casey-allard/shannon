# c7-e-w3 — Phase 39: general 7D hitting `K≤F7^21`; double-hyperplane covering, expected uncovered, move classes, lowering mechanism

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-185`) |
| Phase-39 target | theory PG(6,7)137257 points/823542 vectors, 21 double-hyperplanes, expected uncovered, greedy/repair, hitting-preserving moves, why general K might lower R2; no overclaim |
| Status | `partial` — covering/counting theory completed. **Arithmetic correction:** `(5/7)^21=.0008537117341`, so random iid 21-column expected uncovered is **823542·(5/7)^21=703.0674689, NOT ≈233**. Fixed-vector cover probability per column `2/7`; per-vector uncovered `(5/7)^21`; independent-vector Poisson heuristic hitting probability `≈e^{-703.07}~10^{-305.34}`; expected-uncovered<1 requires `m*=ln823542/ln(7/5)=40.483` columns (~2×21). Random 21 columns are far from covering; algebraic correlations can raise hitting probability (n9 random observed ~2e−4 vs independence heuristic e−16.5~7e−8) but structured/greedy/repair constructions are needed. Hitting-preserving moves classified: GL row ops trivial; RREF edits may break; column permutations preserve hitting but not R2/Rphi; triangular block shears preserve hitting; general shears/generator replacements require full823542-vector or box test. General K could alter D/trie/collision tails/target and in principle lower R2 below n9 or negative (no obstruction theorem), but no general construction/evaluation in this theory member (w1/w2/w4). No overclaim; no Θ claim. |
| Corridor | unchanged; EOH out of scope. |

---

## 1. Covering counts and random-column expectation (`scripts/01_covering_theory.py` → `outputs/01_covering_theory.json`)

- `K≤F7^7` (`K` dim7; ambient F7^21 coordinates; note generator columns `ℓ_i∈(F7^7)*`), nonzero vectors `7^7−1=**823542**`, PG(6,7) points `823542/6=**137257**`.
- Hitting: every nonzero `k` has some `ℓ_i(k)∈{3,4}`; equivalently `K∩{0,±1,±2}^21={0}`; 21 coordinate pairs yield **42 affine hyperplanes** `{ℓ_i=3}`, `{ℓ_i=4}` in `F7^7` covering all823542 nonzero vectors; each has `7^6=117,649` vectors; total incidences `42·117649=4,941,258`; average multiplicity `4,941,258/823,542=6.0000073`.
- For a fixed nonzero `k` and random column, `ℓ(k)` is uniform in F7; cover probability `2/7`, uncovered `5/7`. 21 iid columns: per-vector uncovered `(5/7)^21=0.000853711734`; expected uncovered `U=823542·(5/7)^21=**703.0674689**`. **Lead brief's ≈233 is an arithmetic error.** Independent-vector Poisson heuristic `P(U=0)≈e^{-U}≈10^{-305.34}`; union bound `P(U≥1)≤703` is useless. Expected `U<1` requires `m*=ln(823542)/ln(7/5)=**40.483`**, roughly double21.
- Dependencies: in actual 9D/3D random spans, observed hitting rate (~24/120000≈2e−4) is much larger than independent-vector heuristic `e^{-16.5}≈7e−8`, because coverage events of words in a subspace are strongly positively correlated; random/greedy 21-column cover still far from guaranteed (the independent estimate is only heuristic). Structured block/triangular/direct-sum constructions give existence of 7D hitting spaces; greedy set-cover/repair needed to find generic ones (w1/w2/w4).

---

## 2. Greedy/repair and hitting-preserving moves

- Greedy set cover: each column covers ~2/7 of vectors; choose columns maximizing newly covered/weight; after21 columns repair uncovered by replacing columns or local search. Hitting test over all823542 nonzero words (bitsets/rank/syndrome); target set cover integrality gap/timing is w1/w2/w4. No greedy construction computed in this theory member.
- **GL(7,7) row operations** leave K unchanged; RREF unique, row basis irrelevant.
- **RREF free-entry edits/pivot swaps:** may or may not preserve hitting; need full823542-vector or box test. Phase35 n9 analog: local feasible fraction29/84–43/84; global random hitting very rare.
- **Coordinate/column permutations:** preserve hitting (relabel F7^21 coordinates) but **do not preserve R2/Rphi/RJ/Rfull** (sequential order matters; only actual H invariant); they can change D-trie/collision sequence and are legitimate search moves.
- **Triangular upper-block shears** preserve hitting when diagonal blocks hitting; general ambient shears `x_i→x_i+λx_j` or generator replacements can break it.
- **General K** from 21 arbitrary cover columns has no block/tensor factorization; rank sums with other crystals generic, common intersections small, coset classes huge; `D=K⊥∩{0,±1}^21` for random K expected `3^21/7^7≈12,700` (vs39 for n9best), and D-trie/MITM10+11 evaluator is needed.

---

## 3. Why general K might lower R2; no obstruction proof

- Direct-sum dim7 minima are additive positive: R2 `.050201623`, Rphi `1.062086164`, far above n9 `.006290758767`/`.429682791`; block shears can lower R2 (n9 direct `.111998+`→`.006291`), so coupling matters.
- General columns change `D`, prefix trie, target E[a], and conditional collision tails; R2 is a delicate cancellation (n9 R2 `.00629`, RJ `−.02082`, Jensen gap `.02711`), Rphi robust. A non-block general hitting space could in principle reduce Jensen gaps or shift target enough to lower R2 further or cross zero; conversely it could increase. **No theoretical obstruction to a drop/negative value and no proof it cannot; no general-construction evaluation in this member** (w1/w2/w4 MITM scan). R_J/R_full already fail; R2/Rphi live.
- No invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase39/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_covering_theory.py` → `outputs/01_covering_theory.json`, `outputs/01_run.log` | covering counts, corrected expected uncovered703.067, Poisson/log/threshold numbers, move classes, general-K lowering theory |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase28–38 results/synthesis, phase39 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| PG(6,7) 137257 points/823542 vectors; 42 affine hyperplanes each117649; incidences4,941,258 avg multiplicity6.0000073 | exact counting | §1; `01_covering_theory.json` |
| Random iid21 columns: per-vector uncovered(5/7)^21=.000853711734; expected U=703.0674689 (NOT233); Poisson log≈−305.34; m* for E<1=40.483 | exact arithmetic+heuristic | §1; JSON |
| Hitting-preserving moves: GL trivial; RREF edits may fail; permutations preserve hitting not R2/Rphi; triangular shears preserve; general shears need full test | theory | §2 |
| General K could lower R2/negative; no obstruction proof; no general greedy/MITM evaluation in this theory member | **OPEN** | §3; blocker |
| Any Θ(C7) corridor movement | none | — |
