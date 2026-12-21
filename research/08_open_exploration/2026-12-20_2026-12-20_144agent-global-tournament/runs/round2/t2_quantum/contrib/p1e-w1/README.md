# p1e-w1 — Round 2, T-2: graph→tensor encoding / Strassen tensor-spectrum route (KILL)

**Agent:** `p1e-w1` · **Pod:** `pod1_transplant` · **Subteam:** `quantum_information` · **Round:** 2 · **Workstream:** T-2
**Date:** 2026-12-20 · **Status:** `killed` (precise exact falsifier; no candidate) · `is_candidate=false`, `gate_passed=false`
**Canonical run:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json 2> stderr.log` — exit 0, `all_exact_checks_passed: true`, `stderr.log` empty (16,357-byte JSON).

## 0. Assignment and outcome

T-2 asks for a fresh quantum/non-signaling global functional via an explicit **graph→tensor encoding** `G ↦ T_G` with `T_{G⊠H} ≅ T_G⊗T_H`, monotone under the graph co-homomorphism order, evaluated by a **Strassen tensor spectral point** (flattening rank, CVZ quantum functional `F^θ`, support functional, or a new rank-like invariant) to give a graph functional `φ(G)`; test whether `φ` is a genuine Vrana spectral point and passes gate v7 on all 14 keys.

**Outcome: every natural encoding/evaluation tested collapses; no candidate passes the gate.** Exact small-graph witnesses are given below. No Θ(C₇) bound is claimed or moved.

## 1. Closed Bucket named, and why this is not merely that Bucket

- **Bucket attempted to break: Bucket 2 (GL-invariant / rank / Haemers / CVZ floor)** — the assumption that every sound tensor-spectrum functional on a graph tensor is either a matrix/flattening rank (Haemers/minrank-type) or is forced to `≥ \mathcal H_f(C7)=3.5 > ϑ(C7)`. Secondary: **Bucket 3** (Hilbert/PSD/θ collapse), **Buckets 14/24** (scalar clique 3-tensor functors).
- **Why the construction is not merely Bucket 2/3:** it uses a **non-fitting pattern tensor** built from the exact strong-product-multiplicative matrix `N_G=I+A_G`,
  `T_G^{H0}(v_1,…,v_r) = ∏_{ab∈E(H0)} N_G(v_a,v_b)`,
  and evaluates it with tensor spectral points **strictly more general than matrix rank**: the bipartition flattening rank, the CVZ quantum functional `F^θ` (an entropy functional, not a rank), and the Sawin–Tao support functional. It is not a fitting matrix (no forced zeros on non-edges), not a GL-invariant norm of `A_G`, not a Hilbert/POVM/SDP relaxation, and not the Bucket-14/24 closed-clique functor `T_G^{(3)}(c)`.
- **What happened:** flattening ranks give `≥ n` (7 on C₇); the CVZ quantum functional at uniform θ has a rigorously bounded value `> 4.39` on C₇ (exact Rényi-2 bound `≥ 3.7846 > ϑ(C₇)`) for **all 29 connected patterns on r=3,4,5 vertices**; the support functional gives `n`; for the closed-neighbourhood clique tensor `T_G^{(3)}` the archived Stage-30 monomial border-subrank degenerations (verified here) force **every** tensor spectral point to `≥4` on C₇, `≥3` on C₅/C̄₇.

## 2. The encoding and its exact functoriality (all verified in `script.py`)

`N_G := I + A_G`. It is the unique matrix-level strong-product homomorphism used here: `N_{G⊠H}=N_G⊗N_H`.

For a connected pattern `H0` on `r` parties:
`T_G^{H0}(v_1,…,v_r) = ∏_{ab∈E(H0)} (I+A_G)_{v_a v_b}` (0/1 tensor).
Main instance: `H0 = star P3`, `r=3`, edges `{0,1},{0,2}`:
`T_G(v_0,v_1,v_2) = N_G[v_0,v_1]\,N_G[v_0,v_2]`, i.e. `np.einsum('ab,ac->abc', N_G, N_G)`.

**Exact identities checked by integer array equality (no floating point):**
- `T_{G⊠H}^{H0} = T_G^{H0} ⊗ T_H^{H0}` for `(C5,K2)`, `(C5,C4)`, `(C7,C7)`, `(C5,K2)`/`(C5,C4)` for the triangle pattern, and a 4-party path on `(C5,C5)`: **all true**.
- `T_{G⊔H}^{H0} = T_G^{H0} ⊕ T_H^{H0}` (block diagonal) for the same pairs: **all true**.
- `T_{\bar K_m}^{H0} = ∑_v e_v^{⊗r}` (diagonal tensor) for `m=2,3,4`: **all true**. Hence any normalized additive tensor spectral point gives `φ(\bar K_m)=m`, `φ(K_1)=1`, `φ(G⊔H)=φ(G)+φ(H)`, `φ(G⊠H)=φ(G)φ(H)` (S1,S2,S4).
- The only missing Vrana axiom is **S3, co-homomorphism monotonicity**; it fails explicitly (§3).

So `φ_Φ(G) := Φ(T_G^{H0})` is an **exact tensor-spectrum point** (normalized, `⊠`-multiplicative, `⊔`-additive). It is not automatically a Vrana graph spectral point: S3 is not implied.

## 3. `φ` from the flattening-rank tensor spectral point — exact 14-key table and gate v7

For the star-P3 pattern take `φ(G) = rk_{0|12}(T_G^{star})` = rank of the `n × n²` flattening across party 0 vs parties {1,2}. This is a genuine tensor spectral point: multiplicative under `⊗`, additive on `⊕` (block diagonal), monotone under local linear restrictions, `φ(K_1)=1`.

**Exact values on all 14 gate keys** (`output.json → flattening_rank_tensor_point.values_14_keys`):

| key | value | key | value | key | value |
|---|---|---|---|---|---|
| Kbar_2 | 2 | P3 | 3 | C5 | 5 |
| Kbar_3 | 3 | C4 | 4 | C7 | **7** |
| Kbar_4 | 4 | P6 | 6 | Cbar7 | **7** |
| C9 | 9 | Pet | 10 | C5_sq | 25 |
| C7_sq | 49 | C7_x_Cbar7 | 49 | | |

Exactness: for each graph the rank over `F_1000003` equals the number of rows `n`; integer rank over `F_p` is a lower bound for rank over `ℚ`, and `n` rows is an upper bound, so each value is exactly `n` over `ℚ`. For C₅, C₇, C̄₇ the diagonal-section columns `(v,v)` form the matrix `N_G` with `det N_{C5}=3`, `det N_{C7}=3`, `det N_{Cbar7}=5` (exact Bareiss determinants, nonzero) giving the `n` lower bound directly. (C₉ has `det N_{C9}=0`, `rank N_{C9}=7`, but flattening rank is still exactly 9; the `\bar K_m` values are `m`.)

**Gate v7 result (official shared verifier, run from campaign root):**
`runs/round2/t2_quantum/contrib/p1e-w1/failed_candidates/P1E-W1-TENSOR-PATTERN-FLATRANK/gate_result.json` — `gate_version: 2026-12-20-v7`, **42 checks, `passed: false`, exit code 2; 5 failed checks**:
- `gate0.monotonicity.Cbar7_le_C5` (observed Cbar7=7 > C5=5)
- `gate0.monotonicity.P3_le_Kbar_2` (3 > 2)
- `gate0.monotonicity.C4_le_Kbar_2` (4 > 2)
- `gate0.monotonicity.P6_le_Kbar_3` (6 > 3)
- `gate3.C7_below_vartheta` (C7=7 > ϑ(C₇)=3.317667…; margin −3.682)

All other 37 checks pass (validity on K̄_m, lower bounds, submultiplicativity with equality, C₅≥√5, C̄₇ above ϑ(C̄₇), complement duality `C7·Cbar7=49≥7`). The candidate passes `C5/C5²/C7²` checks only; it fails Gate 3 decisively. The failed candidate record is retained at
`failed_candidates/P1E-W1-TENSOR-PATTERN-FLATRANK/{manifest.json,evaluate.py,output.json,gate_result.json,gate_stdout.json,stderr.log}`.

**Co-homomorphism monotonicity witness.** In Vrana's co-order, `C̄7 ≤ C5` because there is a graph homomorphism `C7 → C5`; explicit verified map `(0,1,0,1,2,3,4)`. Also `C5 ≤ C7` via the verified homomorphism `C5 → C̄7`, `(0,2,0,2,4)`. (No homomorphism `C5→C7` exists — brute force.) The flattening functional gives `φ(C̄7)=7 > 5=φ(C5)`, violating the required `φ(C̄7) ≤ φ(C5)`. Hence it is not a Vrana spectral point. This failure is structural for `N_G`-density-type evaluations: edge-rich graphs receive larger tensor values, whereas Vrana points decrease under adding edges.

## 4. CVZ quantum functional `F^θ` on the pattern tensors — exact Rényi-2 kill

CVZ quantum functional at uniform θ (Cycle-29 archive formula for r=3; natural uniform-θ higher-order extension for r=4,5):
`F_{1/r}(T) = sup_{A_1,…,A_r∈GL} 2^{(1/r) Σ_j H(ρ_j((A_1⊗…⊗A_r)T))}`.
Since `A=I` is admissible and von Neumann entropy `H ≥ H_2` (Rényi-2):
`F_{1/r}(T) ≥ 2^{(1/r)Σ_j H(ρ_j(T))} ≥ 2^{(1/r)Σ_j H_2(ρ_j(T))} = (∏_j ‖T‖^4 / Tr((M_j M_j^T)^2))^{1/r}`,
where `M_j` is the flattening of `T` at party j and `‖T‖² = #ones(T)`. The right side is an **exact rational** computed with Python integers/Fractions.

**r=3 (the archived formula):**

| graph/pattern | support size | raw `F` at `A=I` (float, diagnostic) | exact Rényi-2 lower bound | > ϑ(C₇)? |
|---|---|---|---|---|
| C5 / star P3 | 45 | 3.327605 | 2.703284 | n/a |
| C5 / triangle K3 | 35 | 3.473954 | 2.951807 | n/a |
| C7 / star P3 | 63 | 4.494594 | **3.784598** | **yes** |
| C7 / triangle K3 | 49 | 4.871223 | **4.132530** | **yes** |
| Cbar7 / star P3 | 175 | 3.167983 | 2.196912 | n/a |
| Cbar7 / triangle K3 | 133 | 3.519158 | 2.618653 | n/a |

**All connected patterns on r=3,4,5 vertices (exact Rényi-2 bound on C₇):** r=3: 2 patterns, **0 below ϑ**, min bound `3.784598`; r=4: 6 patterns, **0 below ϑ**, min `3.836174`; r=5: 21 patterns, **0 below ϑ**, min `3.792607`. The comparison `prod > (3.3176672073940954)^r` is done in exact `Fraction` arithmetic. Outside C₇ the raw values can be smaller (e.g. C5/Cbar7), but the functional is already killed on C₇ because Gate 3 requires `φ(C7) < ϑ(C7)`. Moreover, the raw `A=I` values themselves (4.49, 4.87) are far above ϑ(C₇); the exact bound alone suffices for a proof-level kill of `F^θ` on all 29 patterns.

**Caveat:** the Rényi-2 bound is exact given the CVZ formula; the sup over GL is only lower-bounded (not computed), which is all that is needed to show `F^θ(T_{C7}) > ϑ(C7)`. The r=4,5 uniform-θ formula is the natural higher-order extension of the archived r=3 uniform-θ expression. The r=3 case alone already collapses every 3-party pattern tensor.

## 5. Sawin–Tao support functional on the pattern tensors

`ρ_supp(Φ) = max_{P∈P(Φ)} exp(min_j H(P_j))` (Sawin–Tao; a rank-like tensor invariant/lower bound).
For `G ∈ {C5, C7, Cbar7}` (all vertex-transitive, `N_G` regular: row sums 3,3,5), the uniform distribution on the support of `T_G^{star}` or `T_G^{triangle}` has **uniform marginals** on all `n` values in every party (verified exactly by integer counts in `output.json → sawin_tao_support_functional.regularity_checks`; support sizes 45/63/175 and 35/49/133). Hence `min_j H(P_j) = log₂ n` at the maximum possible entropy, so
`ρ_supp(T_{C5})=5`, `ρ_supp(T_{C7})=7`, `ρ_supp(T_{Cbar7})=7` — the same Gate-3 and monotonicity failures. (For C₅ the value 5 exceeds even 2.5.)

## 6. Closed-neighbourhood clique tensor `T_G^{(3)}`: all tensor spectral points collapse (Stage-30 certificates re-verified)

The complete pattern `K3` gives the closed-neighbourhood 3-clique tensor `T_G^{(3)}(v_1,v_2,v_3)=N_G[v_1,v_2]N_G[v_2,v_3]N_G[v_3,v_1]` (1 iff pairwise closed-adjacent). Stage-30 Thms S30-3C.1/3C.2 (`research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md`) prove monomial border-subrank degenerations `⟨r⟩ ≤_deg T_G^{(3)}`. `script.py` independently re-checks the explicit certificates:
- C₇: `⟨4⟩ ≤_deg T_{C7}^{(3)}`, 8 off-diagonal cliques, min off-diagonal exponent `+1` → **valid**.
- C₅: `⟨3⟩ ≤_deg T_{C5}^{(3)}`, 4 off-diagonal cliques, min `+1` → **valid**.
- C̄₇: `⟨3⟩ ≤_deg T_{Cbar7}^{(3)}`, 3 off-diagonal cliques, min `+1` → **valid**.

Consequently every degeneration-monotone, `⊠`-multiplicative tensor spectral point `Φ` (all Strassen support functionals, all CVZ quantum functionals, slice rank, asymptotic subrank, border/asymptotic rank) satisfies `Φ(T_{C7}^{(3)}) ≥ 4 > ϑ(C7)`, `Φ(T_{C5}^{(3)}) ≥ 3 > √5`, `Φ(T_{Cbar7}^{(3)}) ≥ 3 > √5`. This is the archived Stage-30 total-collapse theorem (prior art); our contribution is re-verifying its exact certificates and connecting it to the T-2 template. **No non-flattening tensor spectral point can escape on this tensor.**

## 7. Other natural encodings — exact small-graph falsifier witnesses

| encoding / evaluation | witness | exact failure |
|---|---|---|
| adjacency matrix `A_G` as 2-tensor | `K2, K2` | `K2⊠K2=K4` has 6 edges (12 directed ones); `A_K2⊗A_K2` has 4 nonzero entries; 8 differing matrix entries → **not multiplicative** |
| conflict / non-adjacency matrix `A_{\bar G}` | `C5, K1` (and `C5,K2`) | `A_{\overline{C5⊠K1}}=A_{\bar C5}=A_{C5}` has 10 nonzero entries but `A_{\bar C5}⊗A_{\bar K1}=0`; with K2: 40 vs 0 → **not multiplicative** |
| independence-tuple tensor `I_G^{(k)}` (k=2) | same as conflict matrix | same witness → **not multiplicative** |
| edge-wire graph tensor without loop wires | `K2,K2` | `K2⊠K2=K4` has 6 edge wires; `T_K2⊗T_K2` has 2 wires → **not multiplicative** |
| edge-wire graph tensor **with** loop wires | `K1` | multiplicative (`T_{G⊠H}=T_G⊗T_H`) but `T_{K1}^{loop}=⟨2⟩` (2×2 identity), so every tensor spectral point gives `φ(K1)=2≠1` → **normalization S4 fails**; also disjoint union maps to tensor product `T_{G⊔H}=T_G⊗T_H`, not direct sum, so S1 fails in general |
| pattern tensor + flattening rank | `Cbar7, C5` | `φ(Cbar7)=7 > 5=φ(C5)` → **S3 fails**; `φ(C7)=7>ϑ` → Gate 3 fails |
| pattern tensor + CVZ quantum functional | `C7` | exact Rényi-2 lower bound `≥3.784598 > ϑ(C7)` for all 29 patterns → Gate 3 fails |
| pattern tensor + Sawin–Tao support functional | `C7,Cbar7,C5` | `(7,7,5)` → Gate 3 fails; Cbar7≠≤C5 fails |
| closed-neighbourhood `T_G^{(k)}` (`k=2,3,4`) + any tensor point | Stage-30 | `T_G^{(2)}=N_G`: rank `7`, inertia `7`, Schatten sums `≥7`; `T_G^{(k)}, k≥3`: every tensor point `≥4` on C7, `≥3` on C5/Cbar7 |

## 8. Exact falsifier theorem (small-graph witnesses)

**Theorem (T-2 kill for the pattern-tensor route).** Let `H0` be a connected simple graph on `r∈{3,4,5}` vertices, let `T_G^{H0}(v_1,…,v_r)=∏_{ab∈E(H0)}(I+A_G)_{v_a v_b}`, and let `Φ` be any Strassen tensor spectral point. Then:
1. `φ_Φ(G):=Φ(T_G^{H0})` is normalized, `⊠`-multiplicative and `⊔`-additive with `φ_Φ(\bar K_m)=m`. (Exact verified functoriality.)
2. **Flattening rank (any bipartition):** `φ(C5)=5`, `φ(C7)≥7`, `φ(Cbar7)≥7`; more precisely the 1-party-vs-rest ranks equal `n` (table §3). So `φ(C7)<ϑ(C7)` fails (Gate 3) and `φ(Cbar7)≤φ(C5)` fails.
3. **CVZ quantum functional** `F_{1/r}` (uniform θ, r=3 archived formula; r=4,5 natural extension): `F_{1/r}(T_{C7}^{H0}) ≥ 3.784598 > ϑ(C7)=3.317667…` for every one of the 29 connected patterns `H0` (r=3: 2, r=4: 6, r=5: 21) — exact rational Rényi-2 bound. So Gate 3 fails for every one.
4. **Sawin–Tao support functional:** `ρ_supp(T_{C5})=5`, `ρ_supp(T_{C7})=7`, `ρ_supp(T_{Cbar7})=7` (uniform-on-support marginals, verified exactly), so Gate 3 and monotonicity fail.
5. **Clique pattern `H0=K3`:** every tensor spectral point (including all support/quantum functionals, slice/asymptotic/subrank/border rank) is `≥4` on C₇, `≥3` on C₅ and C̄₇ via the re-verified Stage-30 degenerations `⟨4⟩≤_deg T_{C7}^{(3)}`, `⟨3⟩≤_deg T_{C5}^{(3)}`, `⟨3⟩≤_deg T_{Cbar7}^{(3)}`.
6. **Non-multiplicative natural tensors:** `A_G` fails at `(K2,K2)`; `A_{\bar G}` and the independence tensor fail at `(C5,K1)`; loop-wire edge tensors fail normalization at `K1`; loop-free edge tensors fail multiplicativity at `(K2,K2)`.

Hence **no natural graph→tensor encoding + tensor-spectral-point evaluation in this family yields a candidate passing gate v7**; the family is killed, and the explicit witnesses above are the smallest refutations. There is no missing all-d proof: the kill is exact.

## 9. What is exact vs. numerical vs. inference

| Item | Status |
|---|---|
| `T_{G⊠H}=T_G⊗T_H`, `T_{G⊔H}=T_G⊕T_H`, `T_{\bar K_m}` diagonal (r≤4 small checks) | **exact integer verification** |
| Flattening-rank values on all 14 keys (2,3,4,3,4,6,9,10,5,7,7,25,49,49) | **exact** (mod-p rank = n and diagonal minor determinant nonzero; exact Bareiss dets 3,3,5) |
| Gate v7 failure list (5 checks) via shared verifier | **exact execution** (`gate_result.json`, exit 2) |
| CVZ quantum functional Rényi-2 lower bound `≥3.78` on C₇ for all 29 patterns | **exact rational computation** given the CVZ formula; formula for r=3 from archive Cycle29, r=4,5 natural uniform extension |
| Raw `F` at `A=I` values 4.4946, 4.8712, etc. | **numerical float64** (diagnostic only; not used for the proof) |
| Sawin–Tao support functional values 5,7,7 | **exact** given uniform marginals (verified integer counts) and `H(P)≤log₂ n` |
| Stage-30 degenerations re-verified | **exact** integer certificate check; Stage-30 theorems are archived prior results (`[PROVED]` in archive) |
| Witnesses for adjacency/conflict/edge-wire encodings | **exact** integer array comparisons |
| "No natural encoding passes" | **verified for the enumerated family** (r∈{3,4,5} patterns, flattening/support/CVZ, 2-tensor N_G, edge-wire, conflict), not a claim about all possible tensor invariants |

## 10. Files and reproduction

- `script.py` — self-contained audit/falsifier (numpy + stdlib; `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`); writes `output.json` (16,357 B) and empty `stderr.log`.
- `output.json` — captured stdout: `all_exact_checks_passed: true`; 14-key values, CVZ bounds, support functional, Stage-30 certificate checks, witnesses, official gate summary.
- `submission.json` — Round-2 submission (`agent: p1e-w1`, `round: 2`, `status: killed`, `is_candidate: false`, `gate_passed: false`).
- `failed_candidates/P1E-W1-TENSOR-PATTERN-FLATRANK/` — retained failed candidate: `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json` (gate v7, 42 checks, 5 failures), `gate_stdout.json`, `stderr.log`.
- `explore_patterns.py`, `explore_quantum*.py`, `explore_gate14.py` + `explore_*_out.txt` — exploratory scripts/outputs kept as supporting evidence (same directory; all wrote only here).
- No `__pycache__`, no writes outside `runs/round2/t2_quantum/contrib/p1e-w1/`; Round-1 artifacts untouched.


---

**Final shared-gate rerun note (lead):** after the Round-2 gate update to `GATE_VERSION=2026-12-20-v7`, all three worker candidate/kill records in this directory were re-run through `checks/verify_candidate.py`; the `gate_result.json` files now carry gate version `2026-12-20-v7`. The failure lists are unchanged from v6 (the added v7 co-homomorphism inequalities P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3, P6<=C7 are all satisfied by these vectors). Text above that says 'v6' records the schema under which the analysis was performed.
