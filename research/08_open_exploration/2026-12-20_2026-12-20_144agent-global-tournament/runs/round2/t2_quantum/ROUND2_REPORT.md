# ROUND 2 — T-2 quantum/non-signaling global functional

- **Round:** 2 · **Workstream:** T-2 · **Shared task:** `task-17` (tree `c5f2cc0dd3e255de`)
- **Pod/subteam:** `pod1_transplant` / `quantum_information`
- **Headcount:** 4 — `pod1-qinfo` (lead) + `p1e-w1`, `p1e-w2`, `p1e-w3` (reactivated from Round 1)
- **Root:** `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/t2_quantum/`
- **Status:** complete. **0 survivors; 0 of 6 candidate/kill records pass final gate v7; corridor unchanged.**

## 1. Verdict

T-2 requested a fresh quantum/non-signaling-derived global functional that breaks a named closed Bucket 1–28 assumption, with an all-d (all finite graphs) proof or a precise falsifier; reusing the Round-1 flat/Hilbert or fractional-packing collapse was forbidden. Four agents tried four distinct fresh routes:

1. `pod1-qinfo` — general obstruction taxonomy/no-survivor theorem.
2. `p1e-w1` — graph→tensor encoding with Strassen tensor spectral points.
3. `p1e-w2` — universal graph projection algebra: all-state, tracial, K_0/order and matrix tensor norms.
4. `p1e-w3` — Bell-local / quantum / almost-quantum / quantum-commuting / NS graph-homomorphism games.

All four routes terminate in exact collapses or explicit falsifiers. **No fresh quantum/NS functional passes gate v7; no all-d theorem producing a sub-$\vartheta(C_7)$ point survives.** The final report does not claim a $\Theta(C_7)$ bound.

## 2. Members and artifacts

| Member | Status | Directory | Main outcome |
|---|---|---|---|
| `pod1-qinfo` | `proved (written proof)` | `contrib/pod1-qinfo/` | Conditional obstruction lemmas + exact gate-v7 failure table for $\vartheta$, $\bar\chi_f$, $\alpha$, $\lfloor\vartheta\rfloor$ |
| `p1e-w1` | `killed` | `contrib/p1e-w1/` | Pattern tensor from $N_G=I+A_G$: exact functoriality; flattening rank fails v7 monotonicity/Gate 3; CVZ quantum functional ≥3.78 > $\vartheta(C_7)$ for all 29 patterns $r=3,4,5$ |
| `p1e-w2` | `proved (written proof)` | `contrib/p1e-w2/` | Exact corner chain `CLQ ⊆ T_tr ⊆ S=TH(bar G) ⊆ STAB°`; all-state→$\vartheta$, tracial→$\bar\chi_f$, K_0→$\alpha$; three v7 kills |
| `p1e-w3` | `proved (written proof)` | `contrib/p1e-w3/` | Homomorphism-game integer hierarchy; C7 pinned to 4 > $\vartheta(C_7)$; Bell-local/fractional endpoints; two v7 kills |

Each directory contains `submission.json`, `README.md`, runnable `script.py`, and exact `output.json` (+ logs/auxiliary files). All four main scripts were re-run during integration: exit 0, empty stderr, JSON parses.

## 3. Final shared-gate v7 ledger — 6 records, 0 passed, all retained as kills

Gate moved from v6 (assigned in brief) to **`GATE_VERSION=2026-12-20-v7`** during the round; v7 adds `P3<=Kbar_2`, `C4<=Kbar_2`, `P6<=Kbar_3`, `P6<=C7`. All six records were re-run under v7; every `gate_result.json` carries `2026-12-20-v7`, `passed:false`.

| Candidate ID | Agent | Path | Failed checks under v7 |
|---|---|---|---|
| `P1E-W1-TENSOR-PATTERN-FLATRANK` | p1e-w1 | `contrib/p1e-w1/failed_candidates/P1E-W1-TENSOR-PATTERN-FLATRANK/gate_result.json` | `gate0.monotonicity.Cbar7_le_C5`, `P3_le_Kbar_2`, `C4_le_Kbar_2`, `P6_le_Kbar_3`, `gate3.C7_below_vartheta` |
| `P1E-W2-R2-ALLSTATE-THETA` | p1e-w2 | `contrib/p1e-w2/kills/theta_state_corner/gate_result.json` | `gate3.C7_below_vartheta`, `gate3.Cbar7_above_vartheta` |
| `P1E-W2-R2-TRACIAL-CHIBARF` | p1e-w2 | `contrib/p1e-w2/kills/tracial_chibarf/gate_result.json` | `gate3.C7_below_vartheta` |
| `P1E-W2-R2-K0-ORDER-ALPHA` | p1e-w2 | `contrib/p1e-w2/kills/k0_order_alpha/gate_result.json` | `gate0.known_lower_bound.C7`, `gate1.submultiplicative.C5_sq`,`C7_sq`,`C7_x_Cbar7`, `gate2.C5`, `gate3.Cbar7_above_vartheta`, `complement_duality.C7_Cbar7` |
| `POD1E-W32-HOM-LOCAL-CLIQUECOVER` | p1e-w3 | `contrib/p1e-w3/candidate/gate_result.json` | `gate3.C7_below_vartheta` only |
| `POD1E-W32-HOM-NS-FRAC` | p1e-w3 | `contrib/p1e-w3/candidate_ns/gate_result.json` | `gate3.C7_below_vartheta` only |

All candidate directories have `manifest.json`, `evaluate.py`, `output.json`, `gate_result.json`. **No `passed:true` record exists under T-2.**

## 4. What was attempted and why each fresh route failed

### 4.1 `p1e-w1` — graph→tensor / Strassen tensor-spectrum route (tries to break Bucket 2/3 floor)

- **Fresh object:** pattern tensor $T_G^{H_0}(v_1,\ldots,v_r)=\prod_{ab\in E(H_0)}(I+A_G)_{v_a v_b}$. Exact array equality confirms $T_{G\boxtimes H}=T_G\otimes T_H$, $T_{G\sqcup H}=T_G\oplus T_H$, and $T_{\overline K_m}$ diagonal. Main instance: star $P_3$ ($r=3$).
- **Flattening-rank point:** exact 14-key values
  `Kbar 2,3,4; P3=3,C4=4,P6=6,C9=9,Pet=10; C5=5,C7=7,Cbar7=7; C5_sq=25,C7_sq=49,C7⊠Cbar7=49`.
  It fails v7: `Cbar7=7 > C5=5` despite explicit co-homomorphism $\overline{C_7}\le C_5$ (hom $C_7\to C_5=(0,1,0,1,2,3,4)$), `P3=3>Kbar_2=2`, `C4=4>2`, `P6=6>Kbar_3=3`, and `C7=7>\vartheta(C_7)`.
- **CVZ quantum functional $F^\theta_{1/r}$:** exact rational Rényi-2 lower bound on $T_{C_7}^{H_0}$ is ≥ **3.784598** for every one of the 29 connected patterns $r=3,4,5$ (minima: 3.784598 r3, 3.836174 r4, 3.792607 r5), all $>\vartheta(C_7)=3.317667$. Raw r=3 values: star 4.494594, triangle 4.871223.
- **Sawin–Tao support functional** on C5,C7,Cbar7 = 5,7,7. Stage-30 degenerations `<4> ≤_deg T_{C7}^{(3)}`, `<3> ≤_deg T_{C5}^{(3)}`, `<3> ≤_deg T_{Cbar7}^{(3)}` re-verified; every tensor spectral point is ≥4 on C7.
- **Other encodings killed:** adjacency $A_G$, conflict matrix $A_{\bar G}$, edge-wire tensor fail multiplicativity or normalization at $K_2\boxtimes K_2$, $C_5\boxtimes K_1$, etc.

### 4.2 `p1e-w2` — universal projection algebra / state / tracial / K_0 / matrix tensor norms (tries to break Bucket 16/28 + state θ-tightness)

- Let $A(G)=C^*\langle p_v:p_v=p_v^*=p_v^2,\ p_up_v=0 \text{ for non-adjacent distinct }u,v\rangle$, `CLQ(G)` clique polytope, `T_tr(G)` tracial trace vectors, `S(G)` all-state trace vectors. Exact chain:
  $$\mathrm{CLQ}(G)\subseteq T_{\mathrm{tr}}(G)\subseteq S(G)=\mathrm{TH}(\overline G)\subseteq \mathrm{STAB}(G)^\circ.$$
  Hence on vertex-transitive graphs $\bar\chi_f(G)\ge\phi_{\mathrm{tr}}(G)\ge\vartheta(G)\ge\alpha(G)$.
- **All states** collapse to $\vartheta$ (Lovász umbrella/theta body) — kill `P1E-W2-R2-ALLSTATE-THETA`, boundary equalities fail strict Gate 3.
- **Tracial states** squeezed $[\vartheta,\bar\chi_f]$; prior certified $\mathrm{NPA}_2^{tr}$ dual bounds force $\phi_{\mathrm{tr}}=\bar\chi_f$ on $C_5,C_7,\overline{C_7}$: $C_7=7/2=3.5>\vartheta(C_7)$ — kill `P1E-W2-R2-TRACIAL-CHIBARF`.
- **K_0/order relaxation** with only orthogonality gives $\alpha$; smallest witness $C_5^{\boxtimes2}=5>4=\alpha(C_5)^2$, $C_5=2<\sqrt5$; kill `P1E-W2-R2-K0-ORDER-ALPHA`.
- **Matrix tensor norms of $M_G=J+A_G$:** rank multiplicative with right normalization but $\operatorname{rank}(M_{C_7})=7$ over $\mathbb Q,\mathbb F_2,\mathbb F_5,\mathbb F_7$ (6 over $\mathbb F_3$); nuclear/operator/Frobenius values at C7 are 15.987918/9/9.539392 and violate $\varphi(K_m)=1$ for nuc/op. No sub-$\vartheta$ norm.
- SDP cross-checks (cvxpy/CLARABEL) confirm $\vartheta(\mathrm{Pet})=4$, $\vartheta(C_9)=4.36008958$, residuals ≤1.4e-8.

### 4.3 `p1e-w3` — correlation-polytope / nonlocal graph-homomorphism games (tries to break Bell-local/almost-quantum hierarchy)

- For correlation class $\mathcal C\in\{\mathrm{loc},q,\mathrm{aq},\mathrm{qc},\mathrm{ns}\}$, define $\varphi_{\mathcal C}(G)=\chi_{\mathcal C}(\overline G)$ (least $q$ for a perfect $\overline G\to K_q$ strategy). Exact integer hierarchy
  $$\bar\chi_f(G)=\chi_f(\overline G)\le\chi_{qc}(\overline G)\le\chi_{\mathrm{aq}}(\overline G)\le\chi_q(\overline G)\le\chi(\overline G)=\bar\chi(G).$$
- On $C_7$: endpoints $7/2$ and $4$ pin every intermediate threshold to the integer **4**, $>\vartheta(C_7)$; on $C_5$ and $\overline{C_7}$ all are pinned to **3**. So almost-quantum/quantum/NS thresholds all collapse to classical integer clique-cover on the gate keys.
- Retained v7 kills: `POD1E-W32-HOM-LOCAL-CLIQUECOVER` (Bell-local = integer clique-cover; C7=4,Cbar7=3,C5=3,C9=5,Pet=5,C5²=8,C7²=14,C7⊠Cbar7=11; fails only Gate3 C7) and `POD1E-W32-HOM-NS-FRAC` (NS fractional packing; C7=7/2; fails only Gate3 C7).
- Additional no-go: (T2-B) complement-dual construction $\varphi(G)=|V|/\psi(\overline G)$ from any valid lower bound $\psi$ gives $\ge7/\vartheta(\overline{C_7})=\vartheta(C_7)$; (T2-C) any assisted independence parameter $\le\alpha^*(C_7)=\lfloor\vartheta(C_7)\rfloor=3$ fails gate0 C7 lower 3.258840; (T2-D) monotone correlation-set relaxations of a quantum-optimal game are pointwise ordered relative to $\vartheta$ and cannot be asymmetric.

### 4.4 `pod1-qinfo` — obstruction taxonomy (why no tested quantum/NS class can survive)

- **θ-cap:** any 14-key functional with $\varphi(G)\le\vartheta(G)$ pointwise fails strict Gate 3 on $\overline{C_7}$ (needs $>\vartheta(\overline{C_7})+10^{-9}$-relative margin). Covers $\vartheta,\vartheta'=\vartheta,\vartheta^+$, tracial/state bounds, every contraction collapsing to $\vartheta$.
- **NS collapse:** fractional packing $\bar\chi_f$: C7=7/2, Cbar7=7/3 — fails Gate3 C7.
- **Entanglement-sound dilemma:** if $\varphi$ is normalized, strong-product-submultiplicative and an upper bound on entanglement-assisted zero-error capacity ($\varphi(G)\ge\Theta_*(G)$), then $\varphi(C_7)<\vartheta(C_7)$ implies the strictly harder open $\Theta_*(C_7)<\vartheta(C_7)$. A T-2 survivor must either prove that or be **entanglement-unsound**.
- **Rank wall:** known entanglement-unsound rank/Haemers bounds over any field/division ring give $\varphi(C_7)\ge7/2>\vartheta(C_7)$ (Buckets 2,16,28), failing Gate3 C7.
- Exact gate-v7 failure table: $\vartheta$ fails only the two strict Gate3 checks; $\bar\chi_f$ fails only Gate3 C7; $\alpha$ and $\lfloor\vartheta\rfloor$ fail gate0 C7, Gate1 submult ×3, Gate2 C5, Gate3 Cbar7 and complement duality.

## 5. Exact target constants used

$\vartheta(C_7)=3.3176672073940954$, $\vartheta(\overline{C_7})=2.109916264174742$, product $=7$; $\vartheta(C_9)=4.360089581434065$, $\vartheta(\overline{C_9})=2.064177772475912$, $\vartheta(\mathrm{Pet})=4$; certified lower $\Theta(C_7)\ge3.258840066218353$; $j_\vartheta=0.1452066772$, $\bar j_\vartheta=0.0771857441$, sum $=\log_2(7/6)$. Exact $\mathbb Z[\rho]$ certificates and rational intervals are in `p1e-w2`/`p1e-w3` outputs.

## 6. Killed ideas

- Pattern-tensor flattening-rank tensor point from $N_G=I+A_G$ (exact homomorphism and Gate3 witnesses).
- CVZ quantum functional / Sawin–Tao support functional on all patterns $r=3,4,5$ (exact lower bounds $>\vartheta(C_7)$ or $=n$).
- Adjacency / conflict-matrix / edge-wire encodings (multiplicativity/normalization failures).
- All-state operator algebra valuation (= $\vartheta$).
- Tracial-state valuation (= $\bar\chi_f$ on C5,C7,Cbar7; C7=7/2).
- K_0/order orthogonality relaxation (= $\alpha$; nonmultiplicative, below gate0 C7).
- Matrix tensor norms of $M_G=J+A_G$ (rank/nuclear/operator/Frobenius failures).
- Bell-local homomorphism threshold (= integer clique cover; C7=4).
- NS homomorphism threshold (= fractional clique cover; C7=7/2).
- Almost-quantum / quantum / quantum-commuting intermediate thresholds (squeezed to integer 4 on C7).
- Theta-capped functionals; NS fractional-packing collapse; entanglement-sound point below $\vartheta$ on C7 (would prove open harder problem); known entanglement-unsound rank/Haemers escape ($C_7\ge7/2$).

## 7. Paths

- Reports: `ROUND2_REPORT.json`, `ROUND2_REPORT.md`
- Lead: `contrib/pod1-qinfo/{submission.json,README.md,script.py,output.json,script_stderr.txt}`
- Worker 1: `contrib/p1e-w1/{submission.json,README.md,script.py,output.json,stderr.log,failed_candidates/P1E-W1-TENSOR-PATTERN-FLATRANK/...,explore_*.py,explore_*_out.txt}`
- Worker 2: `contrib/p1e-w2/{submission.json,README.md,script.py,output.json,kills/theta_state_corner/...,kills/tracial_chibarf/...,kills/k0_order_alpha/...}`
- Worker 3: `contrib/p1e-w3/{submission.json,README.md,script.py,output.json,script_stdout.txt,script_stderr.txt,candidate/...,candidate_ns/...}`

## 8. Reproduction

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/t2_quantum
for a in pod1-qinfo p1e-w1 p1e-w2 p1e-w3; do
  (cd contrib/$a && CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > /dev/null)
done
# shared verifier on any candidate, e.g.:
cd /path/to/2026-12-20_2026-12-20_144agent-global-tournament
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/verify_candidate.py \
  --manifest runs/round2/t2_quantum/contrib/p1e-w3/candidate/manifest.json \
  --json-out /tmp/t2_gate.json
```
