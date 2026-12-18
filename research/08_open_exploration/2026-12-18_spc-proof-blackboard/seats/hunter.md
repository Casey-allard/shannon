# Seat: hunter (counterexample hunting)

**Answer.** SPC fails at n = 3 for every s in (1/√2, 0.8017). The counterexamples are explicit: a 33-code plus one extra state at distance 3 from one code word. Each is a strict local KKT minimiser below m₁·m₂ with C1 < 0. Everything is exact except the global optimality of m₂(s), which is numerical with a margin of 1.75–4.45 %. No failure was found at any s ≤ 0.705. In the F6 window the lowest C1 below the line is 0.437 (s = 0.57) and 0.327 (s = 0.58).

**Prior art.** Searches ("below product C1 conjecture counterexample", "C1 negative strict local minimiser support swap", "alpha(C7^3)=33 maximum independent set", "G2 certified global n=2 minimiser m2", "F_n(s) s-profiles") found the SPC campaign (I extended its `spc_test_s.py`), W6_C1, the s-profiles campaign, the certified 33-code (`external/c7_proof_bundle/certificates/witness_k3_33.json`) and W1_GAME (a K2 dual for m₂ at 3/5 only). None has KKT points built from codes, or the formula in R2.

## Results by s

In `checks/hunter/`: `hunt.py` (5,120-start pool, 24 constrained chains with 4 kicks, free chains, DUAL chains minimising m subject to C1 ≤ c₀, and 2,000 sampled two-state moves when a chain stalls); `line.py` (m₁ exact, m₂ from 4,096 starts plus closure); `exact_verify.py` (shares no code; checks in ℚ the C1 sign, strict complementarity, positive pivots and m < m₁·m₂(q)).

| s | T | below T | min C1 below T (\|S\|, m−T) | free min C1 (m−T) | nearest C1 ≤ 0 |
|---|---|---:|---|---|---|
| 0.57 | 0.0278217939 | 30 | 0.4368 (85, −2.8e-8) | 0.165 (+8e-5) | none |
| 0.58 | 0.0280980596 | 115 | 0.3274 (79, −3.7e-6) | 0.116 (+1e-4) | none |
| 0.62 | 0.0290988080 | 189 | 0.0907 (57, −3.6e-5) | 0.037 | none |
| 0.63 | 0.0292887338 | 178 | 0.0983 (49, −2.5e-4) | 0.029 | none |
| 0.65 | 0.0296511342 | 182 | 0.0747 (48, −2.9e-5) | 0.028 | none |
| 0.70 | 0.0303170548 | 764 | 0.0628 (45, −3.6e-6) | −0.036 (+8.1e-4) | +7.3e-4 |
| 0.705 | 0.0303737288 | 824 | 0.0463 (43, −1.2e-4) | −0.100 (+7.5e-4) | +2.0e-4 |
| **0.75** | 0.0308730873 | 1001 | **−0.01232** (37, −2.4e-4) | −0.101 | below T |
| **0.80** | 0.0314061692 | 11 | search 0.0166; **family −0.00035** (34, −1.4e-3) | −0.009 | below T |
| 0.90 | 0.0324085011 | 7 | 0.0276 (35, −2.2e-3) | 0.028 | none |

Each "min C1 below T" point is exact-checked.

**Continuation** (`track.py`, `fine_track.py`). The Wave 6 basin and most low branches from s = 0.60 and 0.615 (22 of 35) end at 1/φ, where λ_min → 5e-6. The lowest C1 below the line before that point is 0.108. So the earlier drop from 0.180 to 0.117 was the approach to that fold, not a trend toward 0.

## R1. SPC fails on (1/√2, s_C1)

Take a 33-code S and an outside state x whose only neighbour in S is y, with x − y = (±1, ±1, ±1) (`repair_codes.py`, `family_exact.py`).
- W on S ∪ {x} is I plus one block [[1, w], [w, 1]], with w = s³.
- So **m = (1+w)/(34+32w)** and W_SS > 0.
- **C1 = m·c₃ − (m·e₃)²**, with c₃ = 12w(2w−1)/(1+w)³ and e₃ = 6w/(1+w)².
- C1 < 0 ⟺ 64w² + 33w − 34 < 0 ⟺ **s < s_C1 = ((√9793 − 33)/128)^(1/3) ≈ 0.80172**.
- Exact root isolation of all slack polynomials: strict complementarity holds exactly on **(√2/2, 1)**, for three family members.
- The closed forms equal an exact KKT solve at 71/100, 3/4 and 4/5.

At s = 3/4: m = 91/3040, C1 = −720576/74736025, and m₁·m₂(q) = (7/22)(49/505) = 343/11110, so m is 9.39e-4 below it. `exact_verify.py` confirms this, and the cases s = 71/100, 18/25 and 4/5.

Lying below the true line needs m₂(s) ≥ m/m₁, which is 1.75–4.45 % below the best n = 2 value. 36,000 starts at s = 0.7075, 0.75 and 0.8 find nothing lower, and the basecases seat's n = 2 search agrees. There is no certificate: the DNN bound is the s-independent 1/ϑ² = 0.0909, and the K¹ probe did not finish.

**An independent rediscovery.** The generic search at s = 3/4 found a second exact counterexample: |S| = 37, made of 25 singletons, three distance-3 pairs and three distance-1 pairs, with C1 = −0.012325.

**Why it starts near s = 0.70.** The line crosses 1/33 between s = 0.6975 and 0.70. Below that, repaired codes grow large clusters with C1 ≥ 0.07 (s = 0.68) and ≥ 0.20 (s = 0.60–0.65).

## R2. Component formula (proved)

Suppose the support of a KKT point splits into strong-product components C_j, with z_j = W_{C_j}⁻¹1. Then p = m·z, and Var_r = E_q[(a − h(X) − h(Y))²] − E². It follows that

**C1 = m Σ_j c_j − E²,  E = m Σ_j e_j,**

where c_j = 2Σzh² + e_j − Σ z_x z_y W(a − h_x − h_y)² and e_j = zᵀ(W∘A)z, both taken over C_j alone.

For a pair at distance d, with w = s^d: **c_d = 2dw[(1+w) − d(1−w)]/(1+w)³**, which is < 0 iff s^d < (d−1)/(d+1):
- d = 1: never;
- d = 2: s < 1/√3;
- d = 3: s < 2^(−1/3).

The global term −E² is what makes the 37-state point negative although Σc > 0. This is the scalar a proof of SPC has to control.

## R3. Thresholds (proved)

At a KKT point 1ᵀW_SS⁻¹1 = 1/m > 0, so bordered inertia gives **K_T > 0 ⟺ W_SS > 0**. A straight line of k states along one coordinate gives the block I + sA(P_k), whose smallest eigenvalue is 1 − 2s·cos(π/(k+1)). So strict minimisers contain:
- no 5-lines from 1/√3 on;
- no 4-lines from **1/φ** on, which explains the "0.615 ≈ φ" endpoint (the basecases seat's `golden_check` agrees);
- no 3-lines from 1/√2 on.

## R4. Codes

The uniform distribution on an independent set has C1 = 0. None of the 20,000 plateau 33-codes is KKT for s < 1: each has an outside state with exactly one code neighbour, whose slack is (s^d − 1)/33. Hence m₃(s) < 1/33 for all s < 1, so the s-profiles' plateau F₃ = 33^(1/3) is not the true F₃. At 3/4, F₃ ≥ (3040/91)^(1/3) = 3.2204, above the recorded 3.2188.

## Meaning for F6, and next steps

- All failures need s > 1/√2, so the window [u₁, 0.6] is untouched. SPC should be stated on that window.
- Generic search missed the family at s = 0.8. Structured families (basecases' L near u₁; repaired codes with d = 2 pairs, which have c₂ < 0 for s < 1/√3) need testing inside the window.
- To finish hunter-2: a certified m₂ lower bound on [0.71, 0.80], for example a face tree as was done for G2.

| id | claim | status |
|---|---|---|
| hunter-1 | code + distance-3 pair: strict local KKT minimiser with C1 < 0 on (√2/2, s_C1), below m₁·m₂(q) at four rational s | computer-assisted (exact); line numerical |
| hunter-2 | SPC(n = 3, s) is false on (1/√2, 0.8017) | refuted, subject to numerical m₂ (margin ≥ 1.75 %) |
| hunter-3 | second counterexample at s = 3/4 (\|S\| = 37) | computer-assisted (exact), same caveat |
| hunter-4 | no below-line C1 ≤ 0 at the other tested s | numerical; listed minima exact |
| hunter-5 | component formula and c_d | proved |
| hunter-6 | K_T > 0 ⟺ W_SS > 0; line barriers | proved |
| hunter-7 | Wave 6 basin ends at 1/φ; infimum before it 0.108 | numerical |
| hunter-8 | 33-codes not KKT for s < 1 (20,000 codes); m₃ < 1/33 | computer-assisted (exact); m₃ bound proved |
