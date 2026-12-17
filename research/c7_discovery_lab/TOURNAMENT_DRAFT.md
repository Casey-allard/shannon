# C7 DISCOVERY LAB — SPRINT 3 IDEA TOURNAMENT (DRAFT)

**Seat:** proof-architect · 2026-12-17 · **Full memo:** `seats/proof-architect.md`.
**Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := ϑ(C₇) = 3.3176672073940954.

## Scoring (6 axes, 1–5; total /30; ties Q→N→F)

N = novelty vs ledger; Q = all-n quantifier; S = specificity; F = first-test feasibility; C = calibration; R = risk (HIGHER = SAFER).
Top 5: **FI-4 25, NT-1 24, FS-1 22, FP-2 22, AG-1 22**. Next: FC-1, AG-2, FTC-2, AG-3 (22), FTC-1 (21).

```csv
id,N,Q,S,F,C,R,total,ord,tier
FI-4,4,5,4,5,4,3,25,1,TOP5
NT-1,5,4,4,4,5,2,24,2,TOP5
FS-1,5,5,4,3,3,2,22,3,TOP5
FP-2,4,5,4,4,3,2,22,4,TOP5
AG-1,3,5,4,3,4,3,22,5,TOP5
FC-1,5,4,4,4,3,2,22,6,NEXT
AG-2,5,4,4,4,3,2,22,7,NEXT
FTC-2,5,4,3,4,4,2,22,8,NEXT
AG-3,4,3,4,5,3,3,22,9,NEXT
FTC-1,4,5,4,2,4,2,21,10,NEXT
NT-3,2,4,4,3,4,3,20,11,NEXT
CAR-2,3,3,4,4,3,3,20,12,NEXT
CAR-1,2,5,4,1,4,3,19,13,NEXT
FP-1p,1,5,4,1,4,4,19,14,NEXT
TC-3,4,3,4,3,3,2,19,15,NEXT
FI-3,4,2,3,4,3,2,18,16,NEXT
TC-2,5,2,3,3,2,2,17,17,NEXT
FS-3,4,3,2,3,2,2,16,18,NEXT
CAR-3,3,4,1,2,2,1,13,19,NEXT
FC-4,2,3,2,2,2,2,13,20,NEXT
```

## Top 5 missing lemmas (one-line index; full template in the seat memo §4)

1. **FI-4** — ∀n, ∀ independent C⊆Z₇ⁿ, ∀ fractional cover {(B_j,α_j)}: log|C| ≤ Σ_j α_j Λ_{B_j}(q_j). Equivalent weighted-theta Hölder: θ(C₇ⁿ,∏_j w_j^{α_j}) ≤ ∏_j θ(C₇^{B_j},w_j)^{α_j}. T-03 (n=3 33-code, 3 pairs) passed, margin +.04477013. Next falsifier: n=4 108-code, 6 pairs (β=.5) vs log108.
2. **NT-1** — ∃ε>0 ∀n: D_HN(7,n) ≤ (θ−ε)ⁿ; finite leaf D_HN(7,2)≤10. Correct order is D_pc≤D_HN (count profiles are HN profiles; the live memo has this at lines 13,44,50). First falsifier: n=2 M=11 Hasse-admissible point.
3. **FS-1** — ∃p,q∈ℕ[x] and a valid graph-preorder derivation proving ∀f∈Δ(𝒢): p(f(C₇))≤q(f(C₇)), whose scalar set S={p≤q} has connected component C_θ∩[0,θ)=∅. Then Vrana connectedness gives Θ=θ. Existence is entirely open.
4. **FP-2 (corrected)** — ∀n,s∈[u1,.60], ∀KKT minimiser p: Φ_n(s) ≥ E_q[a]=nΛ_n(s) (not Φ≥Λ_n=E/n). g_n″=E−Φ. All 10 listed points pass after correction (smallest margin .0375 at n=1,s=.56). First new falsifier: n=3 33-code branch .62.
5. **AG-1** — L₃:=lim_n Las₃(C₇ⁿ)^{1/n}<θ (n-uniform level-3 type-limit SDP over 25 pair + 172 triple types). Calibration: pair-only type LP = θ²=11.006915699; n=2 3-point block test. Kill if all-n degree-3 value =θ.

## Audits that change the record

- T-01 confirmed (MH-1 vacuous; uniform ∈ S(H) for every H via X=(θ/|V|)I). T-02 confirmed independently: CSB violated at 136/1438, 293/1168, 19/66, 17/56 support points (n=5 dir1, dense500, n=3 .60/.62). FP-1 → FP-1′ (identity only).
- T-03 confirmed: .5ΣΛ₂=3.5412776896 > log33=3.4965075615.
- **FP-2 has a factor-n scaling error** (corrected above).
- NT-1 order: no D_HN≤D_pc exists in the live memo; every occurrence is D_pc≤D_HN.
- Calibration selftest PASS on wick: θ(C5)=√5, ϑ(G27)=9.0000000924 with Haemers rank 7, W32.3 window (2.1099162642,2.2360679775], C5⁴ keyed-flat witness 25. No scored card supplies a multiplicative Φ, so W32.3 is not triggered; no ghost witness; no C5/G27 over-kill.

No corridor move; no new all-n bound; **no ledger edits**.
**Post-write sync (T-04, conjecturer.md):** corrected FP-2 passed the n=3 33-code .60 branch (Φ₃=3.179799649, E=.433376298). AG-1's n=2 type-collapsed level-3 value is already recorded (≈α₂=10; Las₃(C₇²)∈[10,10.000025]); the live AG-1 test is n=3. conjecturer CJ-1…CJ-5 are recastings of FP-2/LC, AG-1, FC-1, FS-1, FTC-2 and are not rescored.
