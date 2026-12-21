# Phase 10 / Pod S / worker `c7-s-w1` — copositive degree-2 certificate test on `u1` face

**Write scope:** only `runs/phase10/pod_s_spectral/w1_copos_cert/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**No proof of `||p||²≤7^{-2n/3}` and no counterexample.** New Phase-10 result: the corrected n=2 degree-2 `S+N` copositive multiplier SDP has optimum
```
c*_2 = 0.090851972... = θ^{-2}   (target 7^{-4/3}=0.074679708...)
```
(CLARABEL `0.09085197291`, SCS `0.09085197253`; θ^{-2}=`0.090851972282`). The SDP is **INFEASIBLE at target** (`SCS: infeasible`; CLARABEL reports solver failure at target, consistent with infeasibility) and its optimum equals the max-atom linear bound `θ^{-2}`. Hence the degree-2 `S+N` relaxation is **too weak** at n=2; it returns the same value as `max p_x≤θ^{-n}`, not the collision target.

**Correction to the earlier "unbounded" JSON:** the first script maximized `c=-b^TMb`; since `c` is an upper bound on `||p||²`, the correct SDP **minimizes** `c` (equivalently `Minimize(-b^TMb)`), which is bounded. `scripts/01_copos_n2.py` and `outputs/01_copos_n2.json` are the corrected run.

## Exact formulation tested

For n=2, real character matrix `A` (`25×49`, rank25) encodes `Ap=b=e0`:
rows are constant `1` and `cos/sin(2π ξ·x/7)` for one representative of each `±ξ` pair, `ξ∈B²\{0}`, `B={0,±1,±2}`. `P_2={p≥0,Ap=b}`.

Copositive degree-2 upper-bound SDP:
```
minimize c := -b^T M b
s.t.  S + N = -I - A^T M A,
      S ⪰ 0,  N ≥ 0 entrywise, M symmetric.
```
For feasible `p≥0,Ap=b`: `p^T(S+N)p = c - ||p||² ≥ 0`, so `||p||²≤c`.

Results (`outputs/01_copos_n2.json`):
- unconstrained optimum: CLARABEL `0.0908519729` (optimal, 8.3 s); SCS `0.0908519725` (optimal, 2.7 s);
- target feasibility `c≤0.07467970836781576`: SCS `infeasible` (14.2 s); CLARABEL solver failure;
- `θ^{-2}=0.090851972282...`; `c*_2` agrees with `θ^{-2}` to `6e-10` (solver tolerance), i.e. the same value as the max-atom bound `max_x p_x≤θ^{-2}` (Phase 8 w4). No degree-2 copositive certificate at target exists for n=2.

Likely explanation: the degree-2 `S+N` relaxation only recovers the linear max-atom consequence `p_x≤θ^{-n}`; it does not exploit the quadratic factorization `r=p*p̃` or entropy. A stronger hierarchy (Parrilo degree-4, SOS modulo `(Ap-b)`, or direct entropy) is required.

## Other Phase-10 proof attempts/status

1. **Higher-degree copositive/SOS:** not completed in wrap. Degree-2 `S+N` is insufficient at n=2 (above); degree-4 / extra linear multipliers / copositive `C=S+N` with higher-degree terms remain the natural next test.
2. **Entropy gap `H≥(17/16)L_n` at `u1`:** target `H≥(17/16)n lnθ=1.27421576n`, weaker than collision floor `(2/3)n ln7=1.29727343n`. Known candidates pass (n=3 hyperplane: `H=3.89182`, target `3.82265`). No proof; `p_x≤θ^{-n}` gives only `H≥nlnθ=1.19926n`; support/uncertainty arguments give only `o(n)` beyond that. This remains a possible weaker route if entropy-specific inequalities are found.
3. **Support/vertex structure:** vertices of `P_n` have support size `≤5^n` where box characters are independent; entropy is concave (min at vertex) and collision max is at a vertex. n=2 non-uniform vertices (support21) exist, so Alon–Füredi linear-code method is not exhaustive. No new bound from vertex structure.
4. **No counterexample:** n=2 max collision seen `0.063173156` (adaptive/lead/w5) and random sample max `0.060827087`, both `< target 0.074679708`; n=3 hyperplane attains exact equality `||p_H||²=1/49=7^{-2}=7^{-2n/3}`, `H=2ln7`; random n=3 vertices max collision `0.013311061<0.020408163`. See Phase 8/9 outputs (read-only).

## Exact missing lemma

```
For all n and all p∈P_n=ker R_n∩Δ:   ||p||_2^2 ≤ 7^{-2n/3}.
```
(or directly `H(p)≥(2/3)n ln7`; or the weaker `H(p)≥(17/16)nlnθ`). A proof must be sharp at the n=3 hyperplane and must go beyond degree-2 `S+N` copositive relaxations/linear max-atom bounds. No finite-only `Theta(C7)` claim.

## Files

- `scripts/01_copos_n2.py` — n=2 real character matrix, corrected copositive `S+N` SDP (minimize `c`), CLARABEL/SCS, target test.
- `outputs/01_copos_n2.json` — corrected solver results.
- `README.md`, `submission.md`.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_copos_n2.py` (~1–2 min). No `__pycache__`.
